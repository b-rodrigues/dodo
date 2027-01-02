use std::collections::HashMap;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Cell;
use crate::errors::rc_err;
use crate::interpreter::parser::{
    parse_paren_option, split_comma, split_names, split_option_tokens, split_qualifiers,
};
use crate::interpreter::Interpreter;
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::sem::gsem_engine::{build_gsem_r_table, fit_gsem, print_gsem_result};
use crate::sem::gsem_postest::{
    estat_eform, estat_lcgof, estat_lcmean, estat_lcprob, estat_sd, predict_gsem,
};
use crate::sem::linear_engine::{build_sem_r_table, fit_linear_sem, print_sem_result};
use crate::sem::parser::parse_sem_command;
use crate::sem::sem_postest::{
    estat_eqgof, estat_eqtest, estat_framework, estat_ggof, estat_ginvariant, estat_gof,
    estat_mindices, estat_residuals, estat_scoretests, estat_stable, estat_teffects, predict_sem,
};
use crate::sem::ssd::{
    ssd_addgroup, ssd_build, ssd_describe, ssd_init, ssd_list, ssd_repair, ssd_set, ssd_status,
    ssd_unaddgroup,
};
use crate::sem::{GsemFitResult, SemFitResult, SemMethod, SemVce};

fn split_first_word(s: &str) -> (&str, &str) {
    let s = s.trim_start();
    if let Some(pos) = s.find(|c: char| c.is_whitespace()) {
        (&s[..pos], s[pos..].trim_start())
    } else {
        (s, "")
    }
}

impl Interpreter {
    pub(super) fn exec_ssd(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_first_word(rest.trim());
        let sub = sub_raw.to_ascii_lowercase();
        match sub.as_str() {
            "init" | "ini" => {
                let ds = ssd_init(after, quiet)?;
                self.dataset = Some(ds);
                Ok(())
            }
            "set" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let (main, _opts) = split_comma(after);
                let new_ds = ssd_set(
                    ds,
                    main,
                    |mname| {
                        resolve_matrix(
                            mname,
                            &self.matrices,
                            &self.r_matrices,
                            &self.e_matrices,
                            self.last_regression.as_ref(),
                        )
                    },
                    quiet,
                )?;
                self.dataset = Some(new_ds);
                Ok(())
            }
            "addgroup" | "addgr" | "addg" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let new_ds = ssd_addgroup(ds, after, quiet)?;
                self.dataset = Some(new_ds);
                Ok(())
            }
            "unaddgroup" | "unaddgr" | "unaddg" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let new_ds = ssd_unaddgroup(ds, after, quiet)?;
                self.dataset = Some(new_ds);
                Ok(())
            }
            "build" | "bui" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let (main, opts) = split_comma(after);
                let (varlist_s, qual) = split_qualifiers(main)?;
                let mut group_var: Option<String> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(gv) = parse_paren_option(&opt, &["group", "gr"]) {
                        group_var = Some(gv.trim().to_string());
                    }
                }
                let varlist_s = varlist_s.trim();
                let vars: Vec<String> = if varlist_s.is_empty() || varlist_s == "_all" {
                    ds.variables
                        .iter()
                        .filter(|v| {
                            group_var.as_deref() != Some(v.name.as_str())
                                && matches!(
                                    v.storage_type,
                                    VariableType::Byte
                                        | VariableType::Int
                                        | VariableType::Long
                                        | VariableType::Float
                                        | VariableType::Double
                                )
                        })
                        .map(|v| v.name.clone())
                        .collect()
                } else {
                    split_names(varlist_s)
                        .into_iter()
                        .filter(|v| group_var.as_deref() != Some(v.as_str()))
                        .collect()
                };
                if vars.is_empty() {
                    return Err(rc_err(100, "varlist required"));
                }
                let mask = self.selected_mask(ds, &qual)?;
                let new_ds = ssd_build(ds, &vars, group_var.as_deref(), &mask, quiet)?;
                self.dataset = Some(new_ds);
                Ok(())
            }
            "status" | "stat" | "sta" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let r = ssd_status(ds, quiet)?;
                self.r_results.clear();
                for (k, v) in r {
                    self.r_results.insert(k, v);
                }
                Ok(())
            }
            "describe" | "desc" | "des" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let r = ssd_describe(ds, quiet)?;
                self.r_results.clear();
                for (k, v) in r {
                    self.r_results.insert(k, v);
                }
                Ok(())
            }
            "list" | "lis" | "li" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                ssd_list(ds, quiet)
            }
            "repair" | "rep" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let new_ds = ssd_repair(ds, quiet)?;
                self.dataset = Some(new_ds);
                Ok(())
            }
            _ => Err(rc_err(198, format!("unknown ssd subcommand '{sub_raw}'"))),
        }
    }

    pub(super) fn exec_sem(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_sem_with_svy(rest, false, quiet)
    }

    pub(super) fn exec_sem_with_svy(
        &mut self,
        rest: &str,
        svy: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let spec = parse_sem_command(rest, false, svy, self.level)?;
        if spec.is_replay {
            let fit = self
                .last_sem
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let rtab = build_sem_r_table(&fit, &spec);
            self.r_matrices.insert("table".to_string(), rtab);
            if !quiet {
                print_sem_result(&fit, &spec);
            }
            return Ok(());
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let qual = super::Qualifiers {
            condition: spec.if_expr.clone(),
            in_range: spec.in_range.clone(),
        };
        let mask = self.selected_mask(ds, &qual)?;
        let raw_cns: Vec<(usize, String)> = spec
            .constraint_ids
            .iter()
            .filter_map(|&id| {
                let uid = id as usize;
                self.constraints.get(&uid).map(|s| (uid, s.clone()))
            })
            .collect();
        let fit = fit_linear_sem(
            ds,
            &mask,
            spec.clone(),
            |mname| {
                resolve_matrix(
                    mname,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
            },
            &raw_cns,
        )?;
        self.store_sem_eclass(&fit);
        self.last_sem = Some(fit.clone());
        self.last_gsem = None;
        self.last_fmm = None;
        self.spatial.last_model = None;
        let rtab = build_sem_r_table(&fit, &spec);
        self.r_matrices.insert("table".to_string(), rtab);
        if !quiet {
            print_sem_result(&fit, &spec);
        }
        Ok(())
    }

    pub(super) fn store_sem_eclass(&mut self, fit: &SemFitResult) {
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_sample = Some(fit.e_sample.clone());

        let m = fit.params.len();
        let col_names: Vec<String> = fit.params.iter().map(|p| p.col.clone()).collect();
        let col_eqs: Vec<String> = fit.params.iter().map(|p| p.eq.clone()).collect();

        let v_flat: Vec<f64> = fit
            .vce_mat
            .iter()
            .flat_map(|r| r.iter().copied())
            .collect();
        let v_std_flat: Vec<f64> = fit
            .vce_std
            .iter()
            .flat_map(|r| r.iter().copied())
            .collect();

        self.e_matrices.insert(
            "b".to_string(),
            StataMatrix {
                rows: 1,
                cols: m,
                data: fit.theta.clone(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec![String::new()],
                col_names: col_names.clone(),
                col_eqs: col_eqs.clone(),
            },
        );
        self.e_matrices.insert(
            "V".to_string(),
            StataMatrix {
                rows: m,
                cols: m,
                data: v_flat,
                row_names: col_names.clone(),
                row_eqs: col_eqs.clone(),
                col_names: col_names.clone(),
                col_eqs: col_eqs.clone(),
            },
        );
        self.e_matrices.insert(
            "b_std".to_string(),
            StataMatrix {
                rows: 1,
                cols: m,
                data: fit.theta_std.clone(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec![String::new()],
                col_names: col_names.clone(),
                col_eqs: col_eqs.clone(),
            },
        );
        self.e_matrices.insert(
            "V_std".to_string(),
            StataMatrix {
                rows: m,
                cols: m,
                data: v_std_flat,
                row_names: col_names.clone(),
                row_eqs: col_eqs.clone(),
                col_names: col_names.clone(),
                col_eqs: col_eqs.clone(),
            },
        );

        let mut bc = HashMap::new();
        let mut sc = HashMap::new();
        for (i, pm) in fit.params.iter().enumerate() {
            bc.insert(pm.name.clone(), fit.theta[i]);
            sc.insert(pm.name.clone(), fit.vce_mat[i][i].max(0.0).sqrt());
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);

        let nobs_vec = StataMatrix {
            rows: 1,
            cols: fit.groups.len(),
            data: fit.groups.iter().map(|g| g.n_obs as f64).collect(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec![String::new()],
            col_names: fit
                .groups
                .iter()
                .map(|g| format!("g{}", g.group_id))
                .collect(),
            col_eqs: vec![String::new(); fit.groups.len()],
        };
        self.e_matrices.insert("nobs".to_string(), nobs_vec);

        self.e_results
            .insert("cmd".to_string(), Cell::String("sem".to_string()));
        self.e_results.insert(
            "estat_cmd".to_string(),
            Cell::String("sem_estat".to_string()),
        );
        self.e_results
            .insert("predict".to_string(), Cell::String("sem_p".to_string()));
        let method_s = match fit.spec.method {
            SemMethod::Ml => "ml",
            SemMethod::Mlmv => "mlmv",
            SemMethod::Adf => "adf",
        };
        self.e_results
            .insert("method".to_string(), Cell::String(method_s.to_string()));
        let vce_s = match &fit.spec.vce {
            SemVce::Oim => "oim",
            SemVce::Eim => "eim",
            SemVce::Opg => "opg",
            SemVce::Robust => "robust",
            SemVce::Cluster(_) => "cluster",
            SemVce::Sbentler => "sbentler",
        };
        self.e_results
            .insert("vce".to_string(), Cell::String(vce_s.to_string()));
        let vcetype_s = match &fit.spec.vce {
            SemVce::Oim => "OIM",
            SemVce::Eim => "EIM",
            SemVce::Opg => "OPG",
            SemVce::Robust | SemVce::Cluster(_) => "Robust",
            SemVce::Sbentler => "Satorra-Bentler",
        };
        self.e_results
            .insert("vcetype".to_string(), Cell::String(vcetype_s.to_string()));
        self.e_results.insert(
            "data".to_string(),
            Cell::String(if fit.is_ssd { "ssd" } else { "raw" }.to_string()),
        );
        self.e_results
            .insert("oyvars".to_string(), Cell::String(fit.oy_vars.join(" ")));
        self.e_results
            .insert("oxvars".to_string(), Cell::String(fit.ox_vars.join(" ")));
        self.e_results
            .insert("lyvars".to_string(), Cell::String(fit.ly_vars.join(" ")));
        self.e_results
            .insert("lxvars".to_string(), Cell::String(fit.lx_vars.join(" ")));
        if let Some(ref gv) = fit.spec.group_var {
            self.e_results
                .insert("groupvar".to_string(), Cell::String(gv.clone()));
        }
        self.e_results
            .insert("N".to_string(), Cell::Number(fit.n_total as f64));
        self.e_results
            .insert("N_groups".to_string(), Cell::Number(fit.groups.len() as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(fit.ll));
        self.e_results
            .insert("ll_s".to_string(), Cell::Number(fit.ll_s));
        self.e_results
            .insert("ll_b".to_string(), Cell::Number(fit.ll_b));
        self.e_results
            .insert("chi2_ms".to_string(), Cell::Number(fit.chi2_ms));
        self.e_results
            .insert("df_ms".to_string(), Cell::Number(fit.df_ms));
        self.e_results
            .insert("p_ms".to_string(), Cell::Number(fit.p_ms));
        self.e_results
            .insert("chi2_bs".to_string(), Cell::Number(fit.chi2_bs));
        self.e_results
            .insert("df_bs".to_string(), Cell::Number(fit.df_bs));
        self.e_results
            .insert("p_bs".to_string(), Cell::Number(fit.p_bs));
        if let Some(v) = fit.chi2_ms_sb {
            self.e_results
                .insert("chi2sb_ms".to_string(), Cell::Number(v));
        }
        if let Some(v) = fit.p_ms_sb {
            self.e_results
                .insert("psb_ms".to_string(), Cell::Number(v));
        }
        if let Some(v) = fit.chi2_bs_sb {
            self.e_results
                .insert("chi2sb_bs".to_string(), Cell::Number(v));
        }
        if let Some(v) = fit.p_bs_sb {
            self.e_results
                .insert("psb_bs".to_string(), Cell::Number(v));
        }
        if let Some(v) = fit.c_sb {
            self.e_results
                .insert("sbc_ms".to_string(), Cell::Number(v));
        }
        self.e_results
            .insert("critvalue".to_string(), Cell::Number(fit.critvalue));
        self.e_results
            .insert("df_m".to_string(), Cell::Number(fit.n_free as f64));
        self.e_results
            .insert("rank".to_string(), Cell::Number(fit.rank as f64));
        self.e_results.insert(
            "converged".to_string(),
            Cell::Number(if fit.converged { 1.0 } else { 0.0 }),
        );
        self.e_results.insert(
            "modelmeans".to_string(),
            Cell::Number(if fit.mean_structure { 1.0 } else { 0.0 }),
        );
        self.e_results.insert("ic".to_string(), Cell::Number(fit.iterations as f64));
        self.e_results.insert("rc".to_string(), Cell::Number(0.0));
        if fit.spec.xconditional && !fit.spec.noxconditional_explicit {
            self.e_results.insert("xconditional".to_string(), Cell::String("1".to_string()));
        } else {
            self.e_results.insert("xconditional".to_string(), Cell::String(String::new()));
        }
    }

    pub(super) fn exec_gsem(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_gsem_with_svy(rest, false, quiet)
    }

    pub(super) fn exec_gsem_with_svy(
        &mut self,
        rest: &str,
        svy: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let spec = parse_sem_command(rest, true, svy, self.level)?;
        if spec.is_replay {
            let fit = self
                .last_gsem
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let rtab = build_gsem_r_table(&fit, &spec);
            self.r_matrices.insert("table".to_string(), rtab);
            if !quiet {
                print_gsem_result(&fit, &spec);
            }
            return Ok(());
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let qual = super::Qualifiers {
            condition: spec.if_expr.clone(),
            in_range: spec.in_range.clone(),
        };
        let mask = self.selected_mask(ds, &qual)?;
        let fit = fit_gsem(ds, &mask, spec.clone())?;
        self.store_gsem_eclass(&fit);
        self.last_gsem = Some(fit.clone());
        self.last_sem = None;
        self.last_fmm = None;
        self.spatial.last_model = None;
        let rtab = build_gsem_r_table(&fit, &spec);
        self.r_matrices.insert("table".to_string(), rtab);
        if !quiet {
            print_gsem_result(&fit, &spec);
        }
        Ok(())
    }

    pub(super) fn exec_sem_estat(
        &mut self,
        sub: &str,
        after: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let fit = self
            .last_sem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let low = sub.to_ascii_lowercase();
        let (sc, mats) = match low.as_str() {
            "gof" | "go" => estat_gof(&fit, after, quiet),
            "ggof" | "ggo" => estat_ggof(&fit, quiet),
            "eqgof" | "eqg" => estat_eqgof(&fit, quiet),
            "eqtest" | "eqt" => estat_eqtest(&fit, quiet),
            "framework" | "frame" | "fra" => estat_framework(&fit, after, quiet),
            "residuals" | "resid" | "res" => estat_residuals(&fit, after, quiet),
            "mindices" | "mind" | "mi" => estat_mindices(&fit, after, quiet),
            "stable" | "stab" => estat_stable(&fit, quiet),
            "teffects" | "teff" | "tef" => estat_teffects(&fit, after, quiet),
            "stdize:" | "stdize" => {
                // Temporarily swap e(b)/e(V) with e(b_std)/e(V_std) and run subcommand
                let mut subcmd = after.trim().trim_start_matches(':').trim().to_string();
                let orig_b = self.e_matrices.get("b").cloned();
                let orig_v = self.e_matrices.get("V").cloned();
                if let Some(bs) = self.e_matrices.get("b_std").cloned() {
                    // Rewrite symmetric cov(a,b) -> cov(b,a) if needed to match stored col names
                    let col_set: std::collections::HashSet<String> = bs
                        .col_names
                        .iter()
                        .cloned()
                        .collect();
                    let mut search = 0usize;
                    while let Some(pos) = subcmd[search..].find("/cov(") {
                        let start = search + pos + 1;
                        if let Some(end_rel) = subcmd[start..].find(')') {
                            let end = start + end_rel + 1;
                            let token = subcmd[start..end].to_string();
                            if !col_set.contains(&token) {
                                if let Some(inner) = token.strip_prefix("cov(").and_then(|s| s.strip_suffix(')')) {
                                    if let Some((a, b)) = inner.split_once(',') {
                                        let swapped = format!("cov({b},{a})");
                                        if col_set.contains(&swapped) {
                                            subcmd.replace_range(start..end, &swapped);
                                            search = start + swapped.len();
                                            continue;
                                        }
                                    }
                                }
                            }
                            search = end;
                        } else {
                            break;
                        }
                    }
                    self.e_matrices.insert("b".to_string(), bs);
                }
                if let Some(vs) = self.e_matrices.get("V_std").cloned() {
                    self.e_matrices.insert("V".to_string(), vs);
                }
                let res = self.exec_command_line(&subcmd, quiet);
                if let Some(ob) = orig_b {
                    self.e_matrices.insert("b".to_string(), ob);
                }
                if let Some(ov) = orig_v {
                    self.e_matrices.insert("V".to_string(), ov);
                }
                res?;
                return Ok(());
            }
            "ic" => {
                let n = fit.n_total as f64;
                let k = fit.n_free as f64;
                let aic = -2.0 * fit.ll + 2.0 * k;
                let bic = -2.0 * fit.ll + k * n.ln();
                if !quiet {
                    crate::output::println!();
                    crate::output::println!("Akaike's information criterion and Bayesian information criterion");
                    crate::output::println!("-----------------------------------------------------------------------------");
                    crate::output::println!("{:<12} | {:>10} {:>14} {:>14} {:>12} {:>12}", "Model", "N", "ll(null)", "ll(model)", "df", "AIC", );
                    crate::output::println!("{:<12} | {:>10} {:>14} {:>14.4} {:>12.0} {:>12.4}", "sem", fit.n_total, ".", fit.ll, k, aic);
                    crate::output::println!("BIC = {:.4}", bic);
                }
                let mut sc = HashMap::new();
                sc.insert("N".to_string(), Cell::Number(n));
                sc.insert("aic".to_string(), Cell::Number(aic));
                sc.insert("bic".to_string(), Cell::Number(bic));
                (sc, HashMap::new())
            }
            "vce" => {
                if !quiet {
                    crate::output::println!("Covariance matrix of coefficients of sem model");
                }
                let mut m = HashMap::new();
                if let Some(v) = self.e_matrices.get("V").cloned() {
                    m.insert("V".to_string(), v);
                }
                (HashMap::new(), m)
            }
            "summarize" | "summ" | "sum" => {
                if !quiet {
                    crate::output::println!("Estimation sample summary (N = {})", fit.n_total);
                }
                (HashMap::new(), HashMap::new())
            }
            "scoretests" | "score" | "sc" => estat_scoretests(&fit, after, quiet),
            "ginvariant" | "ginv" | "gi" => estat_ginvariant(&fit, after, quiet),
            _ => {
                return Err(rc_err(
                    321,
                    format!("estat {sub} not valid after sem"),
                ));
            }
        };
        self.r_results.clear();
        self.r_matrices.clear();
        for (k, v) in sc {
            self.r_results.insert(k, v);
        }
        for (k, v) in mats {
            self.r_matrices.insert(k, v);
        }
        Ok(())
    }

    pub(super) fn exec_sem_predict(&mut self, rest: &str) -> Result<(), String> {
        let fit = self
            .last_sem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (main, opts) = split_comma(rest);
        let (vstr, _qual) = split_qualifiers(main)?;
        let mut names = split_names(&vstr);
        let mut mode = "xb";
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if low.starts_with("latent")
                || low.starts_with("lat")
                || low.starts_with("xblatent")
                || low.starts_with("xbl")
            {
                mode = "latent";
            } else if low == "xb" {
                mode = "xb";
            }
        }
        // Expand wildcard stub like `F*` or `yhat*`
        let target_count = if mode == "latent" {
            fit.ly_vars.len() + fit.lx_vars.len()
        } else {
            fit.oy_vars.len()
        };
        if names.len() == 1 && names[0].ends_with('*') {
            let prefix = names[0].trim_end_matches('*');
            names = (1..=target_count).map(|i| format!("{prefix}{i}")).collect();
        }
        let new_ds = predict_sem(&fit, ds, &names, mode)?;
        self.dataset = Some(new_ds);
        Ok(())
    }

    pub(super) fn exec_sem_margins(&mut self, _rest: &str, _quiet: bool) -> Result<(), String> {
        Err(rc_err(199, "margins after sem not yet implemented"))
    }

    pub(super) fn exec_gsem_estat(
        &mut self,
        sub: &str,
        after: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let fit = self
            .last_gsem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let low = sub.to_ascii_lowercase();
        let (sc, mats) = match low.as_str() {
            "eform" | "efor" | "efo" => estat_eform(&fit, after, quiet),
            "sd" => estat_sd(&fit, quiet),
            "lcprob" | "lcpr" => estat_lcprob(&fit, quiet),
            "lcmean" | "lcme" => estat_lcmean(&fit, quiet),
            "lcgof" | "lcgo" => estat_lcgof(&fit, quiet),
            "ic" => {
                let n = fit.n_obs as f64;
                let k = fit.free_theta.len() as f64;
                let aic = -2.0 * fit.ll + 2.0 * k;
                let bic = -2.0 * fit.ll + k * n.ln();
                if !quiet {
                    crate::output::println!("Akaike's information criterion and Bayesian information criterion");
                    crate::output::println!("  gsem   N = {}   ll = {:.4}   df = {:.0}   AIC = {:.4}   BIC = {:.4}", fit.n_obs, fit.ll, k, aic, bic);
                }
                let mut sc = HashMap::new();
                sc.insert("N".to_string(), Cell::Number(n));
                sc.insert("aic".to_string(), Cell::Number(aic));
                sc.insert("bic".to_string(), Cell::Number(bic));
                (sc, HashMap::new())
            }
            "vce" => {
                let mut m = HashMap::new();
                if let Some(v) = self.e_matrices.get("V").cloned() {
                    m.insert("V".to_string(), v);
                }
                (HashMap::new(), m)
            }
            "summarize" | "summ" | "sum" => {
                if !quiet {
                    crate::output::println!("Estimation sample summary (N = {})", fit.n_obs);
                }
                (HashMap::new(), HashMap::new())
            }
            _ => {
                return Err(rc_err(321, format!("estat {sub} not valid after gsem")));
            }
        };
        self.r_results.clear();
        self.r_matrices.clear();
        for (k, v) in sc {
            self.r_results.insert(k, v);
        }
        for (k, v) in mats {
            self.r_matrices.insert(k, v);
        }
        Ok(())
    }

    pub(super) fn exec_gsem_predict(&mut self, rest: &str) -> Result<(), String> {
        let fit = self
            .last_gsem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (main, opts) = split_comma(rest);
        let (vstr, _qual) = split_qualifiers(main)?;
        let mut names = split_names(&vstr);
        let mut mode = "mu";
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if low.starts_with("classposterior") || low.starts_with("classpost") {
                mode = "classposteriorpr";
            } else if low.starts_with("classpr") {
                mode = "classpr";
            } else if low.starts_with("latent") || low.starts_with("ebmean") {
                mode = "latent";
            } else if low.starts_with("ebmode") {
                mode = "ebmodes";
            } else if low == "eta" || low == "xb" {
                mode = "eta";
            } else if low == "pr" || low == "mu" {
                mode = "mu";
            }
        }
        let target_count = match mode {
            "classposteriorpr" | "classpr" => fit.n_classes,
            "latent" | "ebmodes" => fit.latents.len().max(1),
            _ => fit.endog.len().max(1),
        };
        if names.len() == 1 && names[0].ends_with('*') {
            let prefix = names[0].trim_end_matches('*');
            names = (1..=target_count).map(|i| format!("{prefix}{i}")).collect();
        }
        let new_ds = predict_gsem(&fit, ds, &names, mode)?;
        self.dataset = Some(new_ds);
        Ok(())
    }

    pub(super) fn exec_gsem_margins(&mut self, _rest: &str, _quiet: bool) -> Result<(), String> {
        Err(rc_err(199, "margins after gsem not yet implemented"))
    }

    pub(super) fn store_gsem_eclass(&mut self, fit: &GsemFitResult) {
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_sample = Some(fit.e_sample.clone());

        let m = fit.params.len();
        let col_names: Vec<String> = fit.params.iter().map(|p| p.col.clone()).collect();
        let col_eqs: Vec<String> = fit.params.iter().map(|p| p.eq.clone()).collect();
        let v_flat: Vec<f64> = fit
            .vce_mat
            .iter()
            .flat_map(|r| r.iter().copied())
            .collect();

        self.e_matrices.insert(
            "b".to_string(),
            StataMatrix {
                rows: 1,
                cols: m,
                data: fit.theta.clone(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec![String::new()],
                col_names: col_names.clone(),
                col_eqs: col_eqs.clone(),
            },
        );
        self.e_matrices.insert(
            "V".to_string(),
            StataMatrix {
                rows: m,
                cols: m,
                data: v_flat,
                row_names: col_names.clone(),
                row_eqs: col_eqs.clone(),
                col_names: col_names.clone(),
                col_eqs: col_eqs.clone(),
            },
        );

        let mut bc = HashMap::new();
        let mut sc = HashMap::new();
        for (i, pm) in fit.params.iter().enumerate() {
            bc.insert(pm.name.clone(), fit.theta[i]);
            sc.insert(pm.name.clone(), fit.vce_mat[i][i].max(0.0).sqrt());
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);

        self.e_results
            .insert("cmd".to_string(), Cell::String("gsem".to_string()));
        self.e_results.insert(
            "estat_cmd".to_string(),
            Cell::String("gsem_estat".to_string()),
        );
        self.e_results
            .insert("predict".to_string(), Cell::String("gsem_p".to_string()));
        self.e_results
            .insert("vce".to_string(), Cell::String("oim".to_string()));
        self.e_results
            .insert("vcetype".to_string(), Cell::String("OIM".to_string()));
        self.e_results
            .insert("N".to_string(), Cell::Number(fit.n_obs as f64));
        self.e_results
            .insert("N_groups".to_string(), Cell::Number(fit.n_groups as f64));
        self.e_results
            .insert("k_classes".to_string(), Cell::Number(fit.n_classes as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(fit.ll));
        self.e_results
            .insert("df_m".to_string(), Cell::Number(fit.free_theta.len() as f64));
        self.e_results
            .insert("rank".to_string(), Cell::Number(fit.free_theta.len() as f64));
        self.e_results.insert(
            "converged".to_string(),
            Cell::Number(if fit.converged { 1.0 } else { 0.0 }),
        );
        self.e_results
            .insert("ic".to_string(), Cell::Number(fit.iterations as f64));
        self.e_results.insert("rc".to_string(), Cell::Number(0.0));
        if let Some(ref gv) = fit.group_var {
            self.e_results
                .insert("groupvar".to_string(), Cell::String(gv.clone()));
        }
    }
}
