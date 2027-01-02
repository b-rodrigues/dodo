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
use crate::sem::linear_engine::{
    build_sem_r_table, eval_group_matrices, fit_linear_sem, print_sem_result,
};
use crate::sem::parser::parse_sem_command;
use crate::sem::sem_postest::{
    estat_eqgof, estat_eqtest, estat_framework, estat_ggof, estat_ginvariant, estat_gof,
    estat_mindices, estat_residuals, estat_scoretests, estat_stable, estat_teffects, predict_sem,
};
use crate::sem::ssd::{
    ssd_addgroup, ssd_build, ssd_describe, ssd_init, ssd_list, ssd_repair, ssd_set, ssd_status,
    ssd_unaddgroup,
};
use crate::sem::{GsemFamily, GsemFitResult, GsemPredictOpts, SemFitResult, SemMethod, SemVce, SvySemDesign};

fn build_svy_sem_design(
    ds: &crate::dataset::Dataset,
    psu_var: Option<&str>,
    strata_var: Option<&str>,
    pweight_var: Option<&str>,
    subpop_base: Option<&[bool]>,
    subpop_mask: Option<&[bool]>,
) -> Result<SvySemDesign, String> {
    let n = ds.row_count();
    let psu_col = psu_var.map(|v| ds.column_index(v)).transpose()?;
    let strata_col = strata_var.map(|v| ds.column_index(v)).transpose()?;
    let pw_col = pweight_var.map(|v| ds.column_index(v)).transpose()?;
    let mut psu_ids = Vec::with_capacity(n);
    let mut strata_ids = Vec::with_capacity(n);
    let mut weights = Vec::with_capacity(n);
    let mut design_psu_set = std::collections::HashSet::new();
    let mut design_psus = Vec::new();
    for r in 0..n {
        let h = strata_col
            .and_then(|c| ds.rows[r][c].as_number())
            .filter(|v| v.is_finite())
            .map(|v| v.round() as i64)
            .unwrap_or(1);
        let c = psu_col
            .and_then(|c| ds.rows[r][c].as_number())
            .filter(|v| v.is_finite())
            .map(|v| v.round() as i64)
            .unwrap_or(r as i64);
        let w = pw_col
            .and_then(|c| ds.rows[r][c].as_number())
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(if pw_col.is_some() { 0.0 } else { 1.0 });
        strata_ids.push(h);
        psu_ids.push(c);
        weights.push(w);
        let in_base = subpop_base
            .map(|m| m.get(r).copied().unwrap_or(true))
            .unwrap_or(true);
        if in_base && w > 0.0 && design_psu_set.insert((h, c)) {
            design_psus.push((h, c));
        }
    }
    let eff_sub = subpop_mask.map(|sm| {
        sm.iter()
            .enumerate()
            .map(|(i, &s)| s && subpop_base.and_then(|b| b.get(i).copied()).unwrap_or(true))
            .collect()
    });
    Ok(SvySemDesign {
        psu_ids,
        strata_ids,
        weights,
        subpop_mask: eff_sub,
        design_psus,
    })
}

fn strip_predict_storage_type(tokens: &[String]) -> (VariableType, Vec<String>) {
    if tokens.len() >= 2 {
        let ty = match tokens[0].to_ascii_lowercase().as_str() {
            "byte" => Some(VariableType::Byte),
            "int" => Some(VariableType::Int),
            "long" => Some(VariableType::Long),
            "float" => Some(VariableType::Float),
            "double" => Some(VariableType::Double),
            _ => None,
        };
        if let Some(t) = ty {
            return (t, tokens[1..].to_vec());
        }
    }
    (VariableType::Double, tokens.to_vec())
}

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
                self.data_changed = true;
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
                    |mname| {
                        self.mata.as_ref().and_then(|mata| {
                            match mata.get_global(mname) {
                                Some(crate::mata::Value::Real(rm)) => Some(StataMatrix {
                                    rows: rm.r,
                                    cols: rm.c,
                                    data: rm.d.clone(),
                                    row_names: vec![String::new(); rm.r],
                                    row_eqs: vec![String::new(); rm.r],
                                    col_names: vec![String::new(); rm.c],
                                    col_eqs: vec![String::new(); rm.c],
                                }),
                                _ => None,
                            }
                        })
                    },
                    quiet,
                )?;
                self.dataset = Some(new_ds);
                self.data_changed = true;
                Ok(())
            }
            "addgroup" | "addgr" | "addg" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let new_ds = ssd_addgroup(ds, after, quiet)?;
                self.dataset = Some(new_ds);
                self.data_changed = true;
                Ok(())
            }
            "unaddgroup" | "unaddgr" | "unaddg" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no observations"))?;
                let new_ds = ssd_unaddgroup(ds, after, quiet)?;
                self.dataset = Some(new_ds);
                self.data_changed = true;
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
                let mut clear = false;
                for opt in split_option_tokens(opts) {
                    if opt.trim().is_empty() {
                        continue;
                    }
                    if let Some(gv) = parse_paren_option(&opt, &["group", "gr"]) {
                        group_var = Some(gv.trim().to_string());
                    } else if opt.eq_ignore_ascii_case("clear") {
                        clear = true;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if self.data_changed && !clear {
                    return Err(rc_err(4, "no; data in memory would be lost"));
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
                    super::expand_varlist_columns(ds, varlist_s)?
                        .into_iter()
                        .map(|ci| ds.variables[ci].name.clone())
                        .filter(|v| group_var.as_deref() != Some(v.as_str()))
                        .collect()
                };
                if vars.is_empty() {
                    return Err(rc_err(100, "varlist required"));
                }
                let mask = self.selected_mask(ds, &qual)?;
                let new_ds = ssd_build(ds, &vars, group_var.as_deref(), &mask, quiet)?;
                self.dataset = Some(new_ds);
                self.data_changed = true;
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
                self.data_changed = true;
                Ok(())
            }
            _ => Err(rc_err(198, format!("unknown ssd subcommand '{sub_raw}'"))),
        }
    }

    fn clear_other_estimators_for_sem(&mut self, keep_sem: bool, keep_gsem: bool) {
        self.last_regression = None;
        self.last_bayes = None;
        self.last_lasso = None;
        self.last_arima = None;
        self.last_capm = None;
        self.last_arch = None;
        self.last_irt = None;
        self.last_fmm = None;
        if !keep_sem {
            self.last_sem = None;
        }
        if !keep_gsem {
            self.last_gsem = None;
        }
        self.last_choice_model = None;
        self.last_dsge = None;
        self.last_erm = None;
        self.last_me = None;
        self.mi_est_cache = None;
        self.last_meta_reg = None;
        self.last_meta_me = None;
        self.last_meta_mv = None;
        self.spatial.last_model = None;
    }

    pub(super) fn exec_sem(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_sem_with_svy(rest, false, None, None, None, None, None, quiet)
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn exec_sem_with_svy(
        &mut self,
        rest: &str,
        svy: bool,
        psu_var: Option<&str>,
        strata_var: Option<&str>,
        pweight_var: Option<&str>,
        subpop_base: Option<&[bool]>,
        subpop_mask: Option<&[bool]>,
        quiet: bool,
    ) -> Result<(), String> {
        let spec = parse_sem_command(rest, false, svy, self.level)?;
        if svy {
            if spec.weight.is_some() {
                return Err(rc_err(198, "weights are not allowed with the svy prefix"));
            }
            if spec.svy_vce_explicit {
                return Err(rc_err(198, "vce() is not allowed with the svy prefix"));
            }
        }
        if spec.is_replay {
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "sem") {
                return Err(rc_err(301, "last estimates not found"));
            }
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
        let svy_design = if svy {
            Some(build_svy_sem_design(
                ds,
                psu_var,
                strata_var,
                pweight_var,
                subpop_base,
                subpop_mask,
            )?)
        } else {
            None
        };
        let mut raw_cns: Vec<(usize, String)> = Vec::with_capacity(spec.constraint_ids.len());
        for &id in &spec.constraint_ids {
            let uid = id as usize;
            let def = self
                .constraints
                .get(&uid)
                .ok_or_else(|| rc_err(111, format!("constraint {uid} not defined")))?;
            raw_cns.push((uid, def.clone()));
        }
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
            svy_design.as_ref(),
        )?;
        self.store_sem_eclass(&fit);
        self.clear_other_estimators_for_sem(true, false);
        self.last_sem = Some(fit.clone());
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
        let vcetype_s = match &fit.spec.vce {
            SemVce::Oim => "OIM",
            SemVce::Eim => "EIM",
            SemVce::Opg => "OPG",
            SemVce::Robust | SemVce::Cluster(_) => "Robust",
            SemVce::Sbentler => "Satorra-Bentler",
        };
        if let Some((ns, np, pop_size, df_r)) = fit.svy_info {
            self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
            self.e_results.insert("vce".to_string(), Cell::String("linearized".to_string()));
            self.e_results.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
            self.e_results.insert("N_strata".to_string(), Cell::Number(ns as f64));
            self.e_results.insert("N_psu".to_string(), Cell::Number(np as f64));
            self.e_results.insert("N_pop".to_string(), Cell::Number(pop_size));
            self.e_results.insert("df_r".to_string(), Cell::Number(df_r as f64));
        } else {
            self.e_results
                .insert("vce".to_string(), Cell::String(vce_s.to_string()));
            self.e_results
                .insert("vcetype".to_string(), Cell::String(vcetype_s.to_string()));
        }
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
            .insert("df_m".to_string(), Cell::Number(fit.rank as f64));
        self.e_results
            .insert("rank".to_string(), Cell::Number(fit.rank as f64));
        self.e_results
            .insert("df_b".to_string(), Cell::Number(fit.df_b));
        self.e_results
            .insert("df_s".to_string(), Cell::Number(fit.df_s));
        self.e_results
            .insert("critvalue_b".to_string(), Cell::Number(fit.critvalue_b));
        self.e_results
            .insert("critvalue_s".to_string(), Cell::Number(fit.critvalue_s));
        self.e_results
            .insert("N_missing".to_string(), Cell::Number(fit.n_missing as f64));
        if let Some(nc) = fit.n_clust {
            self.e_results
                .insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if !fit.v_modelbased.is_empty() {
            let vmb_flat: Vec<f64> = fit
                .v_modelbased
                .iter()
                .flat_map(|r| r.iter().copied())
                .collect();
            self.e_matrices.insert(
                "V_modelbased".to_string(),
                StataMatrix {
                    rows: m,
                    cols: m,
                    data: vmb_flat,
                    row_names: col_names.clone(),
                    row_eqs: col_eqs.clone(),
                    col_names: col_names.clone(),
                    col_eqs: col_eqs.clone(),
                },
            );
        }
        if !fit.gradient.is_empty() {
            self.e_matrices.insert(
                "gradient".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: m,
                    data: fit.gradient.clone(),
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: col_names.clone(),
                    col_eqs: col_eqs.clone(),
                },
            );
        }
        if !fit.cns_mat.is_empty() {
            let nr = fit.cns_mat.len();
            let nc = fit.cns_mat[0].len();
            let mut cnames = col_names.clone();
            if nc == m + 1 {
                cnames.push("_r".to_string());
            }
            let mut ceqs = col_eqs.clone();
            if nc == m + 1 {
                ceqs.push(String::new());
            }
            let cflat: Vec<f64> = fit.cns_mat.iter().flat_map(|r| r.iter().copied()).collect();
            self.e_matrices.insert(
                "Cns".to_string(),
                StataMatrix {
                    rows: nr,
                    cols: nc,
                    data: cflat,
                    row_names: (1..=nr).map(|i| format!("r{i}")).collect(),
                    row_eqs: vec![String::new(); nr],
                    col_names: cnames,
                    col_eqs: ceqs,
                },
            );
        }
        self.e_matrices.insert(
            "groupvalue".to_string(),
            StataMatrix {
                rows: 1,
                cols: fit.groups.len(),
                data: fit.groups.iter().map(|g| g.group_id as f64).collect(),
                row_names: vec!["y1".to_string()],
                row_eqs: vec![String::new()],
                col_names: fit
                    .groups
                    .iter()
                    .map(|g| format!("g{}", g.group_id))
                    .collect(),
                col_eqs: vec![String::new(); fit.groups.len()],
            },
        );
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
        if !fit.oy_vars.is_empty()
            && !fit.ox_vars.is_empty()
            && fit.spec.xconditional
            && !fit.spec.noxconditional_explicit
        {
            self.e_results.insert("xconditional".to_string(), Cell::String("1".to_string()));
        } else {
            self.e_results.insert("xconditional".to_string(), Cell::String(String::new()));
        }
    }

    pub(super) fn exec_gsem(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_gsem_with_svy(rest, false, None, None, None, None, None, quiet)
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn exec_gsem_with_svy(
        &mut self,
        rest: &str,
        svy: bool,
        psu_var: Option<&str>,
        strata_var: Option<&str>,
        pweight_var: Option<&str>,
        subpop_base: Option<&[bool]>,
        subpop_mask: Option<&[bool]>,
        quiet: bool,
    ) -> Result<(), String> {
        let spec = parse_sem_command(rest, true, svy, self.level)?;
        if svy {
            if spec.weight.is_some() {
                return Err(rc_err(198, "weights are not allowed with the svy prefix"));
            }
            if spec.svy_vce_explicit {
                return Err(rc_err(198, "vce() is not allowed with the svy prefix"));
            }
        }
        if spec.is_replay {
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "gsem")
                || self.e_results.contains_key("cmd2")
            {
                return Err(rc_err(301, "last estimates not found"));
            }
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
        let svy_design = if svy {
            Some(build_svy_sem_design(
                ds,
                psu_var,
                strata_var,
                pweight_var,
                subpop_base,
                subpop_mask,
            )?)
        } else {
            None
        };
        let mut raw_cns: Vec<(usize, String)> = Vec::with_capacity(spec.constraint_ids.len());
        for &id in &spec.constraint_ids {
            let uid = id as usize;
            let def = self
                .constraints
                .get(&uid)
                .ok_or_else(|| rc_err(111, format!("constraint {uid} not defined")))?;
            raw_cns.push((uid, def.clone()));
        }
        let fit = fit_gsem(
            ds,
            &mask,
            spec.clone(),
            svy_design.as_ref(),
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
        self.store_gsem_eclass(&fit);
        self.clear_other_estimators_for_sem(false, true);
        self.last_gsem = Some(fit.clone());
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
                // Temporarily swap e(b)/e(V) with e(b_std)/e(V_std) and run allowed test/lincom/nlcom/testnl subcommand
                let mut subcmd = after.trim().trim_start_matches(':').trim().to_string();
                let cmd_tok = subcmd
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_ascii_lowercase();
                if !matches!(
                    cmd_tok.as_str(),
                    "test" | "tes" | "te" | "lincom" | "linco" | "linc" | "nlcom" | "nlco" | "nlc" | "testnl" | "testn"
                ) {
                    return Err(rc_err(
                        198,
                        format!("estat stdize: {cmd_tok} not allowed"),
                    ));
                }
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
                let k = fit.rank as f64;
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
        if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "sem") {
            return Err(rc_err(301, "last estimates not found"));
        }
        let fit = self
            .last_sem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if fit.is_ssd {
            return Err(rc_err(
                459,
                "predict not allowed after sem on summary statistics data",
            ));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (main, opts) = split_comma(rest);
        let (vstr, qual) = split_qualifiers(main)?;
        let pred_mask = self.selected_mask(ds, &qual)?;
        let (storage_type, mut names) = strip_predict_storage_type(&split_names(&vstr));
        let mut mode = "xb";
        let mut targets: Vec<String> = Vec::new();
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["latent", "lat", "xblatent", "xbl"]) {
                mode = "latent";
                targets = split_names(inner.trim());
            } else if let Some(inner) = parse_paren_option(&opt, &["xb"]) {
                mode = "xb";
                targets = split_names(inner.trim());
            } else if low.starts_with("latent")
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
        let target_count = if !targets.is_empty() {
            targets.len()
        } else if mode == "latent" {
            fit.ly_vars.len() + fit.lx_vars.len()
        } else {
            fit.oy_vars.len()
        };
        if names.len() == 1 && names[0].ends_with('*') {
            let prefix = names[0].trim_end_matches('*');
            names = (1..=target_count).map(|i| format!("{prefix}{i}")).collect();
        }
        let new_ds = predict_sem(&fit, ds, &names, mode, &targets, storage_type, &pred_mask)?;
        self.dataset = Some(new_ds);
        Ok(())
    }

    pub(super) fn exec_sem_margins(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "sem") {
            return Err(rc_err(301, "last estimates not found"));
        }
        let fit = self
            .last_sem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if fit.is_ssd {
            return Err(rc_err(
                459,
                "margins not allowed after sem on summary statistics data",
            ));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let (main, opts) = split_comma(rest);
        let (vstr, qual) = split_qualifiers(main)?;
        let main_var = vstr
            .split_whitespace()
            .next()
            .map(|s| s.strip_prefix("i.").unwrap_or(s).trim().to_string())
            .filter(|s| !s.is_empty());
        let qual_mask = self.selected_mask(ds, &qual)?;
        let mut target = fit.oy_vars.first().cloned().ok_or_else(|| rc_err(198, "no endogenous variable in sem model"))?;
        let mut level = fit.spec.level;
        let mut at_vals: Vec<(String, f64)> = Vec::new();
        let mut dydx_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["predict", "pr"]) {
                let it = inner.trim();
                if let Some(v) = parse_paren_option(it, &["outcome", "xb"]) {
                    target = v.trim().to_string();
                } else if !it.eq_ignore_ascii_case("xb") {
                    target = it.to_string();
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                for tok in inner.split_whitespace() {
                    if let Some((k, v)) = tok.split_once('=') {
                        if let Ok(num) = v.trim().parse::<f64>() {
                            at_vals.push((k.trim().to_string(), num));
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                for tok in split_names(inner.trim()) {
                    let cleaned = tok
                        .strip_prefix("i.")
                        .or_else(|| tok.strip_prefix("c."))
                        .unwrap_or(&tok);
                    if !cleaned.is_empty() {
                        dydx_vars.push(cleaned.to_string());
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    level = lv;
                }
            }
        }
        let Some(ti) = fit.oy_vars.iter().position(|v| v == &target) else {
            return Err(rc_err(111, format!("variable {target} not found in sem endogenous variables")));
        };
        for dv in &dydx_vars {
            if !fit.ox_vars.iter().any(|v| v == dv) {
                return Err(rc_err(
                    111,
                    format!("variable {dv} not found in sem model exogenous variables"),
                ));
            }
        }
        for (ak, _) in &at_vals {
            if !fit.ox_vars.iter().any(|v| v == ak) {
                return Err(rc_err(
                    111,
                    format!("variable {ak} not found in sem model exogenous variables"),
                ));
            }
        }
        let n_oy = fit.oy_vars.len();
        let n_ly = fit.ly_vars.len();
        let n_ox = fit.ox_vars.len();
        let n_lx = fit.lx_vars.len();
        let ne = n_oy + n_ly;
        let nx = n_ox + n_lx;
        let ng = fit.groups.len();
        let ox_cols: Vec<Option<usize>> = fit.ox_vars.iter().map(|v| ds.variable_index(v)).collect();
        let g_col = fit.spec.group_var.as_ref().and_then(|gv| ds.variable_index(gv));
        let w_col = fit.spec.weight.as_ref().and_then(|(_, wv)| ds.variable_index(wv));
        let level_grid: Vec<(String, Vec<(String, f64)>)> = if let Some(ref fv) = main_var {
            let fcol = ds.column_index(fv)?;
            let mut vals = std::collections::BTreeSet::new();
            for ri in 0..ds.row_count() {
                if fit.e_sample.get(ri).copied().unwrap_or(false) && qual_mask.get(ri).copied().unwrap_or(true) {
                    if let Some(v) = ds.rows[ri][fcol].as_number() {
                        if v.is_finite() {
                            vals.insert(v.round() as i64);
                        }
                    }
                }
            }
            vals.into_iter()
                .map(|lv| (format!("{lv}.{fv}"), vec![(fv.clone(), lv as f64)]))
                .collect()
        } else {
            vec![("_cons".to_string(), Vec::new())]
        };
        type SemMarginItem = (String, Vec<(String, f64)>, Option<String>);
        let eval_items: Vec<SemMarginItem> = if dydx_vars.is_empty() {
            level_grid
                .into_iter()
                .map(|(l, at)| (l, at, None))
                .collect()
        } else {
            let mut v = Vec::new();
            for (base_lbl, base_at) in &level_grid {
                for dv in &dydx_vars {
                    let lbl = if main_var.is_some() {
                        format!("{dv}@{base_lbl}")
                    } else {
                        dv.clone()
                    };
                    v.push((lbl, base_at.clone(), Some(dv.clone())));
                }
            }
            v
        };
        let eval_mean_for = |theta: &[f64], base_at: &[(String, f64)], delta_var: Option<(&str, f64)>| -> Option<(f64, usize)> {
            // Precompute reduced-form (I - Beta_g)^{-1} for every group g
            let mut gms = Vec::with_capacity(ng);
            let mut h_mats = Vec::with_capacity(ng);
            for gi in 0..ng {
                let gm = eval_group_matrices(&fit.params, theta, gi, n_oy, n_ly, n_ox, n_lx)?;
                let mut imb = vec![vec![0.0; ne]; ne];
                for (r, row) in imb.iter_mut().enumerate().take(ne) {
                    for (c, cell) in row.iter_mut().enumerate().take(ne) {
                        *cell = if r == c { 1.0 } else { 0.0 } - gm.beta[r][c];
                    }
                }
                let h = crate::regression::invert_matrix(&imb).ok()?;
                gms.push(gm);
                h_mats.push(h);
            }
            let mut sum = 0.0;
            let mut wsum = 0.0;
            let mut cnt = 0usize;
            for ri in 0..ds.row_count() {
                if !fit.e_sample.get(ri).copied().unwrap_or(false) || !qual_mask.get(ri).copied().unwrap_or(true) {
                    continue;
                }
                let gi = if let Some(gc) = g_col {
                    match ds.rows[ri][gc].as_number() {
                        Some(v) if v.is_finite() => {
                            let gid = v.round() as i64;
                            fit.groups.iter().position(|g| g.group_id == gid).unwrap_or(0)
                        }
                        _ => continue,
                    }
                } else {
                    0
                };
                let w = w_col
                    .and_then(|wc| ds.rows[ri][wc].as_number())
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .unwrap_or(1.0);
                let gm = &gms[gi];
                let h = &h_mats[gi];
                let mut rhs_e = gm.alpha.clone();
                let mut ok = true;
                for (j, xname) in fit.ox_vars.iter().enumerate() {
                    let mut xv = base_at
                        .iter()
                        .chain(at_vals.iter())
                        .find(|(k, _)| k == xname)
                        .map(|(_, v)| *v)
                        .or_else(|| ox_cols[j].and_then(|c| ds.rows[ri][c].as_number()));
                    if let Some((dv, dlt)) = delta_var {
                        if dv == xname {
                            xv = xv.map(|v| v + dlt);
                        }
                    }
                    match xv {
                        Some(v) if v.is_finite() => {
                            for (r, rv) in rhs_e.iter_mut().enumerate().take(ne) {
                                *rv += gm.gamma[r][j] * v;
                            }
                        }
                        _ => {
                            ok = false;
                            break;
                        }
                    }
                }
                // Include latent exogenous means kappa if any
                for lx_i in 0..(nx - n_ox) {
                    let kv = gm.kappa.get(n_ox + lx_i).copied().unwrap_or(0.0);
                    if kv != 0.0 {
                        for (r, rv) in rhs_e.iter_mut().enumerate().take(ne) {
                            *rv += gm.gamma[r][n_ox + lx_i] * kv;
                        }
                    }
                }
                if ok {
                    let mut pred = 0.0;
                    for c in 0..ne {
                        pred += h[ti][c] * rhs_e[c];
                    }
                    sum += w * pred;
                    wsum += w;
                    cnt += 1;
                }
            }
            if cnt > 0 && wsum > 0.0 { Some((sum / wsum, cnt)) } else { None }
        };
        let eval_vec = |theta: &[f64]| -> Option<(Vec<f64>, usize)> {
            let mut out = Vec::with_capacity(eval_items.len());
            let mut n_m = 0usize;
            for (_, base_at, dv_opt) in &eval_items {
                if let Some(ref dv) = dv_opt {
                    let h = 1e-5;
                    let (fp, n) = eval_mean_for(theta, base_at, Some((dv.as_str(), h)))?;
                    let (fm, _) = eval_mean_for(theta, base_at, Some((dv.as_str(), -h)))?;
                    out.push((fp - fm) / (2.0 * h));
                    n_m = n;
                } else {
                    let (v, n) = eval_mean_for(theta, base_at, None)?;
                    out.push(v);
                    n_m = n;
                }
            }
            Some((out, n_m))
        };
        let (ests, n_m) = eval_vec(&fit.theta).ok_or_else(|| rc_err(2000, "no observations"))?;
        let k = ests.len();
        let m = fit.theta.len();
        let mut jac = vec![vec![0.0; m]; k];
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        for j in 0..m {
            if fit.vce_mat[j][j] <= 0.0 {
                continue;
            }
            let h = 1e-6 * fit.theta[j].abs().max(1.0);
            tp[j] = fit.theta[j] + h;
            tm[j] = fit.theta[j] - h;
            if let (Some((fp, _)), Some((fm, _))) = (eval_vec(&tp), eval_vec(&tm)) {
                for r in 0..k {
                    jac[r][j] = (fp[r] - fm[r]) / (2.0 * h);
                }
            }
            tp[j] = fit.theta[j];
            tm[j] = fit.theta[j];
        }
        let mut vmat = vec![vec![0.0; k]; k];
        for a in 0..k {
            for b in 0..k {
                let mut s = 0.0;
                for p in 0..m {
                    for q in 0..m {
                        if jac[a][p] != 0.0 && jac[b][q] != 0.0 {
                            s += jac[a][p] * fit.vce_mat[p][q] * jac[b][q];
                        }
                    }
                }
                vmat[a][b] = s;
            }
        }
        let zcrit = crate::regression::normal_inv_cdf(0.5 + level / 200.0);
        let cnames: Vec<String> = eval_items.iter().map(|(l, _, _)| l.clone()).collect();
        if !quiet {
            crate::output::println!();
            crate::output::println!("Predictive margins                                 Number of obs = {:>10}", n_m);
            crate::output::println!("------------------------------------------------------------------------------");
            crate::output::println!("{:<18} | {:>11} {:>10} {:>7} {:>6} {:>11} {:>11}", "", if !dydx_vars.is_empty() { "dy/dx" } else { "Margin" }, "std. err.", "z", "P>|z|", format!("[{level:.0}% conf."), "interval]");
            println_sep();
            for r in 0..k {
                let est = ests[r];
                let se = vmat[r][r].max(0.0).sqrt();
                let z = if se > 0.0 { est / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
                crate::output::println!("{:>18} | {:>11.7} {:>10.7} {:>7.2} {:>6.3} {:>11.7} {:>11.7}", cnames[r], est, se, z, pv, est - zcrit * se, est + zcrit * se);
            }
            crate::output::println!("------------------------------------------------------------------------------");
        }
        fn println_sep() {
            crate::output::println!("-------------------+----------------------------------------------------------");
        }
        let mut tdata = vec![f64::NAN; 9 * k];
        for r in 0..k {
            let est = ests[r];
            let se = vmat[r][r].max(0.0).sqrt();
            let z = if se > 0.0 { est / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            tdata[r] = est;
            tdata[k + r] = se;
            tdata[2 * k + r] = z;
            tdata[3 * k + r] = pv;
            tdata[4 * k + r] = est - zcrit * se;
            tdata[5 * k + r] = est + zcrit * se;
            tdata[7 * k + r] = zcrit;
            tdata[8 * k + r] = 0.0;
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_m as f64));
        self.r_matrices.insert("b".to_string(), crate::sem::sem_postest::mat2d_to_stata(&[ests], vec!["y1".to_string()], cnames.clone()));
        self.r_matrices.insert("V".to_string(), crate::sem::sem_postest::mat2d_to_stata(&vmat, cnames.clone(), cnames.clone()));
        self.r_matrices.insert(
            "table".to_string(),
            StataMatrix {
                rows: 9,
                cols: k,
                data: tdata,
                row_names: ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].iter().map(|s| s.to_string()).collect(),
                row_eqs: vec![String::new(); 9],
                col_names: cnames,
                col_eqs: vec![String::new(); k],
            },
        );
        Ok(())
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
            "lcgof" | "lcgo" => estat_lcgof(&fit, quiet)?,
            "ic" => {
                let n = fit.effective_n_obs();
                let k = fit.free_theta.len() as f64;
                let aic = -2.0 * fit.ll + 2.0 * k;
                let bic = -2.0 * fit.ll + k * n.ln();
                if !quiet {
                    crate::output::println!("Akaike's information criterion and Bayesian information criterion");
                    crate::output::println!("  gsem   N = {}   ll = {:.4}   df = {:.0}   AIC = {:.4}   BIC = {:.4}", n.round() as usize, fit.ll, k, aic, bic);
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
                    crate::output::println!("Estimation sample summary (N = {})", fit.effective_n_obs().round() as usize);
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
        let (vstr, qual) = split_qualifiers(main)?;
        let pred_mask = self.selected_mask(ds, &qual)?;
        let (storage_type, mut names) = strip_predict_storage_type(&split_names(&vstr));
        let mut mode = "mu".to_string();
        let mut targets: Vec<String> = Vec::new();
        let mut outcome: Option<String> = None;
        let mut class_idx: Option<usize> = None;
        let mut fixedonly = false;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["outcome", "out"]) {
                outcome = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["class"]) {
                let c = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid class()"))?;
                if c == 0 {
                    return Err(rc_err(198, "class() must be >= 1"));
                }
                class_idx = Some(c - 1);
            } else if let Some(inner) = parse_paren_option(&opt, &["latent", "lat", "ebmean", "ebmeans"]) {
                mode = "latent".to_string();
                targets = split_names(inner.trim());
            } else if let Some(inner) = parse_paren_option(&opt, &["ebmode", "ebmodes"]) {
                mode = "ebmodes".to_string();
                targets = split_names(inner.trim());
            } else if let Some(inner) = parse_paren_option(&opt, &["conditional", "cond"]) {
                if inner.trim().eq_ignore_ascii_case("fixedonly") {
                    fixedonly = true;
                }
            } else if low == "fixedonly" {
                fixedonly = true;
            } else if low.starts_with("classposterior") || low.starts_with("classpost") {
                mode = "classposteriorpr".to_string();
            } else if low.starts_with("classpr") {
                mode = "classpr".to_string();
            } else if low.starts_with("latent") || low.starts_with("ebmean") {
                mode = "latent".to_string();
            } else if low.starts_with("ebmode") {
                mode = "ebmodes".to_string();
            } else if low == "eta" || low == "xb" {
                mode = "eta".to_string();
            } else if low == "pr" {
                mode = "pr".to_string();
            } else if low == "mu" {
                mode = "mu".to_string();
            }
        }
        let single_var_disc = !fit.endog.is_empty()
            && fit.endog.iter().all(|es| {
                es.var == fit.endog[0].var
                    && matches!(es.family, GsemFamily::Ordinal | GsemFamily::Multinomial)
            });
        let target_count = match mode.as_str() {
            "classposteriorpr" | "classpr" => {
                if class_idx.is_some() { 1 } else { fit.n_classes }
            }
            "latent" | "ebmodes" => {
                if !targets.is_empty() { targets.len() } else { fit.latents.len().max(1) }
            }
            _ => {
                if outcome.is_some() {
                    1
                } else if !targets.is_empty() {
                    targets.len()
                } else if single_var_disc
                    && (mode == "pr"
                        || (mode == "mu" && matches!(fit.endog[0].family, GsemFamily::Multinomial)))
                {
                    fit.endog[0].outcome_levels.len().max(1)
                } else {
                    fit.endog.len().max(1)
                }
            }
        };
        if names.len() == 1 && names[0].ends_with('*') {
            let prefix = names[0].trim_end_matches('*');
            names = (1..=target_count).map(|i| format!("{prefix}{i}")).collect();
        }
        let popts = GsemPredictOpts {
            mode,
            storage_type,
            targets,
            outcome,
            class_idx,
            fixedonly,
            pred_mask,
        };
        let new_ds = predict_gsem(&fit, ds, &names, &popts)?;
        self.dataset = Some(new_ds);
        Ok(())
    }

    pub(super) fn exec_gsem_margins(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let fit = self
            .last_gsem
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts) = split_comma(rest);
        let (vstr, qual) = split_qualifiers(main)?;
        let main_var = vstr
            .split_whitespace()
            .next()
            .map(|s| s.strip_prefix("i.").unwrap_or(s).trim().to_string())
            .filter(|s| !s.is_empty());
        let qual_mask = if let Some(ds) = self.dataset.as_ref() {
            self.selected_mask(ds, &qual)?
        } else {
            vec![true; fit.e_sample.len()]
        };
        let mut target = fit.endog.first().map(|e| e.var.clone()).ok_or_else(|| rc_err(198, "no outcome in gsem model"))?;
        let mut class_opt: Option<usize> = None;
        let mut want_eta = false;
        let mut want_pr = false;
        let mut fixedonly = false;
        let mut outcome_val: Option<i64> = None;
        let mut at_vals: Vec<(String, f64)> = Vec::new();
        let mut dydx_vars: Vec<String> = Vec::new();
        let mut level = fit.spec.level;
        let parse_outcome_arg = |ocs: &str, tgt: &mut String, ov: &mut Option<i64>| {
            let ocs = ocs.trim();
            if let Ok(lv) = ocs.parse::<i64>() {
                *ov = Some(lv);
            } else if let Some((lv_s, var_s)) = ocs.split_once('.') {
                if let Ok(lv) = lv_s.trim().parse::<i64>() {
                    *ov = Some(lv);
                    *tgt = var_s.trim().to_string();
                } else {
                    *tgt = ocs.to_string();
                }
            } else {
                *tgt = ocs.to_string();
            }
        };
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["predict", "pr"]) {
                for tok in split_option_tokens(&inner) {
                    let it = tok.trim();
                    if let Some(oc) = parse_paren_option(it, &["outcome", "out"]) {
                        parse_outcome_arg(&oc, &mut target, &mut outcome_val);
                    } else if let Some(cond) = parse_paren_option(it, &["conditional", "cond"]) {
                        if cond.trim().eq_ignore_ascii_case("fixedonly") {
                            fixedonly = true;
                        }
                    } else if let Some(ci) = parse_paren_option(it, &["class"]) {
                        if let Ok(c) = ci.trim().parse::<usize>() {
                            if c >= 1 {
                                class_opt = Some(c - 1);
                            }
                        }
                    } else if it.eq_ignore_ascii_case("eta") || it.eq_ignore_ascii_case("xb") {
                        want_eta = true;
                    } else if it.eq_ignore_ascii_case("pr") {
                        want_pr = true;
                    } else if it.eq_ignore_ascii_case("mu") {
                        want_pr = false;
                        want_eta = false;
                    } else if it.eq_ignore_ascii_case("fixedonly") {
                        fixedonly = true;
                    }
                }
            } else if let Some(oc) = parse_paren_option(&opt, &["outcome", "out"]) {
                parse_outcome_arg(&oc, &mut target, &mut outcome_val);
            } else if let Some(inner) = parse_paren_option(&opt, &["class"]) {
                if let Ok(c) = inner.trim().parse::<usize>() {
                    if c >= 1 {
                        class_opt = Some(c - 1);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                for tok in inner.split_whitespace() {
                    if let Some((k, v)) = tok.split_once('=') {
                        if let Ok(num) = v.trim().parse::<f64>() {
                            at_vals.push((k.trim().to_string(), num));
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                for tok in split_names(inner.trim()) {
                    let cleaned = tok
                        .strip_prefix("i.")
                        .or_else(|| tok.strip_prefix("c."))
                        .unwrap_or(&tok);
                    if !cleaned.is_empty() {
                        dydx_vars.push(cleaned.to_string());
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    level = lv;
                }
            }
        }
        let Some(es) = fit.endog.iter().find(|e| e.var == target) else {
            return Err(rc_err(111, format!("outcome {target} not found in gsem model")));
        };
        for dv in &dydx_vars {
            if !fit.var_data.contains_key(dv) {
                return Err(rc_err(111, format!("variable {dv} not found in gsem model")));
            }
        }
        for (ak, _) in &at_vals {
            if !fit.var_data.contains_key(ak) {
                return Err(rc_err(111, format!("variable {ak} not found in gsem model")));
            }
        }
        let is_mlogit = matches!(es.family, GsemFamily::Multinomial);
        let sib_mlogit: Vec<(i64, usize)> = if is_mlogit {
            fit.endog
                .iter()
                .enumerate()
                .filter(|(_, e2)| matches!(e2.family, GsemFamily::Multinomial) && e2.var == es.var)
                .map(|(j, e2)| {
                    (
                        crate::sem::gsem_postest::endog_mlogit_level(e2)
                            .unwrap_or(e2.base_outcome + 1),
                        j,
                    )
                })
                .collect()
        } else {
            Vec::new()
        };
        let obs_group: Vec<usize> = if fit.n_groups > 1 {
            if let Some(ref gv) = fit.group_var {
                if let Some(vals) = fit.var_data.get(gv) {
                    (0..fit.n_obs)
                        .map(|i| {
                            vals.get(i)
                                .and_then(|&x| x)
                                .and_then(|v| {
                                    let gid = v.round() as i64;
                                    fit.group_levels.iter().position(|&gl| gl == gid)
                                })
                                .unwrap_or(0)
                        })
                        .collect()
                } else {
                    vec![0; fit.n_obs]
                }
            } else {
                vec![0; fit.n_obs]
            }
        } else {
            vec![0; fit.n_obs]
        };
        let is_factor_var = |dv: &str| -> bool {
            let mut in_factor = false;
            let mut in_cont = false;
            let scan = |terms: &[crate::sem::GsemRhsDesignTerm], inf: &mut bool, inc: &mut bool| {
                for t in terms {
                    if t.factor_conditions.iter().any(|(fv, _)| fv == dv) {
                        *inf = true;
                    }
                    if t.cont_vars.iter().any(|cv| cv == dv) {
                        *inc = true;
                    }
                }
            };
            for e2 in &fit.endog {
                if e2.var == es.var {
                    scan(&e2.rhs_terms, &mut in_factor, &mut in_cont);
                }
            }
            scan(&fit.class_rhs, &mut in_factor, &mut in_cont);
            for ls in &fit.latents {
                scan(&ls.rhs_terms, &mut in_factor, &mut in_cont);
            }
            in_factor && !in_cont
        };
        let base_grid: Vec<(String, Vec<(String, f64)>)> = if let Some(ref fv) = main_var {
            if !fit.var_data.contains_key(fv) {
                return Err(rc_err(111, format!("variable {fv} not found in gsem model")));
            }
            let mut vals = std::collections::BTreeSet::new();
            if let Some(col) = fit.var_data.get(fv) {
                for (loc, &orig) in fit.sample_indices.iter().enumerate() {
                    if qual_mask.get(orig).copied().unwrap_or(true) {
                        if let Some(v) = col.get(loc).and_then(|&x| x) {
                            vals.insert(v.round() as i64);
                        }
                    }
                }
            }
            vals.into_iter()
                .map(|lv| (format!("{lv}.{fv}"), vec![(fv.clone(), lv as f64)]))
                .collect()
        } else {
            vec![(String::new(), Vec::new())]
        };
        enum DydxAction {
            Continuous(String),
            FactorContrast(String, i64, i64),
        }
        type GsemMarginItem = (String, Vec<(String, f64)>, Option<DydxAction>);
        let mut eval_plan: Vec<GsemMarginItem> = Vec::new();
        for (base_lbl, base_at) in &base_grid {
            if dydx_vars.is_empty() {
                let lbl = if base_lbl.is_empty() {
                    "_cons".to_string()
                } else {
                    base_lbl.clone()
                };
                eval_plan.push((lbl, base_at.clone(), None));
            } else {
                for dv in &dydx_vars {
                    if is_factor_var(dv) {
                        let mut flevels = std::collections::BTreeSet::new();
                        if let Some(col) = fit.var_data.get(dv) {
                            for (loc, &orig) in fit.sample_indices.iter().enumerate() {
                                if qual_mask.get(orig).copied().unwrap_or(true) {
                                    if let Some(v) = col.get(loc).and_then(|&x| x) {
                                        flevels.insert(v.round() as i64);
                                    }
                                }
                            }
                        }
                        let fvec: Vec<i64> = flevels.into_iter().collect();
                        if fvec.len() >= 2 {
                            let lv0 = fvec[0];
                            for &lv in &fvec[1..] {
                                let lbl = if !base_lbl.is_empty() {
                                    format!("{lv}.{dv}@{base_lbl}")
                                } else {
                                    format!("{lv}.{dv}")
                                };
                                eval_plan.push((
                                    lbl,
                                    base_at.clone(),
                                    Some(DydxAction::FactorContrast(dv.clone(), lv, lv0)),
                                ));
                            }
                        }
                    } else {
                        let lbl = if !base_lbl.is_empty() {
                            format!("{dv}@{base_lbl}")
                        } else {
                            dv.clone()
                        };
                        eval_plan.push((
                            lbl,
                            base_at.clone(),
                            Some(DydxAction::Continuous(dv.clone())),
                        ));
                    }
                }
            }
        }
        let (gh_m_n, gh_m_w) = crate::irt::gauss_hermite_standard_normal(7);
        let q_lat = if !fixedonly { fit.latents.len() } else { 0 };
        let build_lat_system = |theta: &[f64], c_cls: usize, g: usize| -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
            let mut b_lat = vec![vec![0.0; q_lat]; q_lat];
            for (r, b_row) in b_lat.iter_mut().enumerate().take(q_lat) {
                let rname = &fit.latents[r].full_name;
                for (pi, pm) in fit.params.iter().enumerate() {
                    if pm.is_aux
                        || pm.target_var != *rname
                        || pm.class_idx.unwrap_or(0) != c_cls
                        || pm.group_idx.unwrap_or(0) != g
                    {
                        continue;
                    }
                    for (c_i, slot) in b_row.iter_mut().enumerate().take(q_lat) {
                        let cname = &fit.latents[c_i].full_name;
                        if c_i != r && (pm.col == *cname || pm.col.ends_with(&format!("#{cname}"))) {
                            *slot += theta[pi];
                        }
                    }
                }
            }
            let mut i_minus_b = vec![vec![0.0; q_lat]; q_lat];
            for r in 0..q_lat {
                for c_i in 0..q_lat {
                    i_minus_b[r][c_i] = (if r == c_i { 1.0 } else { 0.0 }) - b_lat[r][c_i];
                }
            }
            let h_lat = crate::regression::invert_matrix(&i_minus_b).unwrap_or_else(|_| {
                let mut id = vec![vec![0.0; q_lat]; q_lat];
                for (r, row) in id.iter_mut().enumerate().take(q_lat) {
                    row[r] = 1.0;
                }
                id
            });
            let mut omega = vec![vec![0.0; q_lat]; q_lat];
            for (r, ls) in fit.latents.iter().enumerate().take(q_lat) {
                let rname = &ls.full_name;
                let v = fit
                    .param_map
                    .get(&format!("/var({rname})"))
                    .or_else(|| fit.param_map.get(&format!("/var(e.{rname})")))
                    .map(|&pi| theta[pi].max(0.0))
                    .unwrap_or(1.0);
                omega[r][r] = v;
            }
            #[allow(clippy::needless_range_loop)]
            for r in 0..q_lat {
                let rname = &fit.latents[r].full_name;
                for c_i in (r + 1)..q_lat {
                    let cname = &fit.latents[c_i].full_name;
                    let cv = fit
                        .param_map
                        .get(&format!("/cov({rname},{cname})"))
                        .or_else(|| fit.param_map.get(&format!("/cov({cname},{rname})")))
                        .or_else(|| fit.param_map.get(&format!("/cov(e.{rname},e.{cname})")))
                        .or_else(|| fit.param_map.get(&format!("/cov(e.{cname},e.{rname})")))
                        .map(|&pi| theta[pi])
                        .unwrap_or(0.0);
                    omega[r][c_i] = cv;
                    omega[c_i][r] = cv;
                }
            }
            let mut ho = vec![vec![0.0; q_lat]; q_lat];
            for i in 0..q_lat {
                for j in 0..q_lat {
                    let mut s = 0.0;
                    for k in 0..q_lat {
                        s += h_lat[i][k] * omega[k][j];
                    }
                    ho[i][j] = s;
                }
            }
            let mut sig = vec![vec![0.0; q_lat]; q_lat];
            for i in 0..q_lat {
                for j in 0..q_lat {
                    let mut s = 0.0;
                    for k in 0..q_lat {
                        s += ho[i][k] * h_lat[j][k];
                    }
                    sig[i][j] = s;
                }
            }
            (h_lat, sig)
        };
        let eval_term_at = |t: &crate::sem::GsemRhsDesignTerm, loc: usize, base_at: &[(String, f64)], delta_var: Option<(&str, f64)>| -> f64 {
            let mut val = 1.0;
            for &(ref fvar, flvl) in &t.factor_conditions {
                let mut fv = base_at
                    .iter()
                    .chain(at_vals.iter())
                    .find(|(k, _)| k == fvar)
                    .map(|(_, v)| *v)
                    .or_else(|| fit.var_data.get(fvar).and_then(|c| c.get(loc)).and_then(|&x| x));
                if let Some((dv, dlt)) = delta_var {
                    if dv == fvar {
                        fv = fv.map(|v| v + dlt);
                    }
                }
                match fv {
                    Some(x) if x.round() as i64 == flvl => {}
                    _ => return 0.0,
                }
            }
            for cv in &t.cont_vars {
                let mut xv = base_at
                    .iter()
                    .chain(at_vals.iter())
                    .find(|(k, _)| k == cv)
                    .map(|(_, v)| *v)
                    .or_else(|| fit.var_data.get(cv).and_then(|c| c.get(loc)).and_then(|&x| x));
                if let Some((dv, dlt)) = delta_var {
                    if dv == cv {
                        xv = xv.map(|v| v + dlt);
                    }
                }
                match xv {
                    Some(x) => val *= x,
                    None => return 0.0,
                }
            }
            val
        };
        let eval_eq_eta_m = |theta: &[f64], eq_s: &crate::sem::GsemEndogSpec, loc: usize, c: usize, g: usize, base_at: &[(String, f64)], delta_var: Option<(&str, f64)>| -> f64 {
            let mut eta = crate::sem::gsem_postest::eval_eq_offset_exposure(eq_s, &fit.var_data, loc);
            for (pi, pm) in fit.params.iter().enumerate() {
                if !crate::sem::gsem_postest::param_matches_endog(pm, eq_s)
                    || pm.class_idx.unwrap_or(0) != c
                    || pm.group_idx.unwrap_or(0) != g
                {
                    continue;
                }
                if pm.is_cons {
                    eta += theta[pi];
                } else if let Some(t) =
                    crate::sem::gsem_postest::match_rhs_term(&eq_s.rhs_terms, &pm.col, false)
                {
                    eta += theta[pi] * eval_term_at(t, loc, base_at, delta_var);
                }
            }
            eta
        };
        let eval_eq_lat_load = |theta: &[f64], eq_s: &crate::sem::GsemEndogSpec, loc: usize, c: usize, g: usize, base_at: &[(String, f64)], delta_var: Option<(&str, f64)>| -> Vec<f64> {
            let mut lam = vec![0.0; q_lat];
            for t in &eq_s.rhs_terms {
                if !t.is_latent {
                    continue;
                }
                let full = if let Some(ref ll) = t.latent_level {
                    format!("{}[{ll}]", t.latent_name.as_deref().unwrap_or(""))
                } else {
                    t.latent_name.clone().unwrap_or_default()
                };
                let Some(ri) = fit.latents.iter().position(|ls| ls.full_name == full) else {
                    continue;
                };
                if let Some(l_pi) = fit.params.iter().position(|pm| {
                    crate::sem::gsem_postest::param_matches_endog(pm, eq_s)
                        && pm.class_idx.unwrap_or(0) == c
                        && pm.group_idx.unwrap_or(0) == g
                        && (pm.col == t.label || pm.col.ends_with(&format!("#{}", t.label)))
                }) {
                    let mult = if !t.factor_conditions.is_empty() || !t.cont_vars.is_empty() {
                        eval_term_at(t, loc, base_at, delta_var)
                    } else {
                        1.0
                    };
                    lam[ri] += theta[l_pi] * mult;
                }
            }
            lam
        };
        let eval_mean_for = |theta: &[f64], base_at: &[(String, f64)], delta_var: Option<(&str, f64)>| -> (f64, usize) {
            let mut sum = 0.0;
            let mut wsum = 0.0;
            let mut cnt = 0usize;
            type MatPair = (Vec<Vec<f64>>, Vec<Vec<f64>>);
            let mut lat_sys_cache: HashMap<(usize, usize), MatPair> = HashMap::new();
            for (loc, &orig) in fit.sample_indices.iter().enumerate() {
                if !qual_mask.get(orig).copied().unwrap_or(true) {
                    continue;
                }
                let g = obs_group[loc];
                let w = fit.obs_weights.get(loc).copied().unwrap_or(1.0);
                let cls_weights: Vec<(usize, f64)> = if let Some(ci) = class_opt {
                    vec![(ci, 1.0)]
                } else if fit.n_classes > 1 {
                    let nc = fit.n_classes;
                    let mut logits = vec![0.0; nc];
                    let mut mx = 0.0f64;
                    for (c, slot) in logits.iter_mut().enumerate().skip(1) {
                        let mut l = 0.0;
                        for (pi, pm) in fit.params.iter().enumerate() {
                            if pm.is_aux
                                || pm.class_idx != Some(c)
                                || fit.endog.iter().any(|e| e.var == pm.target_var)
                            {
                                continue;
                            }
                            if pm.is_cons {
                                l += theta[pi];
                            } else if let Some(t) = crate::sem::gsem_postest::match_rhs_term(
                                &fit.class_rhs,
                                &pm.col,
                                false,
                            ) {
                                l += theta[pi] * eval_term_at(t, loc, base_at, delta_var);
                            }
                        }
                        *slot = l;
                        if l > mx {
                            mx = l;
                        }
                    }
                    let denom: f64 = logits.iter().map(|&l| (l - mx).exp()).sum();
                    (0..nc)
                        .map(|c| (c, if denom > 0.0 { (logits[c] - mx).exp() / denom } else { 1.0 / nc as f64 }))
                        .collect()
                } else {
                    vec![(0, 1.0)]
                };
                let mut mu_i = 0.0;
                for (c, pc) in cls_weights {
                    let base_eta = eval_eq_eta_m(theta, es, loc, c, g, base_at, delta_var);
                    let (aux1, cuts) = crate::sem::gsem_postest::eval_eq_aux_cuts(&fit, theta, es, c, g);
                    let trials = crate::sem::gsem_postest::eval_eq_trials(es, &fit.var_data, loc);
                    let mlogit_etas = if is_mlogit {
                        let mut v = Vec::with_capacity(sib_mlogit.len());
                        for &(lv, j) in &sib_mlogit {
                            v.push((lv, eval_eq_eta_m(theta, &fit.endog[j], loc, c, g, base_at, delta_var)));
                        }
                        Some(v)
                    } else {
                        None
                    };
                    let val_c = if q_lat > 0 {
                        let (h_lat, sig_u) = lat_sys_cache
                            .entry((c, g))
                            .or_insert_with(|| build_lat_system(theta, c, g));
                        let mut s_i = vec![0.0; q_lat];
                        for (r, ls) in fit.latents.iter().enumerate() {
                            for (pi, pm) in fit.params.iter().enumerate() {
                                if pm.is_aux
                                    || pm.target_var != ls.full_name
                                    || pm.class_idx.unwrap_or(0) != c
                                    || pm.group_idx.unwrap_or(0) != g
                                {
                                    continue;
                                }
                                if pm.is_cons {
                                    s_i[r] += theta[pi];
                                } else if let Some(t) = crate::sem::gsem_postest::match_rhs_term(
                                    &ls.rhs_terms,
                                    &pm.col,
                                    false,
                                ) {
                                    s_i[r] += theta[pi] * eval_term_at(t, loc, base_at, delta_var);
                                }
                            }
                        }
                        let mut mu_u = vec![0.0; q_lat];
                        for r in 0..q_lat {
                            for k in 0..q_lat {
                                mu_u[r] += h_lat[r][k] * s_i[k];
                            }
                        }
                        let lam = eval_eq_lat_load(theta, es, loc, c, g, base_at, delta_var);
                        let mean_z: f64 = (0..q_lat).map(|r| lam[r] * mu_u[r]).sum();
                        let mut var_z = 0.0;
                        for r in 0..q_lat {
                            for k in 0..q_lat {
                                var_z += lam[r] * sig_u[r][k] * lam[k];
                            }
                        }
                        let sd_z = var_z.max(0.0).sqrt();
                        if is_mlogit {
                            let sib_lams: Vec<Vec<f64>> = sib_mlogit
                                .iter()
                                .map(|&(_, j)| eval_eq_lat_load(theta, &fit.endog[j], loc, c, g, base_at, delta_var))
                                .collect();
                            let sib_means: Vec<f64> = sib_lams
                                .iter()
                                .map(|sl| (0..q_lat).map(|r| sl[r] * mu_u[r]).sum())
                                .collect();
                            if q_lat == 1 {
                                let sd0 = sig_u[0][0].max(0.0).sqrt();
                                if sd0 > 1e-12 && sib_lams.iter().any(|sl| sl[0].abs() > 1e-12) {
                                    let mut integ = 0.0;
                                    for (kn, &z) in gh_m_n.iter().enumerate() {
                                        let shifted_ml: Vec<(i64, f64)> = mlogit_etas
                                            .as_ref()
                                            .unwrap()
                                            .iter()
                                            .enumerate()
                                            .map(|(si, &(lv, ev))| (lv, ev + sib_means[si] + sib_lams[si][0] * sd0 * z))
                                            .collect();
                                        integ += gh_m_w[kn]
                                            * crate::sem::gsem_postest::eval_gsem_pred_value(
                                                es,
                                                base_eta + mean_z + lam[0] * sd0 * z,
                                                aux1,
                                                &cuts,
                                                trials,
                                                want_eta,
                                                want_pr,
                                                outcome_val,
                                                Some(&shifted_ml),
                                            );
                                    }
                                    integ
                                } else {
                                    let shifted_ml: Vec<(i64, f64)> = mlogit_etas
                                        .as_ref()
                                        .unwrap()
                                        .iter()
                                        .enumerate()
                                        .map(|(si, &(lv, ev))| (lv, ev + sib_means[si]))
                                        .collect();
                                    crate::sem::gsem_postest::eval_gsem_pred_value(
                                        es,
                                        base_eta + mean_z,
                                        aux1,
                                        &cuts,
                                        trials,
                                        want_eta,
                                        want_pr,
                                        outcome_val,
                                        Some(&shifted_ml),
                                    )
                                }
                            } else if q_lat == 2 {
                                let l00 = sig_u[0][0].max(0.0).sqrt();
                                let l10 = if l00 > 1e-12 { sig_u[1][0] / l00 } else { 0.0 };
                                let l11 = (sig_u[1][1] - l10 * l10).max(0.0).sqrt();
                                if (l00 > 1e-12 || l11 > 1e-12)
                                    && sib_lams.iter().any(|sl| sl[0].abs() > 1e-12 || sl[1].abs() > 1e-12)
                                {
                                    let mut integ = 0.0;
                                    for (k0, &z0) in gh_m_n.iter().enumerate() {
                                        let u0 = l00 * z0;
                                        for (k1, &z1) in gh_m_n.iter().enumerate() {
                                            let u1 = l10 * z0 + l11 * z1;
                                            let w2 = gh_m_w[k0] * gh_m_w[k1];
                                            let shifted_ml: Vec<(i64, f64)> = mlogit_etas
                                                .as_ref()
                                                .unwrap()
                                                .iter()
                                                .enumerate()
                                                .map(|(si, &(lv, ev))| {
                                                    (lv, ev + sib_means[si] + sib_lams[si][0] * u0 + sib_lams[si][1] * u1)
                                                })
                                                .collect();
                                            integ += w2
                                                * crate::sem::gsem_postest::eval_gsem_pred_value(
                                                    es,
                                                    base_eta + mean_z + lam[0] * u0 + lam[1] * u1,
                                                    aux1,
                                                    &cuts,
                                                    trials,
                                                    want_eta,
                                                    want_pr,
                                                    outcome_val,
                                                    Some(&shifted_ml),
                                                );
                                        }
                                    }
                                    integ
                                } else {
                                    let shifted_ml: Vec<(i64, f64)> = mlogit_etas
                                        .as_ref()
                                        .unwrap()
                                        .iter()
                                        .enumerate()
                                        .map(|(si, &(lv, ev))| (lv, ev + sib_means[si]))
                                        .collect();
                                    crate::sem::gsem_postest::eval_gsem_pred_value(
                                        es,
                                        base_eta + mean_z,
                                        aux1,
                                        &cuts,
                                        trials,
                                        want_eta,
                                        want_pr,
                                        outcome_val,
                                        Some(&shifted_ml),
                                    )
                                }
                            } else {
                                let shifted_ml: Vec<(i64, f64)> = mlogit_etas
                                    .as_ref()
                                    .unwrap()
                                    .iter()
                                    .enumerate()
                                    .map(|(si, &(lv, ev))| (lv, ev + sib_means[si]))
                                    .collect();
                                crate::sem::gsem_postest::eval_gsem_pred_value(
                                    es,
                                    base_eta + mean_z,
                                    aux1,
                                    &cuts,
                                    trials,
                                    want_eta,
                                    want_pr,
                                    outcome_val,
                                    Some(&shifted_ml),
                                )
                            }
                        } else if sd_z > 1e-12 {
                            let mut integ = 0.0;
                            for (kn, &z) in gh_m_n.iter().enumerate() {
                                integ += gh_m_w[kn]
                                    * crate::sem::gsem_postest::eval_gsem_pred_value(
                                        es,
                                        base_eta + mean_z + sd_z * z,
                                        aux1,
                                        &cuts,
                                        trials,
                                        want_eta,
                                        want_pr,
                                        outcome_val,
                                        mlogit_etas.as_deref(),
                                    );
                            }
                            integ
                        } else {
                            crate::sem::gsem_postest::eval_gsem_pred_value(
                                es,
                                base_eta + mean_z,
                                aux1,
                                &cuts,
                                trials,
                                want_eta,
                                want_pr,
                                outcome_val,
                                mlogit_etas.as_deref(),
                            )
                        }
                    } else {
                        crate::sem::gsem_postest::eval_gsem_pred_value(
                            es,
                            base_eta,
                            aux1,
                            &cuts,
                            trials,
                            want_eta,
                            want_pr,
                            outcome_val,
                            mlogit_etas.as_deref(),
                        )
                    };
                    mu_i += pc * val_c;
                }
                if mu_i.is_finite() {
                    sum += w * mu_i;
                    wsum += w;
                    cnt += 1;
                }
            }
            (if wsum > 0.0 { sum / wsum } else { f64::NAN }, cnt)
        };
        let eval_vec = |theta: &[f64]| -> (Vec<f64>, usize) {
            let mut out = Vec::with_capacity(eval_plan.len());
            let mut n_m = 0usize;
            for (_, base_at, action) in &eval_plan {
                match action {
                    Some(DydxAction::FactorContrast(dv, lv, lv0)) => {
                        let mut at1 = base_at.clone();
                        at1.push((dv.clone(), *lv as f64));
                        let mut at0 = base_at.clone();
                        at0.push((dv.clone(), *lv0 as f64));
                        let (f1, n) = eval_mean_for(theta, &at1, None);
                        let (f0, _) = eval_mean_for(theta, &at0, None);
                        out.push(f1 - f0);
                        n_m = n;
                    }
                    Some(DydxAction::Continuous(dv)) => {
                        let h = 1e-5;
                        let (fp, n) = eval_mean_for(theta, base_at, Some((dv.as_str(), h)));
                        let (fm, _) = eval_mean_for(theta, base_at, Some((dv.as_str(), -h)));
                        out.push((fp - fm) / (2.0 * h));
                        n_m = n;
                    }
                    None => {
                        let (v, n) = eval_mean_for(theta, base_at, None);
                        out.push(v);
                        n_m = n;
                    }
                }
            }
            (out, n_m)
        };
        let (ests, n_m) = eval_vec(&fit.theta);
        let k = ests.len();
        let m = fit.theta.len();
        let mut jac = vec![vec![0.0; m]; k];
        let mut tp = fit.theta.clone();
        let mut tm = fit.theta.clone();
        for j in 0..m {
            if fit.vce_mat[j][j] <= 0.0 {
                continue;
            }
            let h = 1e-6 * fit.theta[j].abs().max(1.0);
            tp[j] = fit.theta[j] + h;
            tm[j] = fit.theta[j] - h;
            let (fp, _) = eval_vec(&tp);
            let (fm, _) = eval_vec(&tm);
            for r in 0..k {
                jac[r][j] = (fp[r] - fm[r]) / (2.0 * h);
            }
            tp[j] = fit.theta[j];
            tm[j] = fit.theta[j];
        }
        let mut vmat = vec![vec![0.0; k]; k];
        for a in 0..k {
            for b in 0..k {
                let mut s = 0.0;
                for p in 0..m {
                    for q in 0..m {
                        if jac[a][p] != 0.0 && jac[b][q] != 0.0 {
                            s += jac[a][p] * fit.vce_mat[p][q] * jac[b][q];
                        }
                    }
                }
                vmat[a][b] = s;
            }
        }
        let zcrit = crate::regression::normal_inv_cdf(0.5 + level / 200.0);
        let cnames: Vec<String> = eval_plan.iter().map(|(l, _, _)| l.clone()).collect();
        if !quiet {
            crate::output::println!();
            crate::output::println!("Predictive margins                                 Number of obs = {:>10}", n_m);
            crate::output::println!("------------------------------------------------------------------------------");
            crate::output::println!("{:<18} | {:>11} {:>10} {:>7} {:>6} {:>11} {:>11}", "", if !dydx_vars.is_empty() { "dy/dx" } else { "Margin" }, "std. err.", "z", "P>|z|", format!("[{level:.0}% conf."), "interval]");
            crate::output::println!("-------------------+----------------------------------------------------------");
            for r in 0..k {
                let est = ests[r];
                let se = vmat[r][r].max(0.0).sqrt();
                let z = if se > 0.0 { est / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
                crate::output::println!("{:>18} | {:>11.7} {:>10.7} {:>7.2} {:>6.3} {:>11.7} {:>11.7}", cnames[r], est, se, z, pv, est - zcrit * se, est + zcrit * se);
            }
            crate::output::println!("------------------------------------------------------------------------------");
        }
        let mut tdata = vec![f64::NAN; 9 * k];
        for r in 0..k {
            let est = ests[r];
            let se = vmat[r][r].max(0.0).sqrt();
            let z = if se > 0.0 { est / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            tdata[r] = est;
            tdata[k + r] = se;
            tdata[2 * k + r] = z;
            tdata[3 * k + r] = pv;
            tdata[4 * k + r] = est - zcrit * se;
            tdata[5 * k + r] = est + zcrit * se;
            tdata[7 * k + r] = zcrit;
            tdata[8 * k + r] = 0.0;
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_m as f64));
        self.r_matrices.insert("b".to_string(), crate::sem::sem_postest::mat2d_to_stata(&[ests], vec!["y1".to_string()], cnames.clone()));
        self.r_matrices.insert("V".to_string(), crate::sem::sem_postest::mat2d_to_stata(&vmat, cnames.clone(), cnames.clone()));
        self.r_matrices.insert(
            "table".to_string(),
            StataMatrix {
                rows: 9,
                cols: k,
                data: tdata,
                row_names: ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].iter().map(|s| s.to_string()).collect(),
                row_eqs: vec![String::new(); 9],
                col_names: cnames,
                col_eqs: vec![String::new(); k],
            },
        );
        Ok(())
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
        if let Some((ns, np, pop_size, df_r)) = fit.svy_info {
            self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
            self.e_results.insert("vce".to_string(), Cell::String("linearized".to_string()));
            self.e_results.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
            self.e_results.insert("N_strata".to_string(), Cell::Number(ns as f64));
            self.e_results.insert("N_psu".to_string(), Cell::Number(np as f64));
            self.e_results.insert("N_pop".to_string(), Cell::Number(pop_size));
            self.e_results.insert("df_r".to_string(), Cell::Number(df_r as f64));
        } else {
            let (vce_s, vcetype_s) = match &fit.spec.vce {
                SemVce::Robust => ("robust", "Robust"),
                SemVce::Cluster(_) => ("cluster", "Robust"),
                SemVce::Opg => ("opg", "OPG"),
                _ => ("oim", "OIM"),
            };
            self.e_results
                .insert("vce".to_string(), Cell::String(vce_s.to_string()));
            self.e_results
                .insert("vcetype".to_string(), Cell::String(vcetype_s.to_string()));
        }
        let n_reported = fit.effective_n_obs();
        self.e_results
            .insert("N".to_string(), Cell::Number(n_reported));
        self.e_results
            .insert("N_groups".to_string(), Cell::Number(fit.n_groups as f64));
        self.e_results
            .insert("k_classes".to_string(), Cell::Number(fit.n_classes as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(fit.ll));
        self.e_results
            .insert("df_m".to_string(), Cell::Number(fit.free_theta.len() as f64));
        self.e_results
            .insert("rank".to_string(), Cell::Number(fit.free_theta.len() as f64));
        self.e_results
            .insert("k".to_string(), Cell::Number(fit.params.len() as f64));
        let mut depvars: Vec<String> = Vec::new();
        for es in &fit.endog {
            if !depvars.contains(&es.var) {
                depvars.push(es.var.clone());
            }
        }
        let eqnames: Vec<String> = fit
            .endog
            .iter()
            .map(crate::sem::gsem_postest::endog_eq_name)
            .collect();
        self.e_results
            .insert("k_dv".to_string(), Cell::Number(depvars.len() as f64));
        self.e_results
            .insert("k_eq".to_string(), Cell::Number(fit.endog.len() as f64));
        self.e_results
            .insert("k_rc".to_string(), Cell::Number(fit.latents.len() as f64));
        self.e_results
            .insert("k_rs".to_string(), Cell::Number(0.0));
        self.e_results
            .insert("n_quad".to_string(), Cell::Number(fit.intpoints as f64));
        self.e_results
            .insert("depvar".to_string(), Cell::String(depvars.join(" ")));
        self.e_results
            .insert("eqnames".to_string(), Cell::String(eqnames.join(" ")));
        let intmethod_s = match fit.intmethod {
            crate::sem::IntMethod::Mvaghermite => "mvaghermite",
            crate::sem::IntMethod::Ghermite => "ghermite",
            crate::sem::IntMethod::Laplace => "laplace",
        };
        self.e_results
            .insert("intmethod".to_string(), Cell::String(intmethod_s.to_string()));
        for (i, es) in fit.endog.iter().enumerate() {
            let idx = i + 1;
            let fam_s = match &es.family {
                crate::sem::GsemFamily::Gaussian => "gaussian",
                crate::sem::GsemFamily::Bernoulli => "bernoulli",
                crate::sem::GsemFamily::Binomial { .. } => "binomial",
                crate::sem::GsemFamily::Ordinal => "ordinal",
                crate::sem::GsemFamily::Multinomial => "multinomial",
                crate::sem::GsemFamily::Poisson => "poisson",
                crate::sem::GsemFamily::Nbinomial { .. } => "nbinomial",
                crate::sem::GsemFamily::Gamma => "gamma",
                crate::sem::GsemFamily::Beta => "beta",
                crate::sem::GsemFamily::Pointmass => "pointmass",
                crate::sem::GsemFamily::Exponential => "exponential",
                crate::sem::GsemFamily::Weibull => "weibull",
                crate::sem::GsemFamily::Loglogistic => "loglogistic",
                crate::sem::GsemFamily::Lognormal => "lognormal",
            };
            let lnk_s = match &es.link {
                crate::sem::GsemLink::Identity => "identity",
                crate::sem::GsemLink::Log => "log",
                crate::sem::GsemLink::Logit => "logit",
                crate::sem::GsemLink::Probit => "probit",
                crate::sem::GsemLink::Cloglog => "cloglog",
            };
            self.e_results
                .insert(format!("family{idx}"), Cell::String(fam_s.to_string()));
            self.e_results
                .insert(format!("link{idx}"), Cell::String(lnk_s.to_string()));
            if let Some(ref off) = es.offset {
                self.e_results
                    .insert(format!("offset{idx}"), Cell::String(off.clone()));
            }
            if !es.outcome_levels.is_empty() {
                let mat = StataMatrix {
                    rows: 1,
                    cols: es.outcome_levels.len(),
                    data: es.outcome_levels.iter().map(|&v| v as f64).collect(),
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: (1..=es.outcome_levels.len())
                        .map(|j| format!("c{j}"))
                        .collect(),
                    col_eqs: vec![String::new(); es.outcome_levels.len()],
                };
                if matches!(es.family, crate::sem::GsemFamily::Ordinal) {
                    self.e_matrices.insert(format!("cat{idx}"), mat);
                } else if matches!(es.family, crate::sem::GsemFamily::Multinomial) {
                    self.e_matrices.insert(format!("out{idx}"), mat);
                }
            }
        }
        if !fit.eq_nobs.is_empty() {
            let eq_n_data: Vec<f64> = if fit.is_fweight() {
                fit.eq_nobs
                    .iter()
                    .map(|(v, _)| {
                        fit.var_data
                            .get(v)
                            .map(|col| {
                                col.iter()
                                    .enumerate()
                                    .filter(|(_, x)| x.is_some())
                                    .map(|(i, _)| fit.obs_weights.get(i).copied().unwrap_or(1.0))
                                    .sum::<f64>()
                                    .round()
                            })
                            .unwrap_or(n_reported)
                    })
                    .collect()
            } else {
                fit.eq_nobs.iter().map(|(_, n)| *n as f64).collect()
            };
            self.e_matrices.insert(
                "_N".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: fit.eq_nobs.len(),
                    data: eq_n_data,
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: fit.eq_nobs.iter().map(|(v, _)| v.clone()).collect(),
                    col_eqs: vec![String::new(); fit.eq_nobs.len()],
                },
            );
        }
        let nobs_data: Vec<f64> = if fit.n_groups <= 1 {
            vec![n_reported]
        } else if let Some(ref gv) = fit.group_var {
            if let Some(vals) = fit.var_data.get(gv) {
                let is_fw = fit.is_fweight();
                fit.group_levels
                    .iter()
                    .map(|&gl| {
                        vals.iter()
                            .enumerate()
                            .filter(|(_, v)| v.is_some_and(|x| x.round() as i64 == gl))
                            .map(|(i, _)| {
                                if is_fw {
                                    fit.obs_weights.get(i).copied().unwrap_or(1.0)
                                } else {
                                    1.0
                                }
                            })
                            .sum::<f64>()
                            .round()
                    })
                    .collect()
            } else {
                vec![n_reported; fit.n_groups]
            }
        } else {
            vec![n_reported; fit.n_groups]
        };
        self.e_matrices.insert(
            "nobs".to_string(),
            StataMatrix {
                rows: 1,
                cols: fit.n_groups,
                data: nobs_data,
                row_names: vec!["y1".to_string()],
                row_eqs: vec![String::new()],
                col_names: (1..=fit.n_groups).map(|g| format!("g{g}")).collect(),
                col_eqs: vec![String::new(); fit.n_groups],
            },
        );
        if fit.n_groups > 1 {
            self.e_matrices.insert(
                "groupvalue".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: fit.group_levels.len(),
                    data: fit.group_levels.iter().map(|&v| v as f64).collect(),
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: fit
                        .group_levels
                        .iter()
                        .map(|g| format!("g{g}"))
                        .collect(),
                    col_eqs: vec![String::new(); fit.group_levels.len()],
                },
            );
        }
        if !fit.v_modelbased.is_empty() {
            let vmb_flat: Vec<f64> = fit
                .v_modelbased
                .iter()
                .flat_map(|r| r.iter().copied())
                .collect();
            self.e_matrices.insert(
                "V_modelbased".to_string(),
                StataMatrix {
                    rows: m,
                    cols: m,
                    data: vmb_flat,
                    row_names: col_names.clone(),
                    row_eqs: col_eqs.clone(),
                    col_names: col_names.clone(),
                    col_eqs: col_eqs.clone(),
                },
            );
        }
        if !fit.gradient.is_empty() {
            self.e_matrices.insert(
                "gradient".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: m,
                    data: fit.gradient.clone(),
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: col_names.clone(),
                    col_eqs: col_eqs.clone(),
                },
            );
        }
        if !fit.cns_mat.is_empty() {
            let nr = fit.cns_mat.len();
            let nc = fit.cns_mat[0].len();
            let mut cnames = col_names.clone();
            if nc == m + 1 {
                cnames.push("_r".to_string());
            }
            let mut ceqs = col_eqs.clone();
            if nc == m + 1 {
                ceqs.push(String::new());
            }
            let cflat: Vec<f64> = fit.cns_mat.iter().flat_map(|r| r.iter().copied()).collect();
            self.e_matrices.insert(
                "Cns".to_string(),
                StataMatrix {
                    rows: nr,
                    cols: nc,
                    data: cflat,
                    row_names: (1..=nr).map(|i| format!("r{i}")).collect(),
                    row_eqs: vec![String::new(); nr],
                    col_names: cnames,
                    col_eqs: ceqs,
                },
            );
        }
        if let Some(nc) = fit.n_clust {
            self.e_results
                .insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if let Some(ref lc) = fit.lclass_name {
            self.e_results
                .insert("lclass".to_string(), Cell::String(lc.clone()));
            self.e_matrices.insert(
                "lclass_k_levels".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: 1,
                    data: vec![fit.n_classes as f64],
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: vec![lc.clone()],
                    col_eqs: vec![String::new()],
                },
            );
            self.e_matrices.insert(
                "lclass_bases".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: 1,
                    data: vec![1.0],
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec![String::new()],
                    col_names: vec![lc.clone()],
                    col_eqs: vec![String::new()],
                },
            );
        }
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
