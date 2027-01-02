//! Interpreter dispatch for Stata 19 `[ME]` estimation commands, `estat` subcommands,
//! `predict`, `margins`, and small-sample `small` inference hooks.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::HashMap;

use crate::dataset::Cell;
use crate::errors::rc_err;
use crate::interpreter::{
    parse_paren_option, split_comma, split_option_tokens, split_qualifiers, Interpreter, Qualifiers,
};
use dta::stata::dta::variable_type::VariableType;
use crate::me::display::format_me_output;
use crate::me::estat::{
    exec_estat_df, exec_estat_group, exec_estat_icc, exec_estat_recovariance, exec_estat_sd,
    exec_estat_wcorrelation,
};
use crate::me::glmm::{
    fit_glmm_model, normal_pred_pr, predict_glmm, surv_cond_mean, surv_marg_hazard, surv_marg_surv,
    GlmmCondMode, GlmmPredictMode,
};
use crate::me::mixed::{
    compute_linear_contrast_df, fit_mixed_model, predict_mixed, MixedPredictMode,
};
use crate::me::parser::parse_me_command;
use crate::me::{MeCommand, MeFittedModel, MeVce};
use crate::regression::{
    f_sf, normal_cdf, normal_inv_cdf, t_inv_two_sided, t_two_sided_p, FittedRegression, ModelKind,
    VceMode,
};

impl Interpreter {
    pub(super) fn active_me(&self) -> Option<&MeFittedModel> {
        let cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => s.as_str(),
            _ => return None,
        };
        let cmd2 = match self.e_results.get("cmd2") {
            Some(Cell::String(s)) => s.as_str(),
            _ => "",
        };
        let me = self.last_me.as_ref()?;
        let matches_cmd = match me.cmd {
            MeCommand::Mixed => cmd == "mixed",
            MeCommand::Menl => cmd == "menl",
            MeCommand::Mestreg => cmd == "gsem" && cmd2 == "mestreg",
            MeCommand::Meglm => cmd == "meglm" && cmd2.is_empty(),
            other => cmd == "meglm" && cmd2 == other.as_str(),
        };
        matches_cmd.then_some(me)
    }

    pub(super) fn build_me_companion_regression(&self, m: &MeFittedModel) -> FittedRegression {
        let p = m.b.len();
        let depvar_col = m.depvar_cols.first().copied().unwrap_or(0);
        let depvar_name = m.depvars.first().cloned().unwrap_or_default();
        let active_names: Vec<String> = (0..p)
            .map(|i| {
                if i < m.k_f && m.cmd != MeCommand::Menl {
                    return m.b_names[i].clone();
                }
                let eq = &m.b_eqs[i];
                let nm = &m.b_names[i];
                if eq == "/" {
                    format!("/{nm}")
                } else if eq.is_empty() {
                    nm.clone()
                } else {
                    format!("{eq}:{nm}")
                }
            })
            .collect();
        let active_terms: Vec<crate::regression::DesignTerm> = m
            .x_terms
            .iter()
            .enumerate()
            .filter(|(j, _)| !m.x_omitted.get(*j).copied().unwrap_or(false))
            .map(|(_, t)| t.clone())
            .collect();
        let noconstant = !active_names.iter().take(m.k_f).any(|n| n == "_cons");
        let coefs: Vec<f64> = m.b.iter().take(p).copied().collect();
        // Keep unadjusted e(V) in companion regression so postestimation commands
        // without `, small` match Stata's unadjusted e(V).
        let mut vcov = vec![vec![0.0; p]; p];
        for i in 0..p.min(m.vcov.len()) {
            for j in 0..p.min(m.vcov[i].len()) {
                vcov[i][j] = m.vcov[i][j];
            }
        }
        let ses: Vec<f64> = (0..p).map(|i| vcov[i][i].max(0.0).sqrt()).collect();
        let rank = (0..p).filter(|&i| vcov[i][i] > 0.0).count();
        let vce = match m.vce {
            MeVce::Robust => VceMode::Robust,
            MeVce::Cluster => VceMode::Cluster(m.clustvar.clone().unwrap_or_default()),
            MeVce::Oim | MeVce::Opg => VceMode::Oim,
        };
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String(m.cmd.e_cmd().to_string()));
        if let Some(c2) = m.cmd.e_cmd2() {
            extra_e.insert("cmd2".to_string(), Cell::String(c2.to_string()));
        }
        FittedRegression {
            kind: ModelKind::Mixed,
            depvar_col,
            depvar_name,
            term_names: active_names,
            terms: active_terms,
            coefs,
            ses,
            vcov,
            noconstant,
            sample_mask: m.sample_mask.clone(),
            n_obs: m.n_obs,
            df_m: m.df_m.round() as usize,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: m
                .resid
                .as_ref()
                .and_then(|r| r.sigma2.first())
                .map(|v| v.max(0.0).sqrt())
                .unwrap_or(0.0),
            f_stat: m.f_stat,
            ll: Some(m.ll),
            ll_0: m.ll_0,
            chi2: m.chi2,
            r2_p: None,
            rank,
            vce,
            n_clust: m.n_clust,
            offset_col: m.offset_col,
            offset_is_log: m.offset_is_log,
            categories: m.categories.clone(),
            base_outcome: None,
            extra_e,
        }
    }

    pub(super) fn sync_me_eclass(&mut self, model: MeFittedModel) {
        let mut e_results = HashMap::new();
        let mut e_matrices = HashMap::new();
        model.populate_e_results(&mut e_results, &mut e_matrices);

        // Populate `b_coefs` and `se_coefs` using FE (plus full estimation vector names).
        // Use KR covariance only on the FE subblock `0..k_f`; always keep `model.vcov` for `i >= k_f`.
        let mut b_coefs = HashMap::new();
        let mut se_coefs = HashMap::new();
        for (i, nm) in model.b_names.iter().enumerate() {
            let eq = &model.b_eqs[i];
            let full_key = if eq.is_empty() {
                nm.clone()
            } else if eq == "/" {
                format!("/{nm}")
            } else {
                format!("{eq}:{nm}")
            };
            let val = model.b[i];
            let v_src = if i < model.k_f {
                model.v_kr.as_ref().unwrap_or(&model.vcov)
            } else {
                &model.vcov
            };
            let se = v_src
                .get(i)
                .and_then(|r| r.get(i))
                .copied()
                .unwrap_or(0.0)
                .max(0.0)
                .sqrt();
            b_coefs.insert(full_key.clone(), val);
            se_coefs.insert(full_key, se);
            if i < model.k_f {
                b_coefs.entry(nm.clone()).or_insert(val);
                se_coefs.entry(nm.clone()).or_insert(se);
                if !eq.is_empty() {
                    b_coefs.entry(format!("{eq}:{nm}")).or_insert(val);
                    se_coefs.entry(format!("{eq}:{nm}")).or_insert(se);
                }
            }
        }
        // Expose Stata `/var(...)` aliases for `test-013` expressions like `_b[/var(e.lnleft)]`
        // and `_b[/var(_cons[farm])]` / `_b[/var(_cons[farm>cow])]`.
        for blk in &model.re_covs {
            for (i, plbl) in blk.param_labels.iter().enumerate() {
                if let Some(inner) = plbl.strip_prefix("var(").and_then(|s| s.strip_suffix(')')) {
                    let key_body = format!("var({inner}[{}])", blk.label);
                    let est = blk.param_ests[i];
                    let se = blk.param_ses[i];
                    b_coefs.insert(format!("/{key_body}"), est);
                    b_coefs.insert(format!("{key_body}:_cons"), est);
                    b_coefs.insert(key_body.clone(), est);
                    se_coefs.insert(format!("/{key_body}"), se);
                    se_coefs.insert(format!("{key_body}:_cons"), se);
                    se_coefs.insert(key_body, se);
                }
            }
        }
        if let Some(ref res) = model.resid {
            for (i, plbl) in res.param_labels.iter().enumerate() {
                if plbl.starts_with("var(") {
                    let est = res.param_ests[i];
                    let se = res.param_ses[i];
                    b_coefs.insert(format!("/{plbl}"), est);
                    b_coefs.insert(format!("{plbl}:_cons"), est);
                    b_coefs.insert(plbl.clone(), est);
                    se_coefs.insert(format!("/{plbl}"), se);
                    se_coefs.insert(format!("{plbl}:_cons"), se);
                    se_coefs.insert(plbl.clone(), se);
                }
            }
        }

        // Build r(table)
        let rtable = build_me_r_table(&model);

        let companion = self.build_me_companion_regression(&model);
        self.clear_other_estimation_states_for_me();
        self.e_results = e_results;
        self.e_matrices = e_matrices;
        self.e_sample = Some(model.sample_mask.clone());
        self.b_coefs = Some(b_coefs);
        self.se_coefs = Some(se_coefs);
        self.last_regression = Some(companion);
        self.last_me = Some(model);
        self.r_matrices.insert("table".to_string(), rtable);
    }

    fn clear_other_estimation_states_for_me(&mut self) {
        self.last_fmm = None;
        self.last_erm = None;
        self.last_bayes = None;
        self.last_lasso = None;
        self.last_irt = None;
        self.last_choice_model = None;
        self.last_dsge = None;
    }

    pub(super) fn exec_me_command(
        &mut self,
        cmd: MeCommand,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let parsed = parse_me_command(cmd, rest, self.level, split_qualifiers)?;

        if parsed.is_replay {
            let mut disp = self
                .active_me()
                .cloned()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !(disp.cmd == cmd || (cmd == MeCommand::Meglm && disp.cmd.e_cmd() == "meglm")) {
                return Err(rc_err(301, format!("last estimates not from {}", cmd.as_str())));
            }
            if parsed.dftable.is_some() && disp.df_method.is_none() {
                return Err(rc_err(198, "dftable() requires dfmethod()"));
            }
            if parsed.eform_label.as_deref() == Some("Haz. ratio") && disp.surv_aft {
                return Err(rc_err(198, "option hr not allowed with AFT models"));
            }
            if parsed.eform_label.as_deref() == Some("Time ratio")
                && disp.cmd == MeCommand::Mestreg
                && !disp.surv_aft
            {
                return Err(rc_err(198, "option tratio not allowed with PH models"));
            }
            disp.level = parsed.level;
            if let Some(sv) = parsed.show_variance_explicit {
                disp.show_variance = sv;
            }
            if let Some(se) = parsed.show_eform_explicit {
                disp.show_eform = se;
                if se {
                    disp.eform_label = parsed.eform_label.clone();
                }
            }
            if parsed.dftable.is_some() {
                disp.dftable = parsed.dftable.clone();
            }
            disp.nofetable = parsed.nofetable;
            disp.noretable = parsed.noretable;
            disp.coeflegend = parsed.coeflegend;
            disp.estmetric = parsed.estmetric;
            disp.noci = parsed.noci;
            disp.nopvalues = parsed.nopvalues;
            disp.nogroup = parsed.nogroup;
            disp.noheader = parsed.noheader;
            disp.notable = parsed.notable;
            if !quiet {
                print!("{}", format_me_output(&disp, self.dataset.as_ref()));
            }
            self.r_matrices.insert("table".to_string(), build_me_r_table(&disp));
            return Ok(());
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let quals = Qualifiers {
            condition: parsed.fe_if.clone(),
            in_range: parsed.fe_in.clone(),
        };
        let sample_mask = self.selected_mask(dataset, &quals)?;
        let cmdline = format!("{} {}", cmd.as_str(), rest.trim());

        let fe_weights_opt = if let Some((_, ref wexpr)) = parsed.fe_weight {
            let mut ws = Vec::with_capacity(dataset.row_count());
            for r in 0..dataset.row_count() {
                let env = crate::expression::EvalEnv::row(dataset, r, &self.options.username, &self.cwd);
                match crate::expression::evaluate(wexpr, &env) {
                    Ok(Cell::Number(v)) if v.is_finite() => ws.push(Some(v)),
                    Ok(Cell::Missing | Cell::ExtendedMissing(_)) => ws.push(None),
                    Ok(_) => return Err(rc_err(109, format!("type mismatch in weight '{wexpr}'"))),
                    Err(e) => return Err(e),
                }
            }
            Some(ws)
        } else {
            None
        };
        let mut re_weights_by_eq: Vec<Option<Vec<Option<f64>>>> = Vec::with_capacity(parsed.re_levels.len());
        for sp in &parsed.re_levels {
            let re_w_expr = sp.pweight.as_deref().or(sp.fweight.as_deref()).or(sp.iweight.as_deref());
            if let Some(wexpr) = re_w_expr {
                let mut ws = Vec::with_capacity(dataset.row_count());
                for r in 0..dataset.row_count() {
                    let env = crate::expression::EvalEnv::row(dataset, r, &self.options.username, &self.cwd);
                    match crate::expression::evaluate(wexpr, &env) {
                        Ok(Cell::Number(v)) if v.is_finite() => ws.push(Some(v)),
                        Ok(Cell::Missing | Cell::ExtendedMissing(_)) => ws.push(None),
                        Ok(_) => return Err(rc_err(109, format!("type mismatch in weight '{wexpr}'"))),
                        Err(e) => return Err(e),
                    }
                }
                re_weights_by_eq.push(Some(ws));
            } else {
                re_weights_by_eq.push(None);
            }
        }

        let model = match cmd {
            MeCommand::Mixed => fit_mixed_model(
                dataset,
                &parsed,
                &sample_mask,
                &self.matrices,
                &cmdline,
                fe_weights_opt.as_deref(),
                &re_weights_by_eq,
                None,
            )?,
            MeCommand::Meglm
            | MeCommand::Melogit
            | MeCommand::Meprobit
            | MeCommand::Mecloglog
            | MeCommand::Meologit
            | MeCommand::Meoprobit
            | MeCommand::Mepoisson
            | MeCommand::Menbreg
            | MeCommand::Metobit
            | MeCommand::Meintreg
            | MeCommand::Mestreg => fit_glmm_model(
                dataset,
                &parsed,
                &sample_mask,
                &self.matrices,
                &self.constraints,
                &cmdline,
                fe_weights_opt.as_deref(),
                &re_weights_by_eq,
                None,
            )?,
            _ => {
                return Err(rc_err(
                    198,
                    format!("{} is not yet implemented in this build", cmd.as_str()),
                ));
            }
        };

        if !quiet {
            print!("{}", format_me_output(&model, self.dataset.as_ref()));
        }
        self.sync_me_eclass(model);
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn exec_me_svy(
        &mut self,
        cmd: MeCommand,
        rest: &str,
        psu: Option<&str>,
        strata: Option<&str>,
        overall_pw: Option<&str>,
        stages: &[super::SvyStage],
        pweight_is_overall: bool,
        subpop_mask: Option<&[bool]>,
        quiet: bool,
    ) -> Result<(), String> {
        let parsed = parse_me_command(cmd, rest, self.level, split_qualifiers)?;
        if parsed.fe_weight.is_some()
            || parsed
                .re_levels
                .iter()
                .any(|sp| sp.fweight.is_some() || sp.pweight.is_some() || sp.iweight.is_some())
        {
            return Err(rc_err(101, "weights not allowed with svy prefix"));
        }
        if parsed.vce_explicit || parsed.vce != MeVce::Oim {
            return Err(rc_err(198, "vce() option not allowed with svy prefix"));
        }
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let quals = Qualifiers {
            condition: parsed.fe_if.clone(),
            in_range: parsed.fe_in.clone(),
        };
        let sample_mask = self.selected_mask(dataset, &quals)?;
        let eval_w = |wexpr: &str| -> Result<Vec<Option<f64>>, String> {
            let mut ws = Vec::with_capacity(dataset.row_count());
            for r in 0..dataset.row_count() {
                let env = crate::expression::EvalEnv::row(dataset, r, &self.options.username, &self.cwd);
                match crate::expression::evaluate(wexpr, &env) {
                    Ok(Cell::Number(v)) if v.is_finite() => ws.push(Some(v)),
                    Ok(Cell::Missing | Cell::ExtendedMissing(_)) => ws.push(None),
                    Ok(_) => return Err(rc_err(109, format!("type mismatch in weight '{wexpr}'"))),
                    Err(e) => return Err(e),
                }
            }
            Ok(ws)
        };
        let mut fe_w: Option<Vec<Option<f64>>> = None;
        let mut re_weights_by_eq: Vec<Option<Vec<Option<f64>>>> = vec![None; parsed.re_levels.len()];
        if pweight_is_overall {
            if let Some(pw) = overall_pw {
                fe_w = Some(eval_w(pw)?);
            }
        } else if stages.len() >= 2 {
            // Map each stage weight to a matching RE level (or hierarchy position);
            // the final `_n` / unmatched stage weight becomes level-1 `fe_w`.
            for (si, st) in stages.iter().enumerate() {
                let Some(ref sw) = st.weight else {
                    continue;
                };
                let is_last = si + 1 == stages.len();
                let wvec = eval_w(sw)?;
                if st.su == "_n" {
                    fe_w = Some(wvec);
                } else if let Some(eq_idx) = parsed
                    .re_levels
                    .iter()
                    .position(|sp| !sp.is_all && sp.level_var.eq_ignore_ascii_case(&st.su))
                {
                    re_weights_by_eq[eq_idx] = Some(wvec);
                } else if !is_last && si < re_weights_by_eq.len() && re_weights_by_eq[si].is_none() {
                    re_weights_by_eq[si] = Some(wvec);
                } else {
                    fe_w = Some(wvec);
                }
            }
        } else if let Some(sw1) = stages.first().and_then(|s| s.weight.as_deref()).or(overall_pw) {
            let psu_matches_top_re = psu.is_some_and(|p| {
                p != "_n"
                    && parsed
                        .re_levels
                        .first()
                        .is_some_and(|sp| !sp.is_all && sp.level_var.eq_ignore_ascii_case(p))
            });
            if psu_matches_top_re && !re_weights_by_eq.is_empty() {
                re_weights_by_eq[0] = Some(eval_w(sw1)?);
            } else {
                fe_w = Some(eval_w(sw1)?);
            }
        }
        let cell_to_key = |c: &Cell| -> String {
            match c {
                Cell::Number(v) => {
                    if (*v - v.round()).abs() < 1e-12 && v.abs() < 1e15 {
                        format!("{}", v.round() as i64)
                    } else {
                        format!("{v:.12}")
                    }
                }
                Cell::String(s) => s.clone(),
                Cell::Missing => ".".to_string(),
                Cell::ExtendedMissing(ch) => format!(".{ch}"),
            }
        };
        let n_rows = dataset.row_count();
        let psu_col = match psu {
            Some(pv) if pv != "_n" => Some(dataset.column_index(pv)?),
            _ => None,
        };
        let strata_col = match strata {
            Some(sv) => Some(dataset.column_index(sv)?),
            None => None,
        };
        let psu_keys: Vec<String> = if let Some(pc) = psu_col {
            (0..n_rows).map(|r| cell_to_key(&dataset.rows[r][pc])).collect()
        } else {
            (0..n_rows).map(|r| r.to_string()).collect()
        };
        let strata_keys: Vec<String> = if let Some(sc) = strata_col {
            (0..n_rows).map(|r| cell_to_key(&dataset.rows[r][sc])).collect()
        } else {
            vec![String::new(); n_rows]
        };
        let svy_info = crate::me::glmm::SvyGlmmInfo {
            psu_col,
            strata_col,
            psu_keys,
            strata_keys,
            subpop_mask: subpop_mask.map(|s| s.to_vec()),
        };
        let cmdline = format!("svy: {} {}", cmd.as_str(), rest.trim());
        let mut model = if cmd == MeCommand::Mixed {
            fit_mixed_model(
                dataset,
                &parsed,
                &sample_mask,
                &self.matrices,
                &cmdline,
                fe_w.as_deref(),
                &re_weights_by_eq,
                Some(&svy_info),
            )?
        } else {
            fit_glmm_model(
                dataset,
                &parsed,
                &sample_mask,
                &self.matrices,
                &self.constraints,
                &cmdline,
                fe_w.as_deref(),
                &re_weights_by_eq,
                Some(&svy_info),
            )?
        };
        if pweight_is_overall {
            if let Some(pw) = overall_pw {
                model.wtype = Some("pweight".to_string());
                model.wexp = Some(format!("= {pw}"));
            }
        } else {
            let mut hi_w: Vec<(String, String)> = Vec::new();
            let mut obs_w: Option<String> = None;
            if stages.len() >= 2 {
                for (si, st) in stages.iter().enumerate() {
                    if let Some(ref sw) = st.weight {
                        let is_last = si + 1 == stages.len();
                        if st.su == "_n" || is_last {
                            obs_w = Some(sw.clone());
                        } else {
                            hi_w.push(("pweight".to_string(), sw.clone()));
                        }
                    }
                }
            } else if let Some(sw1) = stages.first().and_then(|s| s.weight.as_deref()).or(overall_pw) {
                let psu_matches_top_re = psu.is_some_and(|p| {
                    p != "_n"
                        && parsed
                            .re_levels
                            .first()
                            .is_some_and(|sp| !sp.is_all && sp.level_var.eq_ignore_ascii_case(p))
                });
                if psu_matches_top_re {
                    hi_w.push(("pweight".to_string(), sw1.to_string()));
                } else {
                    obs_w = Some(sw1.to_string());
                }
            }
            if let Some(sw) = obs_w {
                model.wtype = Some("pweight".to_string());
                model.wexp = Some(format!("= {sw}"));
            }
            if !hi_w.is_empty() {
                model.higher_weights = hi_w;
            }
        }
        if !quiet {
            print!("{}", format_me_output(&model, self.dataset.as_ref()));
        }
        self.sync_me_eclass(model);
        Ok(())
    }

    pub(super) fn exec_me_estat(
        &mut self,
        sub: &str,
        full_after: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let low = sub.to_ascii_lowercase();
        let is_me_sub = matches!(
            low.as_str(),
            "df" | "group" | "grou" | "gro" | "gr" | "icc" | "recovariance" | "recov" | "reco"
                | "sd" | "wcorrelation" | "wcorr" | "wcor" | "wco"
        );
        if !is_me_sub {
            return Ok(false);
        }
        let mut model = match self.active_me().cloned() {
            Some(m) => m,
            None => return Ok(false),
        };
        let opts = full_after.trim().trim_start_matches(',').trim();

        match low.as_str() {
            "df" => {
                let (out, r_s, r_m, did_post) = exec_estat_df(&mut model, opts)?;
                if !quiet {
                    print!("{out}");
                }
                self.r_results = r_s;
                self.r_matrices = r_m;
                if did_post {
                    self.sync_me_eclass(model);
                }
                Ok(true)
            }
            "group" | "grou" | "gro" | "gr" => {
                let (out, r_s, r_m) = exec_estat_group(&model, opts, quiet)?;
                if !quiet {
                    print!("{out}");
                }
                self.r_results = r_s;
                self.r_matrices = r_m;
                Ok(true)
            }
            "icc" => {
                let (out, r_s, r_m) = exec_estat_icc(&model, opts)?;
                if !quiet {
                    print!("{out}");
                }
                self.r_results = r_s;
                self.r_matrices = r_m;
                Ok(true)
            }
            "recovariance" | "recov" | "reco" => {
                let (out, r_s, r_m) = exec_estat_recovariance(&model, opts)?;
                if !quiet {
                    print!("{out}");
                }
                self.r_results = r_s;
                self.r_matrices = r_m;
                Ok(true)
            }
            "sd" => {
                let (out, r_s, r_m, post_opt) = exec_estat_sd(&model, opts)?;
                if !quiet {
                    print!("{out}");
                }
                self.r_results = r_s;
                self.r_matrices = r_m;
                if let Some((b_mat, v_mat)) = post_opt {
                    let mut b_coefs = HashMap::new();
                    let mut se_coefs = HashMap::new();
                    let mut pnames = Vec::with_capacity(b_mat.cols);
                    let mut coefs = Vec::with_capacity(b_mat.cols);
                    let mut ses = Vec::with_capacity(b_mat.cols);
                    let mut vcov = vec![vec![0.0; b_mat.cols]; b_mat.cols];
                    for i in 0..b_mat.cols {
                        let eq = b_mat.col_eqs.get(i).map(|s| s.as_str()).unwrap_or("");
                        let nm = b_mat.col_names.get(i).map(|s| s.as_str()).unwrap_or("");
                        let full_key = if eq.is_empty() {
                            nm.to_string()
                        } else if eq == "/" {
                            format!("/{nm}")
                        } else {
                            format!("{eq}:{nm}")
                        };
                        let bv = b_mat.get(0, i);
                        let sv = v_mat.get(i, i).max(0.0).sqrt();
                        b_coefs.insert(full_key.clone(), bv);
                        se_coefs.insert(full_key.clone(), sv);
                        if !b_coefs.contains_key(nm) {
                            b_coefs.insert(nm.to_string(), bv);
                            se_coefs.insert(nm.to_string(), sv);
                        }
                        pnames.push(full_key);
                        coefs.push(bv);
                        ses.push(sv);
                        for j in 0..b_mat.cols {
                            vcov[i][j] = v_mat.get(i, j);
                        }
                    }
                    let mut posted = self.build_me_companion_regression(&model);
                    posted.term_names = pnames;
                    posted.terms.clear();
                    posted.coefs = coefs;
                    posted.ses = ses;
                    posted.vcov = vcov;
                    posted.noconstant = true;
                    posted.rank = b_mat.cols;
                    posted.extra_e.insert("cmd".to_string(), Cell::String("estat sd".to_string()));
                    self.e_results
                        .insert("cmd".to_string(), Cell::String("estat sd".to_string()));
                    self.e_matrices.insert("b".to_string(), b_mat);
                    self.e_matrices.insert("V".to_string(), v_mat);
                    self.b_coefs = Some(b_coefs);
                    self.se_coefs = Some(se_coefs);
                    self.last_regression = Some(posted);
                }
                Ok(true)
            }
            "wcorrelation" | "wcorr" | "wcor" | "wco" => {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let (out, r_s, r_m) = exec_estat_wcorrelation(&model, ds, opts)?;
                if !quiet {
                    print!("{out}");
                }
                self.r_results = r_s;
                self.r_matrices = r_m;
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    pub(super) fn exec_menl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let parsed = crate::me::menl::parse_menl_command(rest, self.level)?;
        if parsed.is_replay {
            let mut m = self
                .active_me()
                .cloned()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if m.cmd != MeCommand::Menl {
                return Err(rc_err(301, "last estimates not from menl"));
            }
            m.level = parsed.level;
            if let Some(sv) = parsed.show_variance_explicit {
                m.show_variance = sv;
            }
            m.nofetable = parsed.nofetable;
            m.noretable = parsed.noretable;
            m.coeflegend = parsed.coeflegend;
            m.estmetric = parsed.estmetric;
            m.noci = parsed.noci;
            m.nopvalues = parsed.nopvalues;
            m.notable = parsed.notable;
            m.noheader = parsed.noheader;
            m.nogroup = parsed.nogroup;
            if !quiet {
                print!("{}", format_me_output(&m, self.dataset.as_ref()));
            }
            self.r_matrices.insert("table".to_string(), build_me_r_table(&m));
            return Ok(());
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let quals = Qualifiers {
            condition: parsed.if_cond.clone(),
            in_range: parsed.in_range.clone(),
        };
        let sample_mask = self.selected_mask(ds, &quals)?;
        let cmdline = format!("menl {}", rest.trim());
        let model = crate::me::menl::fit_menl_model(
            ds,
            &parsed,
            &sample_mask,
            &cmdline,
            self.time_var.as_deref(),
        )?;
        if !quiet {
            print!("{}", format_me_output(&model, self.dataset.as_ref()));
        }
        self.sync_me_eclass(model);
        Ok(())
    }

    pub(super) fn exec_predict_me(&mut self, rest: &str) -> Result<(), String> {
        let model = self
            .active_me()
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, options) = split_comma(rest);
        let (var_part, quals) = split_qualifiers(main)?;
        let vp_trim = var_part.trim();

        // Special `menl` named expression syntax: `predict [type] (p1 = {phi1:}) [(p2 = {phi2:}) ...] [, options]`
        let menl_expr_tail: Option<(VariableType, &str)> = if model.cmd == MeCommand::Menl {
            if vp_trim.starts_with('(') {
                Some((VariableType::Float, vp_trim))
            } else {
                let mut ws = vp_trim.splitn(2, char::is_whitespace);
                let first_w = ws.next().unwrap_or("");
                let rest_w = ws.next().unwrap_or("").trim_start();
                if rest_w.starts_with('(') {
                    let vt = match first_w.to_ascii_lowercase().as_str() {
                        "byte" => Some(VariableType::Byte),
                        "int" => Some(VariableType::Int),
                        "long" => Some(VariableType::Long),
                        "double" => Some(VariableType::Double),
                        "float" => Some(VariableType::Float),
                        _ => None,
                    };
                    vt.map(|t| (t, rest_w))
                } else {
                    None
                }
            }
        } else {
            None
        };
        if let Some((var_type, expr_tail)) = menl_expr_tail {
            let mut specs: Vec<(String, String)> = Vec::new();
            let bytes = expr_tail.as_bytes();
            let mut idx = 0usize;
            while idx < bytes.len() {
                while idx < bytes.len() && bytes[idx].is_ascii_whitespace() {
                    idx += 1;
                }
                if idx >= bytes.len() {
                    break;
                }
                if bytes[idx] != b'(' {
                    return Err(rc_err(198, format!("invalid menl predict specification '{vp_trim}'")));
                }
                idx += 1;
                let start = idx;
                let mut depth = 1i32;
                while idx < bytes.len() && depth > 0 {
                    if bytes[idx] == b'(' {
                        depth += 1;
                    } else if bytes[idx] == b')' {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    idx += 1;
                }
                if depth != 0 {
                    return Err(rc_err(198, format!("unbalanced parentheses in '{vp_trim}'")));
                }
                let inner = &expr_tail[start..idx];
                idx += 1;
                let (new_nm_raw, expr_rhs) = inner
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, format!("expected (newvar = {{name:}}), got ({inner})")))?;
                let new_nm = new_nm_raw.trim().to_string();
                if new_nm.is_empty() || new_nm.split_whitespace().count() != 1 {
                    return Err(rc_err(198, format!("invalid variable name '{new_nm}'")));
                }
                let rhs_t = expr_rhs.trim();
                let ref_nm = rhs_t
                    .strip_prefix('{')
                    .and_then(|s| s.strip_suffix('}'))
                    .map(|s| s.trim().trim_end_matches(':').trim())
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| rc_err(198, format!("expected named expression {{name:}}, got '{rhs_t}'")))?
                    .to_string();
                specs.push((new_nm, ref_nm));
            }
            if specs.is_empty() {
                return Err(rc_err(100, "newvar required"));
            }
            let mut expr_relevel: Option<String> = None;
            let mut expr_fixedonly = false;
            for opt in split_option_tokens(options) {
                let low = opt.trim().to_ascii_lowercase();
                if "fixedonly".starts_with(&low) && low.len() >= 5 {
                    expr_fixedonly = true;
                } else if "ebmeans".starts_with(&low) && low.len() >= 4
                    || "ebmodes".starts_with(&low) && low.len() >= 4
                    || low == "conditional"
                    || low == "cond"
                {
                    expr_fixedonly = false;
                } else if let Some(inner) = parse_paren_option(&opt, &["conditional", "cond"]) {
                    let il = inner.trim().to_ascii_lowercase();
                    if il.starts_with("fix") {
                        expr_fixedonly = true;
                    } else if il.starts_with("ebmod") || il.starts_with("ebmean") {
                        expr_fixedonly = false;
                    } else {
                        return Err(rc_err(198, format!("invalid conditional({inner})")));
                    }
                } else if let Some(rl) = parse_paren_option(&opt, &["relevel", "rel"]) {
                    expr_relevel = Some(rl.trim().to_string());
                } else {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }
            let st = model
                .menl_state
                .as_ref()
                .ok_or_else(|| rc_err(301, "missing menl state"))?;
            for (_, ref_nm) in &specs {
                if !st.define_map.contains_key(ref_nm) && ref_nm != &st.depvar_name {
                    return Err(rc_err(111, format!("named expression {{{ref_nm}:}} not found")));
                }
            }
            let ds_ref = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds_ref, &quals)?;
            let mut computed: Vec<(String, String, Vec<Option<f64>>)> = Vec::with_capacity(specs.len());
            for (new_nm, ref_nm) in specs {
                let vals = crate::me::menl::predict_menl_vec(
                    st,
                    ds_ref,
                    crate::me::menl::MenlPredictMode::NamedExpr(ref_nm.clone()),
                    expr_relevel.as_deref(),
                    expr_fixedonly,
                )?;
                computed.push((new_nm, ref_nm, vals));
            }
            let ds = self.dataset.as_mut().unwrap();
            for (new_nm, ref_nm, vals) in computed {
                let cells: Vec<Cell> = vals
                    .into_iter()
                    .enumerate()
                    .map(|(r, opt_v)| {
                        if mask[r] {
                            opt_v.map(Cell::Number).unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                ds.add_variable(new_nm, var_type, cells)?;
                if let Some(v) = ds.variables.last_mut() {
                    v.label = format!("Predicted value of {{{ref_nm}:}}");
                }
            }
            return Ok(());
        }

        let raw_tokens: Vec<String> = var_part
            .split_whitespace()
            .map(|s| s.to_string())
            .collect();
        if raw_tokens.is_empty() {
            return Err(rc_err(100, "newvar required"));
        }
        // Optional leading storage type
        let first_low = raw_tokens[0].to_ascii_lowercase();
        let (var_type, var_names) = if matches!(
            first_low.as_str(),
            "byte" | "int" | "long" | "float" | "double"
        ) {
            let vt = match first_low.as_str() {
                "byte" => VariableType::Byte,
                "int" => VariableType::Int,
                "long" => VariableType::Long,
                "double" => VariableType::Double,
                _ => VariableType::Float,
            };
            (vt, raw_tokens[1..].to_vec())
        } else {
            (VariableType::Float, raw_tokens)
        };
        if var_names.is_empty() {
            return Err(rc_err(100, "newvar required"));
        }

        let mut relevel: Option<String> = None;
        let mut is_reffects = false;
        let mut is_reses = false;
        let mut is_fitted = false;
        let mut is_resid = false;
        let mut is_rstd = false;
        let mut is_stdp = false;
        let mut is_xb = false;
        let mut is_eta = false;
        let mut is_mu = false;
        let mut is_pr = false;
        let mut is_yhat = false;
        let mut is_anscombe = false;
        let mut is_pearson = false;
        let mut is_deviance = false;
        let mut is_mean = false;
        let mut is_median = false;
        let mut is_surv = false;
        let mut is_hazard = false;
        let mut pr_bounds: Option<(Option<f64>, Option<f64>)> = None;
        let mut e_bounds: Option<(Option<f64>, Option<f64>)> = None;
        let mut ystar_bounds: Option<(Option<f64>, Option<f64>)> = None;
        let mut explicit_cond = false;
        let mut explicit_ebmeans = false;
        let mut use_modes = false;
        let mut nooffset = false;
        let mut cond_mode = GlmmCondMode::EbMeans;
        let mut outcome_idx: Option<usize> = None;
        let mut reses_names: Option<Vec<String>> = None;
        let parse_bounds = |s: &str| -> Result<(Option<f64>, Option<f64>), String> {
            let (a_s, b_s) = s
                .split_once(',')
                .ok_or_else(|| rc_err(198, format!("expected (a,b), got ({s})")))?;
            let eval_bound = |tok: &str| -> Result<Option<f64>, String> {
                let t = tok.trim();
                if t.is_empty() || t == "." {
                    return Ok(None);
                }
                if let Ok(v) = t.parse::<f64>() {
                    return Ok(Some(v));
                }
                let env = crate::expression::EvalEnv::scalar(&self.options.username, &self.cwd);
                match crate::expression::evaluate(t, &env)? {
                    Cell::Number(v) if v.is_finite() => Ok(Some(v)),
                    Cell::Missing | Cell::ExtendedMissing(_) => Ok(None),
                    _ => Err(rc_err(198, format!("invalid bound expression '{t}'"))),
                }
            };
            Ok((eval_bound(a_s)?, eval_bound(b_s)?))
        };
        for opt in split_option_tokens(options) {
            let low = opt.trim().to_ascii_lowercase();
            if low == "xb" {
                is_xb = true;
            } else if low == "eta" {
                is_eta = true;
            } else if low == "mu" {
                is_mu = true;
            } else if low == "pr" || low == "p" {
                is_pr = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["pr"]) {
                pr_bounds = Some(parse_bounds(&inner)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["e"]) {
                e_bounds = Some(parse_bounds(&inner)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["ystar"]) {
                ystar_bounds = Some(parse_bounds(&inner)?);
            } else if low == "mean" {
                is_mean = true;
            } else if "median".starts_with(&low) && low.len() >= 3 {
                is_median = true;
            } else if "survival".starts_with(&low) && low.len() >= 4 {
                is_surv = true;
            } else if "hazard".starts_with(&low) && low.len() >= 3 {
                is_hazard = true;
            } else if low == "stdp" {
                is_stdp = true;
            } else if "fitted".starts_with(&low) && low.len() >= 3 {
                is_fitted = true;
            } else if "rstandard".starts_with(&low) && low.len() >= 4 {
                is_rstd = true;
            } else if "anscombe".starts_with(&low) && low.len() >= 3 {
                is_anscombe = true;
            } else if "pearson".starts_with(&low) && low.len() >= 3 {
                is_pearson = true;
            } else if "deviance".starts_with(&low) && low.len() >= 3 {
                is_deviance = true;
            } else if "residuals".starts_with(&low) && low.len() >= 3 {
                is_resid = true;
            } else if "reffects".starts_with(&low) && low.len() >= 3 {
                is_reffects = true;
            } else if low == "reses" {
                is_reses = true;
            } else if low == "nooffset" {
                nooffset = true;
            } else if low == "yhat" {
                is_yhat = true;
            } else if "ebmodes".starts_with(&low) && low.len() >= 4 {
                explicit_cond = true;
                use_modes = true;
                cond_mode = GlmmCondMode::EbModes;
            } else if "ebmeans".starts_with(&low) && low.len() >= 4 {
                explicit_cond = true;
                explicit_ebmeans = true;
                use_modes = false;
                cond_mode = GlmmCondMode::EbMeans;
            } else if "marginal".starts_with(&low) && low.len() >= 4 {
                explicit_cond = true;
                cond_mode = GlmmCondMode::Marginal;
            } else if "fixedonly".starts_with(&low) && low.len() >= 5 {
                explicit_cond = true;
                cond_mode = GlmmCondMode::FixedOnly;
            } else if low == "conditional" || low == "cond" {
                explicit_cond = true;
                cond_mode = GlmmCondMode::EbMeans;
            } else if let Some(inner) = parse_paren_option(&opt, &["conditional", "cond"]) {
                explicit_cond = true;
                let il = inner.trim().to_ascii_lowercase();
                if il.starts_with("fix") {
                    cond_mode = GlmmCondMode::FixedOnly;
                } else if il.starts_with("ebmod") {
                    cond_mode = GlmmCondMode::EbModes;
                    use_modes = true;
                } else if il.starts_with("ebmean") {
                    explicit_ebmeans = true;
                    cond_mode = GlmmCondMode::EbMeans;
                    use_modes = false;
                } else {
                    return Err(rc_err(198, format!("option conditional({inner}) not allowed")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["outcome", "out"]) {
                let t = inner.trim();
                if let Some(rest_num) = t.strip_prefix('#') {
                    let idx = rest_num
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid outcome({t})")))?;
                    if idx == 0 || (!model.categories.is_empty() && idx > model.categories.len()) {
                        return Err(rc_err(303, format!("outcome({t}) not found")));
                    }
                    outcome_idx = Some(idx - 1);
                } else if let Ok(ov) = t.parse::<f64>() {
                    let pos = model
                        .categories
                        .iter()
                        .position(|&c| (c - ov).abs() < 1e-12)
                        .ok_or_else(|| rc_err(303, format!("outcome({t}) not found")))?;
                    outcome_idx = Some(pos);
                } else {
                    return Err(rc_err(198, format!("invalid outcome({t})")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["reses"]) {
                is_reses = true;
                reses_names = Some(inner.split_whitespace().map(|s| s.to_string()).collect());
            } else if let Some(rl) = parse_paren_option(&opt, &["relevel", "rel"]) {
                relevel = Some(rl.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if model.glmm_cache.is_some() && model.int_method.is_laplace() {
            if explicit_ebmeans {
                return Err(rc_err(198, "option ebmeans not allowed with intmethod(laplace)"));
            }
            if !explicit_cond || cond_mode == GlmmCondMode::EbMeans {
                use_modes = true;
                cond_mode = GlmmCondMode::EbModes;
            }
        }

        let is_re_stat = is_reffects || is_reses;
        let stat_count = [
            is_xb,
            is_eta,
            is_mu,
            is_pr,
            is_yhat,
            is_stdp,
            is_anscombe,
            is_pearson,
            is_deviance,
            is_fitted,
            is_resid,
            is_rstd,
            is_mean,
            is_median,
            is_surv,
            is_hazard,
            pr_bounds.is_some(),
            e_bounds.is_some(),
            ystar_bounds.is_some(),
            is_re_stat,
        ]
        .iter()
        .filter(|&&b| b)
        .count();
        if stat_count > 1 {
            return Err(rc_err(198, "only one prediction statistic may be specified"));
        }
        if is_reffects && is_reses && reses_names.is_none() {
            return Err(rc_err(198, "cannot specify both reffects and reses without varlist"));
        }

        let ds_ref = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mask = self.selected_mask(ds_ref, &quals)?;

        // Handle `menl` nonlinear predictions
        if model.cmd == MeCommand::Menl {
            if is_stdp
                || is_xb
                || is_eta
                || is_mu
                || is_pr
                || is_anscombe
                || is_pearson
                || is_deviance
                || is_mean
                || is_median
                || is_surv
                || is_hazard
                || pr_bounds.is_some()
                || e_bounds.is_some()
                || ystar_bounds.is_some()
                || is_reses
                || outcome_idx.is_some()
            {
                return Err(rc_err(198, "predict option not allowed after menl"));
            }
            let st = model
                .menl_state
                .as_ref()
                .ok_or_else(|| rc_err(301, "missing menl state"))?;
            if is_reffects {
                let preds = crate::me::menl::predict_menl_reffects(st, ds_ref, relevel.as_deref())?;
                let target_names: Vec<String> = if var_names.len() == 1 && var_names[0].ends_with('*') {
                    let prefix = var_names[0].trim_end_matches('*');
                    (1..=preds.len()).map(|i| format!("{prefix}{i}")).collect()
                } else if var_names.len() != preds.len() {
                    return Err(rc_err(
                        102,
                        format!(
                            "too {} variables specified: expected {} for reffects, got {}",
                            if var_names.len() < preds.len() { "few" } else { "many" },
                            preds.len(),
                            var_names.len()
                        ),
                    ));
                } else {
                    var_names
                };
                let ds = self.dataset.as_mut().unwrap();
                for (nm, (lbl, vals)) in target_names.iter().zip(preds) {
                    let cells: Vec<Cell> = vals
                        .into_iter()
                        .enumerate()
                        .map(|(r, opt_v)| {
                            if mask[r] {
                                opt_v.map(Cell::Number).unwrap_or(Cell::Missing)
                            } else {
                                Cell::Missing
                            }
                        })
                        .collect();
                    ds.add_variable(nm.clone(), var_type, cells)?;
                    if let Some(v) = ds.variables.last_mut() {
                        v.label = lbl;
                    }
                }
                return Ok(());
            }
            if var_names.len() != 1 {
                return Err(rc_err(
                    103,
                    format!("too many variables specified: expected 1, got {}", var_names.len()),
                ));
            }
            let mode = if is_resid {
                crate::me::menl::MenlPredictMode::Residuals
            } else if is_rstd {
                crate::me::menl::MenlPredictMode::Rstandard
            } else {
                crate::me::menl::MenlPredictMode::Yhat
            };
            let vals = crate::me::menl::predict_menl_vec(
                st,
                ds_ref,
                mode,
                relevel.as_deref(),
                cond_mode == GlmmCondMode::FixedOnly,
            )?;
            let cells: Vec<Cell> = vals
                .into_iter()
                .enumerate()
                .map(|(r, opt_v)| {
                    if mask[r] {
                        opt_v.map(Cell::Number).unwrap_or(Cell::Missing)
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            let ds = self.dataset.as_mut().unwrap();
            ds.add_variable(var_names[0].clone(), var_type, cells)?;
            if let Some(v) = ds.variables.last_mut() {
                v.label = if is_resid {
                    "Residuals".to_string()
                } else if is_rstd {
                    "Standardized residuals".to_string()
                } else {
                    "Fitted values".to_string()
                };
            }
            return Ok(());
        }

        // Handle GLMM / Censored / Survival predictions cleanly
        if model.glmm_cache.is_some() {
            if is_fitted || is_rstd || is_yhat {
                return Err(rc_err(198, "predict option not allowed after this command"));
            }
            if is_resid && model.family != crate::me::MeFamily::Gaussian {
                return Err(rc_err(198, "predict residuals not allowed after this command"));
            }
            if (is_mean || is_median || is_surv || is_hazard) && model.cmd != MeCommand::Mestreg {
                return Err(rc_err(198, "survival predict option requires mestreg"));
            }
            if (pr_bounds.is_some() || e_bounds.is_some() || ystar_bounds.is_some())
                && !matches!(model.cmd, MeCommand::Metobit | MeCommand::Meintreg)
            {
                return Err(rc_err(
                    198,
                    "censored interval predict option requires metobit or meintreg",
                ));
            }
            if (is_anscombe || is_pearson || is_deviance)
                && (matches!(
                    model.cmd,
                    MeCommand::Mestreg | MeCommand::Metobit | MeCommand::Meintreg
                ) || model.family == crate::me::MeFamily::Ordinal)
            {
                return Err(rc_err(198, "residual statistic not allowed after this command"));
            }
            if is_mu
                && (matches!(
                    model.cmd,
                    MeCommand::Mestreg | MeCommand::Metobit | MeCommand::Meintreg
                ) || model.family == crate::me::MeFamily::Ordinal)
            {
                return Err(rc_err(198, "option mu not allowed after this command"));
            }
            if is_pr
                && !matches!(
                    model.family,
                    crate::me::MeFamily::Bernoulli
                        | crate::me::MeFamily::Binomial
                        | crate::me::MeFamily::Ordinal
                )
            {
                return Err(rc_err(198, "option pr not allowed with this family"));
            }
            if outcome_idx.is_some() && model.family != crate::me::MeFamily::Ordinal {
                return Err(rc_err(198, "option outcome() only allowed with ordinal models"));
            }
            if relevel.is_some() && !is_reffects && !is_reses {
                return Err(rc_err(
                    198,
                    "option relevel() only allowed with reffects or reses",
                ));
            }
            if cond_mode == GlmmCondMode::Marginal && (is_xb || is_stdp || is_reffects || is_reses || is_resid) {
                return Err(rc_err(198, "marginal not allowed with this predict statistic"));
            }
            let eff_outcome_idx = if model.family == crate::me::MeFamily::Ordinal
                && outcome_idx.is_none()
                && var_names.len() == 1
                && !var_names[0].ends_with('*')
            {
                Some(0)
            } else {
                outcome_idx
            };
            let glmm_mode = if is_reffects {
                GlmmPredictMode::Reffects { use_modes, relevel: relevel.clone() }
            } else if let Some((lo, hi)) = pr_bounds {
                GlmmPredictMode::Pr { cond: cond_mode, lo, hi }
            } else if let Some((lo, hi)) = e_bounds {
                GlmmPredictMode::Expected { cond: cond_mode, lo, hi }
            } else if let Some((lo, hi)) = ystar_bounds {
                GlmmPredictMode::Ystar { cond: cond_mode, lo, hi }
            } else if is_mean {
                GlmmPredictMode::Mean { cond: cond_mode }
            } else if is_median {
                GlmmPredictMode::Median { cond: cond_mode }
            } else if is_surv {
                GlmmPredictMode::Surv { cond: cond_mode }
            } else if is_hazard {
                GlmmPredictMode::Hazard { cond: cond_mode }
            } else if is_eta {
                GlmmPredictMode::Eta { cond: cond_mode }
            } else if is_xb {
                GlmmPredictMode::Xb
            } else if is_stdp {
                GlmmPredictMode::Stdp
            } else if is_resid {
                GlmmPredictMode::Residuals { cond: cond_mode }
            } else if is_anscombe {
                GlmmPredictMode::Anscombe { cond: cond_mode }
            } else if is_pearson {
                GlmmPredictMode::Pearson { cond: cond_mode }
            } else if is_deviance {
                GlmmPredictMode::Deviance { cond: cond_mode }
            } else if is_mu || is_pr {
                GlmmPredictMode::Mu { cond: cond_mode, outcome_idx: eff_outcome_idx }
            } else if is_reses {
                GlmmPredictMode::Reses { use_modes, relevel: relevel.clone() }
            } else if matches!(model.cmd, MeCommand::Metobit | MeCommand::Meintreg) {
                GlmmPredictMode::Eta { cond: cond_mode }
            } else if model.cmd == MeCommand::Mestreg {
                GlmmPredictMode::Mean { cond: cond_mode }
            } else {
                GlmmPredictMode::Mu { cond: cond_mode, outcome_idx: eff_outcome_idx }
            };
            let preds = predict_glmm(&model, ds_ref, &glmm_mode, nooffset)?;
            let se_preds = if is_reffects && is_reses {
                Some(predict_glmm(
                    &model,
                    ds_ref,
                    &GlmmPredictMode::Reses { use_modes, relevel },
                    false,
                )?)
            } else {
                None
            };
            let target_names: Vec<String> = if var_names.len() == 1 && var_names[0].ends_with('*') {
                let prefix = var_names[0].trim_end_matches('*');
                (1..=preds.len()).map(|i| format!("{prefix}{i}")).collect()
            } else {
                var_names
            };
            if target_names.len() != preds.len() {
                return Err(rc_err(
                    102,
                    format!("expected {} new variable(s), got {}", preds.len(), target_names.len()),
                ));
            }
            let ds = self.dataset.as_mut().unwrap();
            for (nm, (lbl, vals)) in target_names.iter().zip(preds) {
                let cells: Vec<Cell> = vals
                    .into_iter()
                    .enumerate()
                    .map(|(r, opt_v)| {
                        if !mask.get(r).copied().unwrap_or(false) {
                            Cell::Missing
                        } else if let Some(v) = opt_v.filter(|v| v.is_finite()) {
                            Cell::Number(v)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                ds.add_variable(nm.clone(), var_type, cells)?;
                if let Some(ci) = ds.variable_index(nm) {
                    ds.variables[ci].label = lbl;
                }
            }
            if let (Some(se_list), Some(se_raw)) = (se_preds, reses_names) {
                let se_targets: Vec<String> = if se_raw.len() == 1 && se_raw[0].ends_with('*') {
                    let prefix = se_raw[0].trim_end_matches('*');
                    (1..=se_list.len()).map(|i| format!("{prefix}{i}")).collect()
                } else {
                    se_raw
                };
                if se_targets.len() != se_list.len() {
                    return Err(rc_err(
                        102,
                        format!(
                            "expected {} new variable(s) in reses(), got {}",
                            se_list.len(),
                            se_targets.len()
                        ),
                    ));
                }
                for (nm, (lbl, vals)) in se_targets.iter().zip(se_list) {
                    let cells: Vec<Cell> = vals
                        .into_iter()
                        .enumerate()
                        .map(|(r, opt_v)| {
                            if !mask.get(r).copied().unwrap_or(false) {
                                Cell::Missing
                            } else if let Some(v) = opt_v.filter(|v| v.is_finite()) {
                                Cell::Number(v)
                            } else {
                                Cell::Missing
                            }
                        })
                        .collect();
                    ds.add_variable(nm.clone(), var_type, cells)?;
                    if let Some(ci) = ds.variable_index(nm) {
                        ds.variables[ci].label = lbl;
                    }
                }
            }
            return Ok(());
        }

        if is_eta
            || is_mu
            || is_pr
            || is_yhat
            || is_anscombe
            || is_pearson
            || is_deviance
            || is_mean
            || is_median
            || is_surv
            || is_hazard
            || pr_bounds.is_some()
            || e_bounds.is_some()
            || ystar_bounds.is_some()
            || outcome_idx.is_some()
        {
            return Err(rc_err(198, "predict option not allowed after mixed"));
        }
        if relevel.is_some() && !is_reffects && !is_reses && !is_fitted && !is_resid && !is_rstd {
            return Err(rc_err(198, "option relevel() not allowed with this statistic"));
        }
        let relevel_for_se = relevel.clone();
        let mode = if is_reffects {
            MixedPredictMode::Reffects { relevel }
        } else if is_reses {
            MixedPredictMode::Reses { relevel }
        } else if is_fitted {
            MixedPredictMode::Fitted { relevel }
        } else if is_rstd {
            MixedPredictMode::Rstandard { relevel }
        } else if is_resid {
            MixedPredictMode::Residuals { relevel }
        } else if is_stdp {
            MixedPredictMode::Stdp
        } else {
            MixedPredictMode::Xb
        };

        let preds = predict_mixed(&model, ds_ref, &mode)?;
        let se_preds = if is_reffects && is_reses {
            Some(predict_mixed(
                &model,
                ds_ref,
                &MixedPredictMode::Reses { relevel: relevel_for_se },
            )?)
        } else {
            None
        };

        // Resolve stub* expansion if single token ends with '*'
        let target_names: Vec<String> = if var_names.len() == 1 && var_names[0].ends_with('*') {
            let prefix = var_names[0].trim_end_matches('*');
            (1..=preds.len()).map(|i| format!("{prefix}{i}")).collect()
        } else {
            var_names
        };
        if target_names.len() != preds.len() {
            return Err(rc_err(
                102,
                format!("expected {} new variable(s), got {}", preds.len(), target_names.len()),
            ));
        }

        let ds = self.dataset.as_mut().unwrap();
        for (nm, (lbl, vals)) in target_names.iter().zip(preds) {
            let cells: Vec<Cell> = vals
                .into_iter()
                .enumerate()
                .map(|(r, opt_v)| {
                    if !mask.get(r).copied().unwrap_or(false) {
                        Cell::Missing
                    } else if let Some(v) = opt_v {
                        if v.is_finite() {
                            Cell::Number(v)
                        } else {
                            Cell::Missing
                        }
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            ds.add_variable(nm.clone(), var_type, cells)?;
            if let Some(col_idx) = ds.variable_index(nm) {
                ds.variables[col_idx].label = lbl;
            }
        }
        if let (Some(se_list), Some(se_raw)) = (se_preds, reses_names) {
            let se_targets: Vec<String> = if se_raw.len() == 1 && se_raw[0].ends_with('*') {
                let prefix = se_raw[0].trim_end_matches('*');
                (1..=se_list.len()).map(|i| format!("{prefix}{i}")).collect()
            } else {
                se_raw
            };
            if se_targets.len() != se_list.len() {
                return Err(rc_err(
                    102,
                    format!(
                        "expected {} new variable(s) in reses(), got {}",
                        se_list.len(),
                        se_targets.len()
                    ),
                ));
            }
            for (nm, (lbl, vals)) in se_targets.iter().zip(se_list) {
                let cells: Vec<Cell> = vals
                    .into_iter()
                    .enumerate()
                    .map(|(r, opt_v)| {
                        if !mask.get(r).copied().unwrap_or(false) {
                            Cell::Missing
                        } else if let Some(v) = opt_v.filter(|v| v.is_finite()) {
                            Cell::Number(v)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                ds.add_variable(nm.clone(), var_type, cells)?;
                if let Some(col_idx) = ds.variable_index(nm) {
                    ds.variables[col_idx].label = lbl;
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_me_small_wald(
        &mut self,
        l_mat: &[Vec<f64>],
        q_vec: &[f64],
        quiet: bool,
    ) -> Result<Option<(f64, f64, f64, f64)>, String> {
        let model = match self.active_me() {
            Some(m) if m.df_method.is_some() => m.clone(),
            _ => return Ok(None),
        };
        let p = model.k_f;
        let q = l_mat.len();
        if q == 0 || l_mat[0].len() < p {
            return Ok(None);
        }
        if l_mat.iter().any(|r| r.len() > p && r[p..].iter().any(|&v| v != 0.0)) {
            return Ok(None);
        }
        let l_fe: Vec<Vec<f64>> = l_mat.iter().map(|r| r[..p].to_vec()).collect();
        let l_mat = l_fe.as_slice();
        let v_use = model.v_kr.as_ref().unwrap_or(&model.vcov);
        let mut lb = vec![0.0; q];
        for i in 0..q {
            for j in 0..p {
                lb[i] += l_mat[i][j] * model.b[j];
            }
            if let Some(&qi) = q_vec.get(i) {
                lb[i] -= qi;
            }
        }
        let mut l_v_lt = vec![vec![0.0; q]; q];
        for i in 0..q {
            for j in 0..q {
                let mut s = 0.0;
                for a in 0..p {
                    for b in 0..p {
                        s += l_mat[i][a] * v_use[a][b] * l_mat[j][b];
                    }
                }
                l_v_lt[i][j] = s;
            }
        }
        let l_v_inv = crate::regression::invert_matrix(&l_v_lt)
            .map_err(|e| rc_err(498, e))?;
        let mut quad = 0.0;
        for i in 0..q {
            for j in 0..q {
                quad += lb[i] * l_v_inv[i][j] * lb[j];
            }
        }
        let raw_f = (quad / q as f64).max(0.0);
        let (ddf, scale) = compute_linear_contrast_df(&model, l_mat, None).unwrap_or((100.0, 1.0));
        let f_val = raw_f * scale;
        let p_val = f_sf(f_val, q as f64, ddf);
        let _ = quiet;
        Ok(Some((f_val, q as f64, ddf, p_val)))
    }

    /// `margins` hook for `[ME]` models (`mixed`, `meglm`/GLMMs, `meintreg`, `metobit`, `mestreg`, `menl`).
    pub(super) fn exec_margins_me(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let m = self
            .active_me()
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let (main_with_qual, options) = split_comma(rest);
        let (main_owned, quals) = split_qualifiers(main_with_qual)?;
        let margin_var = main_owned.trim();

        let mut dydx_raw: Option<String> = None;
        let mut pred_raw = String::new();
        let mut at_groups: Vec<Vec<(String, Vec<f64>)>> = Vec::new();
        let mut noatlegend = false;
        let mut small_opt = false;
        let mut do_post = false;
        let mut nooffset_opt = false;
        let mut level = m.level;

        let parse_at_clause = |inner: &str| -> Result<Vec<(String, Vec<f64>)>, String> {
            // Normalize whitespace around `=` so `female = 0` and `female=0` parse identically.
            let mut norm = String::with_capacity(inner.len());
            let chars: Vec<char> = inner.chars().collect();
            let mut ci = 0usize;
            while ci < chars.len() {
                if chars[ci] == '=' {
                    while norm.ends_with(' ') || norm.ends_with('\t') {
                        norm.pop();
                    }
                    norm.push('=');
                    ci += 1;
                    while ci < chars.len() && (chars[ci] == ' ' || chars[ci] == '\t') {
                        ci += 1;
                    }
                } else {
                    norm.push(chars[ci]);
                    ci += 1;
                }
            }
            let mut pairs = Vec::new();
            for tok in split_option_tokens(&norm) {
                if let Some((vn, vr)) = tok.split_once('=') {
                    let vn = vn.trim().to_string();
                    let vr = vr.trim();
                    let vals = if let Some(g) = vr.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                        parse_stata_numlist_simple(g)?
                    } else {
                        vec![vr
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid at value '{vr}'")))?]
                    };
                    pairs.push((vn, vals));
                }
            }
            Ok(pairs)
        };

        for opt in split_option_tokens(options) {
            let low = opt.trim().to_ascii_lowercase();
            if low == "noatlegend" {
                noatlegend = true;
            } else if low == "nooffset" {
                nooffset_opt = true;
            } else if low == "small" {
                if m.df_method.is_none() {
                    return Err(rc_err(198, "option small requires dfmethod()"));
                }
                small_opt = true;
            } else if low == "post" {
                do_post = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                dydx_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["predict", "pred"]) {
                pred_raw = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                let pairs = parse_at_clause(&inner)?;
                if !pairs.is_empty() {
                    at_groups.push(pairs);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                if !lv.is_finite() || !(10.0..=99.99).contains(&lv) {
                    return Err(rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else {
                return Err(rc_err(
                    198,
                    format!("margins option {opt} is not supported for [ME] models"),
                ));
            }
        }
        let _ = noatlegend;

        type IntervalBounds = (Option<f64>, Option<f64>);
        let parse_bounds = |s: &str, kw: &str| -> Result<Option<IntervalBounds>, String> {
            let sl = s.to_ascii_lowercase();
            let Some(idx) = sl.find(kw) else {
                return Ok(None);
            };
            let sub = &s[idx + kw.len()..];
            let mut depth = 1i32;
            let mut end = sub.len();
            for (ci, ch) in sub.char_indices() {
                if ch == '(' {
                    depth += 1;
                } else if ch == ')' {
                    depth -= 1;
                    if depth == 0 {
                        end = ci;
                        break;
                    }
                }
            }
            let inner = &sub[..end];
            let (a_s, b_s) = inner.split_once(',').unwrap_or((".", "."));
            let eval_b = |tok: &str| -> Result<Option<f64>, String> {
                let t = tok.trim();
                if t.is_empty() || t == "." {
                    return Ok(None);
                }
                if let Ok(v) = t.parse::<f64>() {
                    return Ok(Some(v));
                }
                let env = crate::expression::EvalEnv::scalar(&self.options.username, &self.cwd);
                match crate::expression::evaluate(t, &env)? {
                    Cell::Number(v) if v.is_finite() => Ok(Some(v)),
                    _ => Ok(None),
                }
            };
            Ok(Some((eval_b(a_s)?, eval_b(b_s)?)))
        };

        // Parse predict() spec across all [ME] model families
        let is_glmm = matches!(
            m.cmd,
            MeCommand::Meglm
                | MeCommand::Melogit
                | MeCommand::Meprobit
                | MeCommand::Mecloglog
                | MeCommand::Meologit
                | MeCommand::Meoprobit
                | MeCommand::Mepoisson
                | MeCommand::Menbreg
        );
        #[derive(Clone, Copy)]
        enum MarginsMePred {
            PrInterval { lo: Option<f64>, hi: Option<f64>, fixedonly: bool },
            ExpectedInterval { lo: Option<f64>, hi: Option<f64>, fixedonly: bool },
            YstarInterval { lo: Option<f64>, hi: Option<f64>, fixedonly: bool },
            SurvMean { fixedonly: bool },
            SurvMedian { fixedonly: bool },
            SurvProb { fixedonly: bool },
            SurvHazard { fixedonly: bool },
            GlmmMu { outcome_idx: usize, fixedonly: bool },
            MenlPred,
            Eta,
        }
        let mut fixedonly = false;
        let mut m_eta = false;
        let mut m_mu = false;
        let mut m_pr = false;
        let mut m_mean = false;
        let mut m_median = false;
        let mut m_surv = false;
        let mut m_hazard = false;
        let mut m_pr_bounds: Option<IntervalBounds> = None;
        let mut m_e_bounds: Option<IntervalBounds> = None;
        let mut m_ystar_bounds: Option<IntervalBounds> = None;
        let mut outcome_idx: Option<usize> = None;
        for tok in split_option_tokens(&pred_raw) {
            let tlow = tok.trim().to_ascii_lowercase();
            if tlow.is_empty() {
                continue;
            }
            if tlow == "nooffset" {
                nooffset_opt = true;
            } else if "fixedonly".starts_with(&tlow) && tlow.len() >= 5 {
                fixedonly = true;
            } else if tlow == "marginal" {
                fixedonly = false;
            } else if let Some(inner) = parse_paren_option(&tok, &["conditional", "cond"]) {
                let il = inner.trim().to_ascii_lowercase();
                if il.starts_with("fix") {
                    fixedonly = true;
                } else {
                    return Err(rc_err(198, format!("prediction option conditional({inner}) not appropriate with margins")));
                }
            } else if tlow == "xb" || tlow == "eta" {
                m_eta = true;
            } else if tlow == "mu" {
                m_mu = true;
            } else if tlow == "pr" || tlow == "p" {
                m_pr = true;
            } else if tlow == "mean" {
                m_mean = true;
            } else if "median".starts_with(&tlow) && tlow.len() >= 3 {
                m_median = true;
            } else if "survival".starts_with(&tlow) && tlow.len() >= 4 {
                m_surv = true;
            } else if "hazard".starts_with(&tlow) && tlow.len() >= 3 {
                m_hazard = true;
            } else if tlow == "yhat" && m.cmd == MeCommand::Menl {
                // valid default for menl
            } else if tlow.starts_with("pr(") {
                if let Some(b) = parse_bounds(&tok, "pr(")? {
                    m_pr_bounds = Some(b);
                } else {
                    return Err(rc_err(198, format!("invalid predict({tok})")));
                }
            } else if tlow.starts_with("e(") {
                if let Some(b) = parse_bounds(&tok, "e(")? {
                    m_e_bounds = Some(b);
                } else {
                    return Err(rc_err(198, format!("invalid predict({tok})")));
                }
            } else if tlow.starts_with("ystar(") {
                if let Some(b) = parse_bounds(&tok, "ystar(")? {
                    m_ystar_bounds = Some(b);
                } else {
                    return Err(rc_err(198, format!("invalid predict({tok})")));
                }
            } else if let Some(oi) = parse_paren_option(&tok, &["outcome", "out"]) {
                if m.family != crate::me::MeFamily::Ordinal {
                    return Err(rc_err(198, "outcome() only allowed for ordinal models"));
                }
                let t = oi.trim();
                if let Some(rest_num) = t.strip_prefix('#') {
                    let v = rest_num
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid outcome({t})")))?;
                    if v == 0 || (!m.categories.is_empty() && v > m.categories.len()) {
                        return Err(rc_err(303, format!("outcome({t}) not found")));
                    }
                    outcome_idx = Some(v - 1);
                } else if let Ok(v) = t.parse::<f64>() {
                    let pos = m
                        .categories
                        .iter()
                        .position(|&c| (c - v).abs() < 1e-9)
                        .ok_or_else(|| rc_err(303, format!("outcome({t}) not found")))?;
                    outcome_idx = Some(pos);
                } else {
                    return Err(rc_err(198, format!("invalid outcome({t})")));
                }
            } else {
                return Err(rc_err(198, format!("prediction option {tok} not appropriate with margins")));
            }
        }
        let n_mstats = [
            m_eta, m_mu, m_pr, m_mean, m_median, m_surv, m_hazard,
            m_pr_bounds.is_some(), m_e_bounds.is_some(), m_ystar_bounds.is_some(),
        ]
        .iter()
        .filter(|&&b| b)
        .count();
        if n_mstats > 1 {
            return Err(rc_err(198, "only one statistic allowed in predict()"));
        }
        let mut ordinal_all_outcomes = false;
        let pred_kind = if m.cmd == MeCommand::Menl {
            if n_mstats > 0 {
                return Err(rc_err(198, "predict() option not allowed with menl in margins"));
            }
            MarginsMePred::MenlPred
        } else if matches!(m.cmd, MeCommand::Metobit | MeCommand::Meintreg) {
            if m_mu || m_pr || m_mean || m_median || m_surv || m_hazard {
                return Err(rc_err(198, "prediction option not appropriate with margins"));
            }
            if let Some((lo, hi)) = m_pr_bounds {
                MarginsMePred::PrInterval { lo, hi, fixedonly }
            } else if let Some((lo, hi)) = m_e_bounds {
                MarginsMePred::ExpectedInterval { lo, hi, fixedonly }
            } else if let Some((lo, hi)) = m_ystar_bounds {
                MarginsMePred::YstarInterval { lo, hi, fixedonly }
            } else {
                MarginsMePred::Eta
            }
        } else if m.cmd == MeCommand::Mestreg {
            if m_mu || m_pr || m_pr_bounds.is_some() || m_e_bounds.is_some() || m_ystar_bounds.is_some() {
                return Err(rc_err(198, "prediction option not appropriate with margins"));
            }
            if m_median {
                MarginsMePred::SurvMedian { fixedonly }
            } else if m_surv {
                MarginsMePred::SurvProb { fixedonly }
            } else if m_hazard {
                MarginsMePred::SurvHazard { fixedonly }
            } else if m_eta {
                MarginsMePred::Eta
            } else {
                MarginsMePred::SurvMean { fixedonly }
            }
        } else if is_glmm {
            if m_mean || m_median || m_surv || m_hazard || m_pr_bounds.is_some() || m_e_bounds.is_some() || m_ystar_bounds.is_some() {
                return Err(rc_err(198, "prediction option not appropriate with margins"));
            }
            if m_mu && m.family == crate::me::MeFamily::Ordinal {
                return Err(rc_err(198, "option mu not allowed for ordinal models"));
            }
            if m_pr && !matches!(m.family, crate::me::MeFamily::Bernoulli | crate::me::MeFamily::Binomial | crate::me::MeFamily::Ordinal) {
                return Err(rc_err(198, "option pr not allowed with this family"));
            }
            if m_eta {
                MarginsMePred::Eta
            } else {
                if outcome_idx.is_none() && m.family == crate::me::MeFamily::Ordinal && m.categories.len() > 1 {
                    ordinal_all_outcomes = true;
                }
                MarginsMePred::GlmmMu {
                    outcome_idx: outcome_idx.unwrap_or(0),
                    fixedonly,
                }
            }
        } else {
            if n_mstats > 0 && !m_eta {
                return Err(rc_err(198, "prediction option not appropriate with margins"));
            }
            MarginsMePred::Eta
        };

        // Estimation sample rows + per-row weights (for fw/pw/iw/svy models)
        let q_mask = self.selected_mask(ds, &quals)?;
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| q_mask.get(r).copied().unwrap_or(false) && m.sample_mask.get(r).copied().unwrap_or(false))
            .collect();
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let mut row_w = vec![1.0_f64; rows.len()];
        let is_fw_margins = matches!(m.wtype.as_deref(), Some("fweight"))
            || m.higher_weights.iter().any(|(wt, _)| wt == "fweight");
        if let Some(ref we) = m.wexp {
            let expr = we.trim().trim_start_matches('=').trim();
            for (idx, &r) in rows.iter().enumerate() {
                let env = crate::expression::EvalEnv::row(ds, r, &self.options.username, &self.cwd);
                if let Ok(Cell::Number(v)) = crate::expression::evaluate(expr, &env) {
                    if v.is_finite() && v > 0.0 {
                        row_w[idx] *= v;
                    }
                }
            }
        }
        for (_, wexpr) in &m.higher_weights {
            for (idx, &r) in rows.iter().enumerate() {
                let env = crate::expression::EvalEnv::row(ds, r, &self.options.username, &self.cwd);
                if let Ok(Cell::Number(v)) = crate::expression::evaluate(wexpr, &env) {
                    if v.is_finite() && v > 0.0 {
                        row_w[idx] *= v;
                    }
                }
            }
        }
        let w_sum: f64 = row_w.iter().sum::<f64>().max(1e-30);
        let n_obs_disp: usize = if is_fw_margins {
            w_sum.round() as usize
        } else {
            rows.len()
        };

        // Helper: exact marginal RE variance for a row (shared with `exec_stcurve`)
        let eval_row_re_var = |row_buf: &[Cell], params: &[f64]| -> f64 {
            eval_me_row_re_var(&m, row_buf, params)
        };

        let active_terms: Vec<&crate::regression::DesignTerm> = m
            .x_terms
            .iter()
            .enumerate()
            .filter(|(j, _)| !m.x_omitted.get(*j).copied().unwrap_or(false))
            .map(|(_, t)| t)
            .collect();
        let active_has_cons = m.has_intercept
            && !m.x_omitted.get(m.x_terms.len()).copied().unwrap_or(false);
        let (gh_z, gh_w) = crate::me::glmm::glmm_gh_prob(15);
        let bin_col = m.glmm_cache.as_ref().and_then(|c| c.binomial_col);
        let bin_const = m.glmm_cache.as_ref().and_then(|c| c.binomial_const);

        let eval_row_with_overrides = |row_idx: usize, b_vec: &[f64], overrides: &[(usize, f64)]| -> f64 {
            let mut row_buf = ds.rows[row_idx].clone();
            for &(col, val) in overrides {
                row_buf[col] = Cell::Number(val);
            }
            let mut xb = 0.0;
            for (k, t) in active_terms.iter().enumerate() {
                xb += t.eval(&row_buf).unwrap_or(0.0) * b_vec[k];
            }
            if active_has_cons {
                xb += b_vec[active_terms.len()];
            }
            if !nooffset_opt {
                if let Some(oc) = m.offset_col {
                    if let Some(ov) = row_buf[oc].as_number() {
                        xb += if m.offset_is_log { ov.max(1e-30).ln() } else { ov };
                    }
                }
            }
            // Stata differentiates `pr()`/`e()`/`ystar()` wrt FE and residual scale holding RE variances fixed at `&m.b`.
            let v_re_src: &[f64] = if matches!(
                pred_kind,
                MarginsMePred::PrInterval { .. }
                    | MarginsMePred::ExpectedInterval { .. }
                    | MarginsMePred::YstarInterval { .. }
            ) {
                &m.b
            } else {
                b_vec
            };
            let pred_fixedonly = match pred_kind {
                MarginsMePred::PrInterval { fixedonly, .. }
                | MarginsMePred::ExpectedInterval { fixedonly, .. }
                | MarginsMePred::YstarInterval { fixedonly, .. }
                | MarginsMePred::SurvMean { fixedonly }
                | MarginsMePred::SurvMedian { fixedonly }
                | MarginsMePred::SurvProb { fixedonly }
                | MarginsMePred::SurvHazard { fixedonly }
                | MarginsMePred::GlmmMu { fixedonly, .. } => fixedonly,
                _ => false,
            };
            let v_re = if pred_fixedonly {
                0.0
            } else {
                eval_row_re_var(&row_buf, v_re_src)
            };
            match pred_kind {
                MarginsMePred::PrInterval { lo, hi, .. }
                | MarginsMePred::ExpectedInterval { lo, hi, .. }
                | MarginsMePred::YstarInterval { lo, hi, .. } => {
                    let sig_e = m
                        .resid
                        .as_ref()
                        .and_then(|r| r.b_indices.first().copied())
                        .map(|bi| b_vec[bi].exp())
                        .unwrap_or(1.0);
                    let s = (sig_e * sig_e + v_re).max(1e-24).sqrt();
                    match pred_kind {
                        MarginsMePred::PrInterval { .. } => normal_pred_pr(xb, s, lo, hi),
                        MarginsMePred::ExpectedInterval { .. } => crate::me::glmm::normal_pred_e(xb, s, lo, hi),
                        _ => crate::me::glmm::normal_pred_ystar(xb, s, lo, hi),
                    }
                }
                MarginsMePred::SurvMean { .. } => {
                    let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| b_vec[bi]).collect();
                    let dist = m.surv_dist.unwrap_or(crate::me::MeSurvDist::Weibull);
                    surv_cond_mean(dist, m.surv_aft, xb, &aux_v) * (0.5 * v_re).exp()
                }
                MarginsMePred::SurvMedian { .. } => {
                    let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| b_vec[bi]).collect();
                    let dist = m.surv_dist.unwrap_or(crate::me::MeSurvDist::Weibull);
                    let sd_re = v_re.max(0.0).sqrt();
                    crate::me::glmm::surv_marg_median(dist, m.surv_aft, xb, sd_re, &aux_v, &gh_z, &gh_w)
                }
                MarginsMePred::SurvProb { .. } | MarginsMePred::SurvHazard { .. } => {
                    let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| b_vec[bi]).collect();
                    let dist = m.surv_dist.unwrap_or(crate::me::MeSurvDist::Weibull);
                    let t_val = m
                        .glmm_cache
                        .as_ref()
                        .and_then(|c| c.t_col)
                        .and_then(|tc| row_buf[tc].as_number())
                        .unwrap_or(1.0)
                        .max(1e-6);
                    let sd_re = v_re.max(0.0).sqrt();
                    if matches!(pred_kind, MarginsMePred::SurvProb { .. }) {
                        surv_marg_surv(dist, m.surv_aft, t_val, xb, sd_re, &aux_v, &gh_z, &gh_w)
                    } else {
                        surv_marg_hazard(dist, m.surv_aft, t_val, xb, sd_re, &aux_v, &gh_z, &gh_w)
                    }
                }
                MarginsMePred::GlmmMu { outcome_idx, fixedonly } => {
                    let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| b_vec[bi]).collect();
                    let n_t = if m.family == crate::me::MeFamily::Binomial {
                        bin_col
                            .and_then(|c| row_buf[c].as_number())
                            .or(bin_const)
                            .unwrap_or(1.0)
                            .max(1.0)
                    } else {
                        1.0
                    };
                    let vr = if fixedonly { 0.0 } else { v_re };
                    crate::me::glmm::eval_glmm_marginal_mu(
                        m.family,
                        m.link,
                        xb,
                        vr,
                        n_t,
                        &aux_v,
                        Some(outcome_idx),
                        &gh_z,
                        &gh_w,
                    )
                }
                MarginsMePred::MenlPred => xb,
                MarginsMePred::Eta => xb,
            }
        };

        let eval_mean_override_pk = |pk: MarginsMePred, b_vec: &[f64], overrides: &[(usize, f64)]| -> f64 {
            if matches!(pk, MarginsMePred::MenlPred) {
                if let Some(ref st) = m.menl_state {
                    return crate::me::menl::eval_menl_fixed_mean(st, ds, &rows, b_vec, overrides);
                }
            }
            let s: f64 = rows
                .iter()
                .zip(row_w.iter())
                .map(|(&r, &w)| {
                    let v = match pk {
                        MarginsMePred::GlmmMu { outcome_idx, fixedonly } => {
                            let mut row_buf = ds.rows[r].clone();
                            for &(col, val) in overrides {
                                row_buf[col] = Cell::Number(val);
                            }
                            let mut xb = 0.0;
                            for (k, t) in active_terms.iter().enumerate() {
                                xb += t.eval(&row_buf).unwrap_or(0.0) * b_vec[k];
                            }
                            if active_has_cons {
                                xb += b_vec[active_terms.len()];
                            }
                            if !nooffset_opt {
                                if let Some(oc) = m.offset_col {
                                    if let Some(ov) = row_buf[oc].as_number() {
                                        xb += if m.offset_is_log { ov.max(1e-30).ln() } else { ov };
                                    }
                                }
                            }
                            let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| b_vec[bi]).collect();
                            let n_t = if m.family == crate::me::MeFamily::Binomial {
                                bin_col.and_then(|c| row_buf[c].as_number()).or(bin_const).unwrap_or(1.0).max(1.0)
                            } else {
                                1.0
                            };
                            let vr = if fixedonly { 0.0 } else { eval_row_re_var(&row_buf, b_vec) };
                            crate::me::glmm::eval_glmm_marginal_mu(
                                m.family,
                                m.link,
                                xb,
                                vr,
                                n_t,
                                &aux_v,
                                Some(outcome_idx),
                                &gh_z,
                                &gh_w,
                            )
                        }
                        _ => eval_row_with_overrides(r, b_vec, overrides),
                    };
                    w * v
                })
                .sum();
            s / w_sum
        };

        let eval_mean_deriv_pk = |pk: MarginsMePred, b_vec: &[f64], base_ov: &[(usize, f64)], col: usize| -> f64 {
            if matches!(pk, MarginsMePred::MenlPred) {
                if let Some(ref st) = m.menl_state {
                    return crate::me::menl::eval_menl_fixed_deriv(st, ds, &rows, b_vec, base_ov, col);
                }
            }
            let mut sum = 0.0;
            let mut w_tot = 0.0;
            for (&r, &w) in rows.iter().zip(row_w.iter()) {
                let x_cur = base_ov
                    .iter()
                    .find(|&&(c, _)| c == col)
                    .map(|&(_, v)| v)
                    .or_else(|| ds.rows[r][col].as_number());
                let Some(xv) = x_cur else {
                    continue;
                };
                let h = 1e-5 * (1.0 + xv.abs());
                let mut ov_p = base_ov.to_vec();
                let mut ov_m = base_ov.to_vec();
                ov_p.retain(|&(c, _)| c != col);
                ov_m.retain(|&(c, _)| c != col);
                ov_p.push((col, xv + h));
                ov_m.push((col, xv - h));
                let eval_r_pk = |ov: &[(usize, f64)]| -> f64 {
                    if let MarginsMePred::GlmmMu { outcome_idx, fixedonly } = pk {
                        let mut row_buf = ds.rows[r].clone();
                        for &(c, v) in ov {
                            row_buf[c] = Cell::Number(v);
                        }
                        let mut xb = 0.0;
                        for (k, t) in active_terms.iter().enumerate() {
                            xb += t.eval(&row_buf).unwrap_or(0.0) * b_vec[k];
                        }
                        if active_has_cons {
                            xb += b_vec[active_terms.len()];
                        }
                        if !nooffset_opt {
                            if let Some(oc) = m.offset_col {
                                if let Some(ov_v) = row_buf[oc].as_number() {
                                    xb += if m.offset_is_log { ov_v.max(1e-30).ln() } else { ov_v };
                                }
                            }
                        }
                        let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| b_vec[bi]).collect();
                        let n_t = if m.family == crate::me::MeFamily::Binomial {
                            bin_col.and_then(|c| row_buf[c].as_number()).or(bin_const).unwrap_or(1.0).max(1.0)
                        } else {
                            1.0
                        };
                        let vr = if fixedonly { 0.0 } else { eval_row_re_var(&row_buf, b_vec) };
                        crate::me::glmm::eval_glmm_marginal_mu(
                            m.family,
                            m.link,
                            xb,
                            vr,
                            n_t,
                            &aux_v,
                            Some(outcome_idx),
                            &gh_z,
                            &gh_w,
                        )
                    } else {
                        eval_row_with_overrides(r, b_vec, ov)
                    }
                };
                let fp = eval_r_pk(&ov_p);
                let fm = eval_r_pk(&ov_m);
                sum += w * (fp - fm) / (2.0 * h);
                w_tot += w;
            }
            if w_tot > 0.0 { sum / w_tot } else { f64::NAN }
        };

        // Expand `at_groups` into a flat list of scenario overrides (each `at()` clause is a separate scenario block).
        let at_scenarios: Vec<(String, Vec<(usize, f64)>)> = if at_groups.is_empty() {
            vec![(String::new(), Vec::new())]
        } else {
            let mut out = Vec::new();
            for grp in &at_groups {
                type AtCombo = (Vec<String>, Vec<(usize, f64)>);
                let mut combos: Vec<AtCombo> = vec![(Vec::new(), Vec::new())];
                for (vn, vals) in grp {
                    let col = ds.column_index(vn)?;
                    let mut next = Vec::with_capacity(combos.len() * vals.len());
                    for (lbls, ov) in &combos {
                        for &v in vals {
                            let mut nl = lbls.clone();
                            let vs = if (v - v.round()).abs() < 1e-9 {
                                format!("{}", v.round() as i64)
                            } else {
                                format!("{v}")
                            };
                            nl.push(format!("{vn}={vs}"));
                            let mut no = ov.clone();
                            no.push((col, v));
                            next.push((nl, no));
                        }
                    }
                    combos = next;
                }
                for (nl, no) in combos {
                    out.push((nl.join(" "), no));
                }
            }
            out
        };

        // Build list of margin scenarios `(label, est, grad)`
        let mut labels: Vec<String> = Vec::new();
        let mut ests: Vec<f64> = Vec::new();
        let mut ses: Vec<f64> = Vec::new();
        let mut v_mat: Vec<Vec<f64>> = Vec::new();
        let mut grads: Vec<Vec<f64>> = Vec::new();
        let k_b = m.b.len();
        let h_vec: Vec<f64> = m.b.iter().map(|&v| 1e-5 * (1.0 + v.abs())).collect();
        let is_dydx = dydx_raw.is_some();

        let strip_fv_prefix = |tok: &str| -> (String, bool, bool) {
            let t = tok.trim();
            if let Some(rest) = t.strip_prefix("c.").or_else(|| t.strip_prefix("C.")) {
                return (rest.to_string(), false, true);
            }
            if let Some(rest) = t.strip_prefix("i.").or_else(|| t.strip_prefix("I.")) {
                return (rest.to_string(), true, false);
            }
            if let Some((_, rest)) = t.split_once('.') {
                if t.starts_with("ib") || t.starts_with("IB") || t.starts_with('b') || t.starts_with('B') || t.starts_with("fv") {
                    return (rest.to_string(), true, false);
                }
            }
            (t.to_string(), false, false)
        };

        let is_model_factor = |vname: &str| -> bool {
            let suffix = format!(".{}", vname.to_ascii_lowercase());
            m.fe_names.iter().any(|nm| {
                let core = nm.split_once(':').map(|(_, r)| r).unwrap_or(nm.as_str());
                core.split('#').any(|part| {
                    let pl = part.to_ascii_lowercase();
                    pl.ends_with(&suffix) && !pl.starts_with("c.")
                })
            })
        };

        let outcome_targets: Vec<Option<usize>> = if ordinal_all_outcomes {
            (0..m.categories.len()).map(Some).collect()
        } else {
            vec![None]
        };
        let fixedonly_glmm = matches!(pred_kind, MarginsMePred::GlmmMu { fixedonly: true, .. });

        for out_opt in outcome_targets {
            let pk_cur = if let Some(k_out) = out_opt {
                MarginsMePred::GlmmMu {
                    outcome_idx: k_out,
                    fixedonly: fixedonly_glmm,
                }
            } else {
                pred_kind
            };
            let fmt_ord_lbl = |base: String| -> String {
                if let Some(k_out) = out_opt {
                    if base.is_empty() || base == "_cons" {
                        format!("{}._predict", k_out + 1)
                    } else {
                        format!("{}._predict#{base}", k_out + 1)
                    }
                } else {
                    base
                }
            };

        if let Some(ref dv_str) = dydx_raw {
            let mut var_specs: Vec<(String, bool, bool)> = Vec::new();
            for tok in dv_str.split_whitespace() {
                if tok == "*" {
                    if m.cmd == MeCommand::Menl {
                        if let Some(ref st) = m.menl_state {
                            let mut excl: std::collections::HashSet<String> = std::collections::HashSet::new();
                            excl.insert(st.depvar_name.to_ascii_lowercase());
                            if let Some(ref tv) = st.tsorder_var {
                                excl.insert(tv.to_ascii_lowercase());
                            }
                            for lp in &st.level_paths {
                                for lv in lp {
                                    excl.insert(lv.to_ascii_lowercase());
                                }
                            }
                            let mut seen = std::collections::HashSet::new();
                            for nm in &m.fe_names {
                                let core = nm.split_once(':').map(|(_, r)| r).unwrap_or(nm.as_str());
                                if core == "_cons" || core.is_empty() {
                                    continue;
                                }
                                for part in core.split('#') {
                                    let vn = if let Some((_, v)) = part.split_once('.') { v } else { part };
                                    let vl = vn.to_ascii_lowercase();
                                    if !excl.contains(&vl) && seen.insert(vl) && ds.column_index(vn).is_ok() {
                                        var_specs.push((vn.to_string(), false, false));
                                    }
                                }
                            }
                            let sorted_vars: std::collections::BTreeSet<String> =
                                st.var_cols.keys().cloned().collect();
                            for k in sorted_vars {
                                let kl = k.to_ascii_lowercase();
                                if !excl.contains(&kl) && seen.insert(kl) && ds.column_index(&k).is_ok() {
                                    var_specs.push((k, false, false));
                                }
                            }
                        }
                    } else {
                        let mut seen = std::collections::HashSet::new();
                        for nm in &m.fe_names {
                            if nm == "_cons" {
                                continue;
                            }
                            for part in nm.split('#') {
                                let (vn, is_f, is_c) = if let Some(v) = part.strip_prefix("c.").or_else(|| part.strip_prefix("C.")) {
                                    (v.to_string(), false, true)
                                } else if let Some((_, v)) = part.split_once('.') {
                                    (v.to_string(), true, false)
                                } else {
                                    (part.to_string(), false, false)
                                };
                                if seen.insert(vn.to_ascii_lowercase()) && ds.column_index(&vn).is_ok() {
                                    var_specs.push((vn, is_f, is_c));
                                }
                            }
                        }
                    }
                } else {
                    var_specs.push(strip_fv_prefix(tok));
                }
            }
            for (vn, exp_f, exp_c) in var_specs {
                let col = ds.column_index(&vn)?;
                let discrete = exp_f || (!exp_c && is_model_factor(&vn));
                if discrete {
                    let mut uniq: Vec<f64> = Vec::new();
                    for &r in &rows {
                        if let Some(v) = ds.rows[r][col].as_number() {
                            if !uniq.iter().any(|&u| (u - v).abs() < 1e-12) {
                                uniq.push(v);
                            }
                        }
                    }
                    uniq.sort_by(|a, b| a.total_cmp(b));
                    let vn_low = vn.to_ascii_lowercase();
                    let suffix = format!(".{vn_low}");
                    let model_base = m
                        .fe_names
                        .iter()
                        .enumerate()
                        .find_map(|(fi, nm)| {
                            if !m.x_omitted.get(fi).copied().unwrap_or(false) || nm.contains('#') {
                                return None;
                            }
                            let core = nm.split_once(':').map(|(_, r)| r).unwrap_or(nm.as_str());
                            let nl = core.to_ascii_lowercase();
                            let rest_nm = nl.strip_suffix(&suffix)?;
                            let num_s = rest_nm
                                .strip_suffix("bn")
                                .or_else(|| rest_nm.strip_suffix('b'))?;
                            num_s.parse::<f64>().ok()
                        })
                        .or_else(|| {
                            // `expand_single_factor` omits the base level entirely from `fe_names`
                            // rather than emitting `{lvl}b.{var}`, so infer the base as the sample
                            // level missing from the main-effect `{lvl}.{var}` entries in `fe_names`.
                            let in_fe: Vec<f64> = m
                                .fe_names
                                .iter()
                                .filter(|nm| !nm.contains('#'))
                                .filter_map(|nm| {
                                    let core = nm.split_once(':').map(|(_, r)| r).unwrap_or(nm.as_str());
                                    let nl = core.to_ascii_lowercase();
                                    let rest_nm = nl.strip_suffix(&suffix)?;
                                    let num_s = rest_nm
                                        .strip_suffix("bn")
                                        .or_else(|| rest_nm.strip_suffix('b'))
                                        .unwrap_or(rest_nm);
                                    num_s.parse::<f64>().ok()
                                })
                                .collect();
                            if in_fe.is_empty() {
                                return None;
                            }
                            uniq.iter()
                                .copied()
                                .find(|&u| !in_fe.iter().any(|&f| (f - u).abs() < 1e-9))
                        });
                    let base = model_base
                        .filter(|&bv| uniq.iter().any(|&u| (u - bv).abs() < 1e-9))
                        .unwrap_or_else(|| uniq.first().copied().unwrap_or(0.0));
                    for (at_lbl, at_ov) in &at_scenarios {
                        for &lvl in &uniq {
                            if (lvl - base).abs() < 1e-9 {
                                continue;
                            }
                            let eval_fn = |bv: &[f64]| {
                                let mut ov_hi = at_ov.clone();
                                let mut ov_lo = at_ov.clone();
                                ov_hi.retain(|&(c, _)| c != col);
                                ov_lo.retain(|&(c, _)| c != col);
                                ov_hi.push((col, lvl));
                                ov_lo.push((col, base));
                                eval_mean_override_pk(pk_cur, bv, &ov_hi)
                                    - eval_mean_override_pk(pk_cur, bv, &ov_lo)
                            };
                            let est = eval_fn(&m.b);
                            let mut g = vec![0.0; k_b];
                            for j in 0..k_b {
                                let mut bp = m.b.clone();
                                let mut bm = m.b.clone();
                                bp[j] += h_vec[j];
                                bm[j] -= h_vec[j];
                                g[j] = (eval_fn(&bp) - eval_fn(&bm)) / (2.0 * h_vec[j]);
                            }
                            let lv_s = if (lvl - lvl.round()).abs() < 1e-9 {
                                format!("{}", lvl.round() as i64)
                            } else {
                                format!("{lvl}")
                            };
                            let lbl = if at_lbl.is_empty() {
                                format!("{lv_s}.{vn}")
                            } else {
                                format!("{lv_s}.{vn}@{at_lbl}")
                            };
                            labels.push(fmt_ord_lbl(lbl));
                            ests.push(est);
                            grads.push(g);
                        }
                    }
                } else {
                    for (at_lbl, at_ov) in &at_scenarios {
                        let est = eval_mean_deriv_pk(pk_cur, &m.b, at_ov, col);
                        let mut g = vec![0.0; k_b];
                        for j in 0..k_b {
                            let mut bp = m.b.clone();
                            let mut bm = m.b.clone();
                            bp[j] += h_vec[j];
                            bm[j] -= h_vec[j];
                            g[j] = (eval_mean_deriv_pk(pk_cur, &bp, at_ov, col)
                                - eval_mean_deriv_pk(pk_cur, &bm, at_ov, col))
                                / (2.0 * h_vec[j]);
                        }
                        let lbl = if at_lbl.is_empty() {
                            vn.clone()
                        } else {
                            format!("{vn}@{at_lbl}")
                        };
                        labels.push(fmt_ord_lbl(lbl));
                        ests.push(est);
                        grads.push(g);
                    }
                }
            }
        } else if !margin_var.is_empty() {
            let mterms: Vec<&str> = margin_var.split_whitespace().collect();
            let multi_mterm = mterms.len() > 1;
            for mterm in mterms {
                if mterm.contains('#') {
                    let var_names: Vec<&str> = mterm.split('#').map(str::trim).filter(|s| !s.is_empty()).collect();
                    let mut cols = Vec::with_capacity(var_names.len());
                    let mut uniq_lists = Vec::with_capacity(var_names.len());
                    for vn in &var_names {
                        let (clean_vn, _, _) = strip_fv_prefix(vn);
                        let col = ds.column_index(&clean_vn)?;
                        let mut uniq: Vec<f64> = Vec::new();
                        for &r in &rows {
                            if let Some(v) = ds.rows[r][col].as_number() {
                                if !uniq.iter().any(|&u| (u - v).abs() < 1e-12) {
                                    uniq.push(v);
                                }
                            }
                        }
                        uniq.sort_by(|a, b| a.total_cmp(b));
                        cols.push((clean_vn, col));
                        uniq_lists.push(uniq);
                    }
                    let mut combos: Vec<Vec<(usize, f64)>> = vec![Vec::new()];
                    let mut lbl_combos: Vec<Vec<String>> = vec![Vec::new()];
                    for (vi, (vn, col)) in cols.iter().enumerate() {
                        let mut next_c = Vec::new();
                        let mut next_l = Vec::new();
                        for (c, lc) in combos.iter().zip(lbl_combos.iter()) {
                            for &v in &uniq_lists[vi] {
                                let mut cc = c.clone();
                                cc.push((*col, v));
                                let vs = if (v - v.round()).abs() < 1e-9 {
                                    format!("{}", v.round() as i64)
                                } else {
                                    format!("{v}")
                                };
                                let mut ll = lc.clone();
                                ll.push(format!("{vs}.{vn}"));
                                next_c.push(cc);
                                next_l.push(ll);
                            }
                        }
                        combos = next_c;
                        lbl_combos = next_l;
                    }
                    for (at_lbl, at_ov) in &at_scenarios {
                        for (ov, lc) in combos.iter().zip(lbl_combos.iter()) {
                            let mut full_ov = at_ov.clone();
                            for &(c, v) in ov {
                                full_ov.retain(|&(ec, _)| ec != c);
                                full_ov.push((c, v));
                            }
                            let est = eval_mean_override_pk(pk_cur, &m.b, &full_ov);
                            let mut g = vec![0.0; k_b];
                            for j in 0..k_b {
                                let mut bp = m.b.clone();
                                let mut bm = m.b.clone();
                                bp[j] += h_vec[j];
                                bm[j] -= h_vec[j];
                                g[j] = (eval_mean_override_pk(pk_cur, &bp, &full_ov)
                                    - eval_mean_override_pk(pk_cur, &bm, &full_ov))
                                    / (2.0 * h_vec[j]);
                            }
                            let lbl = if at_lbl.is_empty() {
                                lc.join("#")
                            } else {
                                format!("{}@{at_lbl}", lc.join("#"))
                            };
                            labels.push(fmt_ord_lbl(lbl));
                            ests.push(est);
                            grads.push(g);
                        }
                    }
                } else {
                    let (clean_mv, _, _) = strip_fv_prefix(mterm);
                    let col = ds.column_index(&clean_mv)?;
                    let mut uniq: Vec<f64> = Vec::new();
                    for &r in &rows {
                        if let Some(v) = ds.rows[r][col].as_number() {
                            if !uniq.iter().any(|&u| (u - v).abs() < 1e-12) {
                                uniq.push(v);
                            }
                        }
                    }
                    uniq.sort_by(|a, b| a.total_cmp(b));
                    for (at_lbl, at_ov) in &at_scenarios {
                        for &lvl in &uniq {
                            let mut ov = at_ov.clone();
                            ov.retain(|&(c, _)| c != col);
                            ov.push((col, lvl));
                            let est = eval_mean_override_pk(pk_cur, &m.b, &ov);
                            let mut g = vec![0.0; k_b];
                            for j in 0..k_b {
                                let mut bp = m.b.clone();
                                let mut bm = m.b.clone();
                                bp[j] += h_vec[j];
                                bm[j] -= h_vec[j];
                                g[j] = (eval_mean_override_pk(pk_cur, &bp, &ov)
                                    - eval_mean_override_pk(pk_cur, &bm, &ov))
                                    / (2.0 * h_vec[j]);
                            }
                            let raw_lbl = if (lvl - lvl.round()).abs() < 1e-9 {
                                format!("{}", lvl.round() as i64)
                            } else {
                                format!("{lvl}")
                            };
                            let val_lbl = if m.nofvlabel {
                                raw_lbl
                            } else {
                                super::coef_table::lookup_value_label(Some(ds), &clean_mv, &raw_lbl)
                                    .unwrap_or(raw_lbl)
                            };
                            let base_lbl = if multi_mterm {
                                format!("{val_lbl}.{clean_mv}")
                            } else {
                                val_lbl
                            };
                            let lbl = if at_lbl.is_empty() {
                                base_lbl
                            } else {
                                format!("{base_lbl}@{at_lbl}")
                            };
                            labels.push(fmt_ord_lbl(lbl));
                            ests.push(est);
                            grads.push(g);
                        }
                    }
                }
            }
        } else if !at_groups.is_empty() {
            for (idx, (at_lbl, ov)) in at_scenarios.iter().enumerate() {
                let est = eval_mean_override_pk(pk_cur, &m.b, ov);
                let mut g = vec![0.0; k_b];
                for j in 0..k_b {
                    let mut bp = m.b.clone();
                    let mut bm = m.b.clone();
                    bp[j] += h_vec[j];
                    bm[j] -= h_vec[j];
                    g[j] = (eval_mean_override_pk(pk_cur, &bp, ov)
                        - eval_mean_override_pk(pk_cur, &bm, ov))
                        / (2.0 * h_vec[j]);
                }
                let lbl = if at_groups.len() == 1 {
                    format!("{}", idx + 1)
                } else {
                    at_lbl.clone()
                };
                labels.push(fmt_ord_lbl(lbl));
                ests.push(est);
                grads.push(g);
            }
        } else {
            let est = eval_mean_override_pk(pk_cur, &m.b, &[]);
            let mut g = vec![0.0; k_b];
            for j in 0..k_b {
                let mut bp = m.b.clone();
                let mut bm = m.b.clone();
                bp[j] += h_vec[j];
                bm[j] -= h_vec[j];
                g[j] = (eval_mean_override_pk(pk_cur, &bp, &[])
                    - eval_mean_override_pk(pk_cur, &bm, &[]))
                    / (2.0 * h_vec[j]);
            }
            labels.push(fmt_ord_lbl("_cons".to_string()));
            ests.push(est);
            grads.push(g);
        }
        }

        let use_small = small_opt && m.df_method.is_some() && m.k_f <= k_b;
        let v_src_mat = if use_small {
            // Substitute KR covariance on the fixed-effect subblock `0..m.k_f`.
            let mut combined = m.vcov.clone();
            if let Some(ref vkr) = m.v_kr {
                for a in 0..m.k_f.min(vkr.len()) {
                    for b in 0..m.k_f.min(vkr[a].len()) {
                        combined[a][b] = vkr[a][b];
                    }
                }
            }
            combined
        } else {
            m.vcov.clone()
        };

        let mm = ests.len();
        v_mat.resize(mm, vec![0.0; mm]);
        let mut ddfs: Vec<f64> = Vec::with_capacity(mm);
        for i in 0..mm {
            for j in 0..mm {
                let mut s = 0.0;
                for a in 0..k_b {
                    if grads[i][a] == 0.0 {
                        continue;
                    }
                    for b in 0..k_b {
                        s += grads[i][a] * v_src_mat[a][b] * grads[j][b];
                    }
                }
                v_mat[i][j] = s;
            }
            ses.push(v_mat[i][i].max(0.0).sqrt());
            if use_small {
                let l_row = grads[i][..m.k_f].to_vec();
                let (ddf, _) = compute_linear_contrast_df(&m, &[l_row], None).unwrap_or((100.0, 1.0));
                ddfs.push(ddf);
            } else {
                ddfs.push(f64::NAN);
            }
        }

        let alpha = (100.0 - level) / 100.0;
        let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
        if !quiet {
            println!();
            println!(
                "{:<48} Number of obs = {:>10}",
                if is_dydx { "Average marginal effects" } else { "Predictive margins" },
                n_obs_disp
            );
            println!("--------------------------------------------------------------------------------");
            println!(
                "{:>14} | {:>11} {:>10} {:>7} {:>7}  [{:.0}% conf. interval]",
                "",
                if is_dydx { "dy/dx" } else { "Margin" },
                "Std. err.",
                if use_small { "t" } else { "z" },
                if use_small { "P>|t|" } else { "P>|z|" },
                level
            );
            println!("---------------+----------------------------------------------------------------");
            for i in 0..mm {
                let b = ests[i];
                let se = ses[i];
                let (stat, p, crit) = if use_small {
                    let df = ddfs[i];
                    let t = if se > 0.0 { b / se } else { f64::NAN };
                    let pv = if t.is_finite() { crate::regression::t_two_sided_p(t.abs(), df) } else { f64::NAN };
                    (t, pv, crate::regression::t_inv_two_sided(alpha, df))
                } else {
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    (z, pv, z_crit)
                };
                let lo = b - crit * se;
                let hi = b + crit * se;
                println!(
                    "{:>14} | {:>11.7} {:>10.7} {:>7.2} {:>7.3}  {:>11.7} {:>11.7}",
                    labels[i], b, se, stat, p, lo, hi
                );
            }
            println!("--------------------------------------------------------------------------------");
        }

        let mut rt_data = vec![0.0; 9 * mm];
        for i in 0..mm {
            let b = ests[i];
            let se = ses[i];
            let (stat, p, crit, df_val) = if use_small {
                let df = ddfs[i];
                let t = if se > 0.0 { b / se } else { f64::NAN };
                let pv = if t.is_finite() { crate::regression::t_two_sided_p(t.abs(), df) } else { f64::NAN };
                (t, pv, crate::regression::t_inv_two_sided(alpha, df), df)
            } else {
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                (z, pv, z_crit, f64::NAN)
            };
            rt_data[i] = b;
            rt_data[mm + i] = se;
            rt_data[2 * mm + i] = stat;
            rt_data[3 * mm + i] = p;
            rt_data[4 * mm + i] = b - crit * se;
            rt_data[5 * mm + i] = b + crit * se;
            rt_data[6 * mm + i] = df_val;
            rt_data[7 * mm + i] = crit;
            rt_data[8 * mm + i] = 0.0;
        }
        let mut v_flat = Vec::with_capacity(mm * mm);
        for row in &v_mat {
            v_flat.extend_from_slice(row);
        }
        let r_b = crate::matrix::StataMatrix::from_vec_row(ests, vec![String::new(); mm], labels.clone());
        let r_v = crate::matrix::StataMatrix {
            rows: mm,
            cols: mm,
            data: v_flat,
            row_names: labels.clone(),
            col_names: labels.clone(),
            row_eqs: vec![String::new(); mm],
            col_eqs: vec![String::new(); mm],
        };
        let r_table = crate::matrix::StataMatrix {
            rows: 9,
            cols: mm,
            data: rt_data,
            row_names: vec!["b", "se", if use_small { "t" } else { "z" }, "pvalue", "ll", "ul", "df", "crit", "eform"]
                .into_iter()
                .map(String::from)
                .collect(),
            col_names: labels,
            row_eqs: vec![String::new(); 9],
            col_eqs: vec![String::new(); mm],
        };
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("N".to_string(), Cell::Number(n_obs_disp as f64));
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);
        if do_post {
            let mut b_coefs = HashMap::new();
            let mut se_coefs = HashMap::new();
            let mut coefs = Vec::with_capacity(mm);
            let mut ses_post = Vec::with_capacity(mm);
            let mut vcov_post = vec![vec![0.0; mm]; mm];
            for i in 0..mm {
                let nm = r_b.col_names.get(i).cloned().unwrap_or_default();
                let bv = r_b.get(0, i);
                let sv = r_v.get(i, i).max(0.0).sqrt();
                b_coefs.insert(nm.clone(), bv);
                se_coefs.insert(nm, sv);
                coefs.push(bv);
                ses_post.push(sv);
                for j in 0..mm {
                    vcov_post[i][j] = r_v.get(i, j);
                }
            }
            let mut posted = self.build_me_companion_regression(&m);
            posted.term_names = r_b.col_names.clone();
            posted.terms.clear();
            posted.coefs = coefs;
            posted.ses = ses_post;
            posted.vcov = vcov_post;
            posted.noconstant = true;
            posted.rank = mm;
            posted.extra_e.insert("cmd".to_string(), Cell::String("margins".to_string()));
            self.e_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
            self.e_matrices.insert("b".to_string(), r_b);
            self.e_matrices.insert("V".to_string(), r_v);
            self.b_coefs = Some(b_coefs);
            self.se_coefs = Some(se_coefs);
            self.last_regression = Some(posted);
        }
        Ok(())
    }

    /// `stcurve` for `mestreg` (marginal survivor / hazard curves).
    pub(super) fn exec_stcurve_me(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let m = self
            .active_me()
            .cloned()
            .ok_or_else(|| rc_err(301, "stcurve requires active mestreg model"))?;
        if m.cmd != MeCommand::Mestreg {
            return Err(rc_err(301, "stcurve requires active mestreg model"));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let (_, opts_str) = split_comma(rest);
        let mut is_hazard = false;
        let mut at_list: Vec<Vec<(String, f64)>> = Vec::new();
        let mut range_opt: Option<(f64, f64)> = None;
        for opt in split_option_tokens(opts_str) {
            let low = opt.trim().to_ascii_lowercase();
            if "hazard".starts_with(&low) && low.len() >= 3 {
                is_hazard = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["range"]) {
                let nums: Vec<f64> = inner
                    .split_whitespace()
                    .filter_map(|t| t.parse().ok())
                    .collect();
                if nums.len() >= 2 {
                    range_opt = Some((nums[0], nums[1]));
                }
            } else if low.starts_with("at") && opt.contains('(') && opt.ends_with(')') {
                let open = opt.find('(').unwrap();
                let inner = &opt[open + 1..opt.len() - 1];
                let mut pairs = Vec::new();
                for tok in split_option_tokens(inner) {
                    if let Some((vn, vv)) = tok.split_once('=') {
                        if let Ok(v) = vv.trim().parse::<f64>() {
                            pairs.push((vn.trim().to_string(), v));
                        }
                    }
                }
                at_list.push(pairs);
            }
        }
        if at_list.is_empty() {
            at_list.push(Vec::new());
        }
        let tc = ds.column_index("_t").map_err(|_| rc_err(119, "data not st"))?;
        let mut t_min = f64::INFINITY;
        let mut t_max = f64::NEG_INFINITY;
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| m.sample_mask.get(r).copied().unwrap_or(false))
            .collect();
        for &r in &rows {
            if let Some(t) = ds.rows[r][tc].as_number() {
                if t > 0.0 {
                    t_min = t_min.min(t);
                    t_max = t_max.max(t);
                }
            }
        }
        if let Some((lo, hi)) = range_opt {
            t_min = lo;
            t_max = hi;
        }
        if !t_min.is_finite() || !t_max.is_finite() || t_max <= t_min {
            t_min = 0.01;
            t_max = 10.0;
        }
        // Compute sample-mean row template
        let mut mean_row = ds.rows[rows[0]].clone();
        for c in 0..ds.variables.len() {
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for &r in &rows {
                if let Some(v) = ds.rows[r][c].as_number() {
                    sum += v;
                    cnt += 1;
                }
            }
            if cnt > 0 {
                mean_row[c] = Cell::Number(sum / cnt as f64);
            }
        }
        let active_terms: Vec<&crate::regression::DesignTerm> = m
            .x_terms
            .iter()
            .enumerate()
            .filter(|(j, _)| !m.x_omitted.get(*j).copied().unwrap_or(false))
            .map(|(_, t)| t)
            .collect();
        let active_has_cons = m.has_intercept
            && !m.x_omitted.get(m.x_terms.len()).copied().unwrap_or(false);
        let aux_v: Vec<f64> = m.aux_b_indices.iter().map(|&bi| m.b[bi]).collect();
        let dist = m.surv_dist.unwrap_or(crate::me::MeSurvDist::Weibull);
        let (gh_z, gh_w) = crate::erm::gauss_hermite_prob(15);
        let n_grid = 100usize;
        let ts: Vec<f64> = (0..n_grid)
            .map(|i| t_min.max(1e-4) + (t_max - t_min.max(1e-4)) * (i as f64) / ((n_grid - 1) as f64))
            .collect();
        let mut series = Vec::new();
        for (idx, pairs) in at_list.iter().enumerate() {
            let mut r_use = mean_row.clone();
            let mut lbl_parts = Vec::new();
            for (vn, vv) in pairs {
                let col = ds.column_index(vn)?;
                r_use[col] = Cell::Number(*vv);
                lbl_parts.push(format!("{vn}={vv}"));
            }
            let mut xb = 0.0;
            for (k, t) in active_terms.iter().enumerate() {
                xb += t.eval(&r_use).unwrap_or(0.0) * m.b[k];
            }
            if active_has_cons {
                xb += m.b[active_terms.len()];
            }
            if let Some(oc) = m.offset_col {
                if let Some(ov) = r_use[oc].as_number() {
                    xb += if m.offset_is_log { ov.max(1e-30).ln() } else { ov };
                }
            }
            let sd_re = eval_me_row_re_var(&m, &r_use, &m.b).max(0.0).sqrt();
            let ys: Vec<f64> = ts
                .iter()
                .map(|&t| {
                    if is_hazard {
                        surv_marg_hazard(dist, m.surv_aft, t, xb, sd_re, &aux_v, &gh_z, &gh_w)
                    } else {
                        surv_marg_surv(dist, m.surv_aft, t, xb, sd_re, &aux_v, &gh_z, &gh_w)
                    }
                })
                .collect();
            series.push(crate::graphics::Series {
                label: if lbl_parts.is_empty() {
                    format!("at{}", idx + 1)
                } else {
                    lbl_parts.join(" ")
                },
                kind: crate::graphics::PlotKind::Line,
                xs: ts.clone(),
                ys,
            });
        }
        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some(if is_hazard { "Hazard" } else { "Survival" }.to_string());
        }
        let x_lbl = gopts.xtitle.clone().unwrap_or_else(|| "analysis time".to_string());
        let svg = crate::graphics::render_twoway_svg(&series, &x_lbl, &gopts)?;
        self.maybe_save_svg(&svg, saving)?;
        self.store_rendered_graph(svg, opts_str)?;
        if !quiet {
            println!("(stcurve graph rendered)");
        }
        Ok(())
    }
}

fn build_me_r_table(model: &MeFittedModel) -> crate::matrix::StataMatrix {
    let k = model.b.len();
    let alpha = (100.0 - model.level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let use_t_global = model.df_method.is_some() && !model.show_eform;
    let mut rt_data = vec![0.0; 9 * k];
    for j in 0..k {
        let bj = model.b[j];
        let v_src = if j < model.k_f {
            model.v_kr.as_ref().unwrap_or(&model.vcov)
        } else {
            &model.vcov
        };
        let sej = v_src
            .get(j)
            .and_then(|r| r.get(j))
            .copied()
            .unwrap_or(0.0)
            .max(0.0)
            .sqrt();
        let is_fe = j < model.k_f;
        let (stat, pval, crit, dfv) = if is_fe && use_t_global {
            let df = model
                .df_vec
                .as_ref()
                .and_then(|v| v.get(j).copied())
                .unwrap_or(100.0);
            let t = if sej > 0.0 { bj / sej } else { f64::NAN };
            let p = if t.is_finite() {
                t_two_sided_p(t.abs(), df)
            } else {
                f64::NAN
            };
            (t, p, t_inv_two_sided(alpha, df), df)
        } else {
            let z = if sej > 0.0 { bj / sej } else { f64::NAN };
            let p = if z.is_finite() {
                2.0 * (1.0 - normal_cdf(z.abs()))
            } else {
                f64::NAN
            };
            (z, p, z_crit, f64::NAN)
        };
        let (b_o, se_o, ll_o, ul_o, ef_flag) = if is_fe && model.show_eform {
            let eb = bj.exp();
            (eb, eb * sej, (bj - crit * sej).exp(), (bj + crit * sej).exp(), 1.0)
        } else {
            (bj, sej, bj - crit * sej, bj + crit * sej, 0.0)
        };
        rt_data[j] = b_o;
        rt_data[k + j] = se_o;
        rt_data[2 * k + j] = stat;
        rt_data[3 * k + j] = pval;
        rt_data[4 * k + j] = ll_o;
        rt_data[5 * k + j] = ul_o;
        rt_data[6 * k + j] = dfv;
        rt_data[7 * k + j] = crit;
        rt_data[8 * k + j] = ef_flag;
    }
    crate::matrix::StataMatrix {
        rows: 9,
        cols: k,
        data: rt_data,
        row_names: vec![
            "b",
            "se",
            if use_t_global { "t" } else { "z" },
            "pvalue",
            "ll",
            "ul",
            "df",
            "crit",
            "eform",
        ]
        .into_iter()
        .map(String::from)
        .collect(),
        col_names: model.b_names.clone(),
        row_eqs: vec![String::new(); 9],
        col_eqs: model.b_eqs.clone(),
    }
}

fn eval_me_row_re_var(m: &MeFittedModel, row_buf: &[Cell], params: &[f64]) -> f64 {
    let mut v_re = 0.0;
    for (eq_idx, blk) in m.re_covs.iter().enumerate() {
        if blk.is_r_factor {
            if let Some(&bi) = blk.b_indices.first() {
                v_re += (2.0 * params[bi]).exp();
            }
            continue;
        }
        let q = blk.cov_mat.len();
        if q == 0 {
            continue;
        }
        let mut zv: Vec<f64> = m
            .re_terms
            .get(eq_idx)
            .map(|ts| ts.iter().map(|t| t.eval(row_buf).unwrap_or(0.0)).collect())
            .unwrap_or_default();
        let has_cons = m
            .re_term_names
            .get(eq_idx)
            .and_then(|ns| ns.last())
            .map(|s| s.as_str())
            == Some("_cons");
        if has_cons {
            zv.push(1.0);
        }
        let mut g = vec![vec![0.0; q]; q];
        match blk.cov_type {
            crate::me::ReCovType::Identity => {
                if let Some(&bi) = blk.b_indices.first() {
                    let s2 = (2.0 * params[bi]).exp();
                    for d in 0..q {
                        g[d][d] = s2;
                    }
                }
            }
            crate::me::ReCovType::Independent => {
                for d in 0..q.min(blk.b_indices.len()) {
                    g[d][d] = (2.0 * params[blk.b_indices[d]]).exp();
                }
            }
            crate::me::ReCovType::Exchangeable => {
                if blk.b_indices.len() >= 2 {
                    let s2 = (2.0 * params[blk.b_indices[0]]).exp();
                    let rho = params[blk.b_indices[1]].tanh();
                    for a in 0..q {
                        for b in 0..q {
                            g[a][b] = if a == b { s2 } else { s2 * rho };
                        }
                    }
                }
            }
            crate::me::ReCovType::Unstructured => {
                let sds: Vec<f64> = (0..q)
                    .map(|d| blk.b_indices.get(d).map(|&bi| params[bi].exp()).unwrap_or(0.0))
                    .collect();
                for d in 0..q {
                    g[d][d] = sds[d] * sds[d];
                }
                let mut k = q;
                for a in 0..q {
                    for b in (a + 1)..q {
                        if let Some(&bi) = blk.b_indices.get(k) {
                            let cv = sds[a] * sds[b] * params[bi].tanh();
                            g[a][b] = cv;
                            g[b][a] = cv;
                        }
                        k += 1;
                    }
                }
            }
            _ => {
                for a in 0..q {
                    for b in 0..q {
                        g[a][b] = blk.cov_mat[a][b];
                    }
                }
            }
        }
        for a in 0..zv.len().min(q) {
            for b in 0..zv.len().min(q) {
                v_re += zv[a] * g[a][b] * zv[b];
            }
        }
    }
    v_re.max(0.0)
}

fn parse_stata_numlist_simple(s: &str) -> Result<Vec<f64>, String> {
    let t = s.trim();
    // Handle `start(step)end`
    if let Some(open) = t.find('(') {
        if let Some(close) = t[open + 1..].find(')') {
            let start: f64 = t[..open]
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid numlist '{s}'")))?;
            let step: f64 = t[open + 1..open + 1 + close]
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid numlist '{s}'")))?;
            let end: f64 = t[open + 1 + close + 1..]
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid numlist '{s}'")))?;
            if step <= 0.0 {
                return Err(rc_err(198, "numlist step must be positive"));
            }
            let mut out = Vec::new();
            let mut v = start;
            while v <= end + 1e-9 * step {
                out.push(v);
                v += step;
            }
            return Ok(out);
        }
    }
    t.split_whitespace()
        .map(|tok| tok.parse::<f64>().map_err(|_| rc_err(198, format!("invalid numlist '{tok}'"))))
        .collect()
}
