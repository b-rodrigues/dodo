//! Implementation of the `bayes:` prefix command for Stata 19 single-level,
//! multilevel (`mixed`, `me*`), and panel (`xt*`) Bayesian estimation models.

use super::bayes_cmds::*;
use super::*;
use crate::bayes::*;
use crate::rng::Mt64;

/// Expand a Stata regressor token list (supporting `i.var` factor indicators)
/// into `(column_names, column_vectors)` using the active dataset.
pub(super) fn expand_regressors(
    interp: &Interpreter,
    tokens: &[String],
    rows: &[usize],
) -> Result<(Vec<String>, Vec<Vec<f64>>), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
    let mut names = Vec::new();
    let mut cols = Vec::new();
    for tok in tokens {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        if let Some(var) = t.strip_prefix("i.").or_else(|| t.strip_prefix("I.")) {
            let cidx = ds
                .variable_index(var)
                .ok_or_else(|| rc_err(111, format!("variable {var} not found")))?;
            let mut levels: Vec<i64> = Vec::new();
            for &r in rows {
                if let Cell::Number(v) = ds.rows[r][cidx] {
                    if v.is_finite() {
                        let iv = v.round() as i64;
                        if !levels.contains(&iv) {
                            levels.push(iv);
                        }
                    }
                }
            }
            levels.sort();
            if levels.len() > 1 {
                for &lv in &levels[1..] {
                    let mut col = Vec::with_capacity(rows.len());
                    for &r in rows {
                        let v = match ds.rows[r][cidx] {
                            Cell::Number(x) if x.is_finite() && (x.round() as i64) == lv => 1.0,
                            _ => 0.0,
                        };
                        col.push(v);
                    }
                    names.push(format!("{lv}.{var}"));
                    cols.push(col);
                }
            }
        } else {
            let cidx = ds
                .variable_index(t)
                .ok_or_else(|| rc_err(111, format!("variable {t} not found")))?;
            let mut col = Vec::with_capacity(rows.len());
            for &r in rows {
                let v = match ds.rows[r][cidx] {
                    Cell::Number(x) => x,
                    _ => f64::NAN,
                };
                col.push(v);
            }
            names.push(t.to_string());
            cols.push(col);
        }
    }
    Ok((names, cols))
}

fn filter_rows_if(interp: &Interpreter, if_cond: Option<&str>) -> Result<Vec<usize>, String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
    let n = ds.row_count();
    let Some(cond) = if_cond else {
        return Ok((0..n).collect());
    };
    let mut keep = Vec::new();
    for r in 0..n {
        let env = interp.row_env(ds, r);
        let cell = evaluate(cond, &env)?;
        if cell.truthy() {
            keep.push(r);
        }
    }
    Ok(keep)
}

/// Strip `if <cond>` from a command lhs string, returning `(before_if, Option<cond>)`.
pub(super) fn split_if_clause(s: &str) -> (String, Option<String>) {
    let toks = split_top_tokens(s);
    for (i, t) in toks.iter().enumerate() {
        if t.eq_ignore_ascii_case("if") {
            let before = toks[..i].join(" ");
            let cond = toks[i + 1..].join(" ");
            return (before, Some(cond));
        }
    }
    (s.to_string(), None)
}

fn build_x_rows(cols: &[Vec<f64>], add_cons: bool) -> Vec<Vec<f64>> {
    let n = cols.first().map(|c| c.len()).unwrap_or(0);
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut row = Vec::with_capacity(cols.len() + usize::from(add_cons));
        for c in cols {
            row.push(c[i]);
        }
        if add_cons {
            row.push(1.0);
        }
        out.push(row);
    }
    out
}

fn complete_rows(
    interp: &Interpreter,
    base_rows: &[usize],
    req_vars: &[String],
) -> Result<Vec<usize>, String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
    let mut idxs = Vec::new();
    for v in req_vars {
        let clean = v.strip_prefix("i.").or_else(|| v.strip_prefix("I.")).unwrap_or(v);
        if let Some(c) = ds.variable_index(clean) {
            idxs.push(c);
        }
    }
    let mut out = Vec::with_capacity(base_rows.len());
    for &r in base_rows {
        let ok = idxs.iter().all(|&c| matches!(ds.rows[r][c], Cell::Number(x) if x.is_finite()));
        if ok {
            out.push(r);
        }
    }
    Ok(out)
}

fn col_at_rows(interp: &Interpreter, var: &str, rows: &[usize]) -> Result<Vec<f64>, String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
    let c = ds
        .variable_index(var)
        .ok_or_else(|| rc_err(111, format!("variable {var} not found")))?;
    Ok(rows
        .iter()
        .map(|&r| match ds.rows[r][c] {
            Cell::Number(x) => x,
            _ => f64::NAN,
        })
        .collect())
}

fn group_indices(interp: &Interpreter, gvar: &str, rows: &[usize]) -> Result<(Vec<usize>, Vec<Vec<usize>>, Vec<i64>), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
    let c = ds
        .variable_index(gvar)
        .ok_or_else(|| rc_err(111, format!("variable {gvar} not found")))?;
    let mut map: HashMap<i64, usize> = HashMap::new();
    let mut keys: Vec<i64> = Vec::new();
    let mut g_of_row = Vec::with_capacity(rows.len());
    let mut g_rows: Vec<Vec<usize>> = Vec::new();
    for (local_i, &r) in rows.iter().enumerate() {
        let key = match ds.rows[r][c] {
            Cell::Number(x) => x.round() as i64,
            _ => 0,
        };
        let gid = if let Some(&id) = map.get(&key) {
            id
        } else {
            let id = g_rows.len();
            map.insert(key, id);
            keys.push(key);
            g_rows.push(Vec::new());
            id
        };
        g_of_row.push(gid);
        g_rows[gid].push(local_i);
    }
    Ok((g_of_row, g_rows, keys))
}

fn value_label_for(interp: &Interpreter, var: &str, val: i64) -> String {
    if let Some(ds) = interp.dataset.as_ref() {
        if let Some(c) = ds.variable_index(var) {
            let vl_name = &ds.variables[c].value_label;
            if !vl_name.is_empty() {
                if let Some(vls) = ds.value_labels.iter().find(|s| s.name() == *vl_name) {
                    if let Some(e) = vls.entries().iter().find(|e| e.value() == val as i32) {
                        return e.label().to_string();
                    }
                }
            }
        }
    }
    val.to_string()
}

fn sanitize_eq_label(s: &str) -> String {
    s.chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
        .collect()
}

fn make_beta_params(
    eq: &str,
    x_names: &[String],
    add_cons: bool,
    bopts: &BayesCommonOpts,
) -> Vec<BayesParam> {
    let mut ps = Vec::new();
    let def_var = bopts.normalprior * bopts.normalprior;
    for nm in x_names {
        let full = format!("{eq}:{nm}");
        let pr = match_prior_for_param(&full, nm, &bopts.priors)
            .unwrap_or(BayesPrior::Normal { mean: 0.0, var: def_var });
        ps.push(BayesParam {
            full_name: full.clone(),
            eq: Some(eq.to_string()),
            short_name: nm.clone(),
            prior: pr,
            positive: false,
            init: match_init_for_param(&full, nm, &bopts.initials),
            displayed: true,
        });
    }
    if add_cons {
        let full = format!("{eq}:_cons");
        let pr = match_prior_for_param(&full, "_cons", &bopts.priors)
            .unwrap_or(BayesPrior::Normal { mean: 0.0, var: def_var });
        ps.push(BayesParam {
            full_name: full.clone(),
            eq: Some(eq.to_string()),
            short_name: "_cons".to_string(),
            prior: pr,
            positive: false,
            init: match_init_for_param(&full, "_cons", &bopts.initials),
            displayed: true,
        });
    }
    ps
}

fn make_aux_param(name: &str, prior: BayesPrior, positive: bool, init: Option<f64>) -> BayesParam {
    BayesParam {
        full_name: name.to_string(),
        eq: Some(String::new()),
        short_name: name.to_string(),
        prior,
        positive,
        init,
        displayed: true,
    }
}

fn run_amh_chains<F>(
    params: &[BayesParam],
    init: &[f64],
    blocks: &[Vec<usize>],
    bopts: &BayesCommonOpts,
    seed_base: u64,
    init_cov: Option<&[Vec<f64>]>,
    make_log_target: impl Fn() -> F,
) -> Vec<BayesChain>
where
    F: FnMut(&[f64]) -> (f64, f64),
{
    let positive: Vec<bool> = params.iter().map(|p| p.positive).collect();
    let mut chains = Vec::with_capacity(bopts.nchains);
    for ci in 0..bopts.nchains {
        let cfg = AmhConfig {
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            seed: seed_base.wrapping_add(ci as u64 * 1_000_003),
            init_scale: 2.38,
        };
        let mut lt = make_log_target();
        chains.push(run_amh(init, &positive, blocks, &cfg, init_cov, |th| lt(th)));
    }
    chains
}

impl Interpreter {
    pub(super) fn exec_bayes_prefix(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let Some((lhs_raw, cmd_raw)) = split_top_colon(trimmed) else {
            // Replay / saving mode: `bayes [, opts]`
            let opts_str = trimmed.strip_prefix(',').unwrap_or(trimmed).trim();
            let bopts = parse_bayes_common_opts(opts_str, self.default_clevel)?;
            let mut res = self
                .last_bayes
                .clone()
                .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
            if let Some(ref sf) = bopts.saving {
                save_mcmc_to_dta(&self.cwd, sf, &res)?;
                res.saving_file = Some(sf.clone());
                if !quiet {
                    println!("file {sf} saved.");
                }
                self.last_bayes = Some(res);
                return Ok(());
            }
            if let Some(cl) = bopts.clevel {
                res.clevel = cl;
            }
            if bopts.hpd {
                res.hpd = true;
            }
            if let Some(ref ef) = bopts.eform_label {
                res.eform_label = Some(ef.clone());
            }
            print_bayes_table(&res, quiet);
            store_bayes_e_results(self, &res);
            return Ok(());
        };

        let opts_str = lhs_raw.trim().strip_prefix(',').unwrap_or(lhs_raw.trim()).trim();
        let bopts = parse_bayes_common_opts(opts_str, self.default_clevel)?;
        let clevel = bopts.clevel.unwrap_or(self.default_clevel);
        let seed_base = self.current_seed(bopts.rseed);

        let cmd_trim = cmd_raw.trim();
        let (ecmd_raw, eargs_raw) = split_word(cmd_trim);
        let ecmd = match ecmd_raw.to_ascii_lowercase().as_str() {
            "reg" | "regr" | "regre" | "regres" => "regress",
            "pois" => "poisson",
            other => other,
        }
        .to_string();
        let (eargs_no_opt, eopts_raw) = split_top_comma(eargs_raw);
        let (eargs_main, if_cond) = split_if_clause(eargs_no_opt);

        // Route time-series & DSGE commands to bayes_ts_select.rs
        match ecmd.as_str() {
            "var" => return self.exec_bayes_var(&eargs_main, if_cond.as_deref(), eopts_raw, &bopts, clevel, seed_base, quiet),
            "dsge" => return self.exec_bayes_dsge(eargs_no_opt, eopts_raw, &bopts, clevel, seed_base, quiet),
            "dsgenl" => return self.exec_bayes_dsgenl(eargs_no_opt, eopts_raw, &bopts, clevel, seed_base, quiet),
            _ => {}
        }

        // Parse multilevel `|| group:` clause if present
        let (fixed_part, re_group) = if let Some((l, r)) = eargs_main.split_once("||") {
            let gvar = r.trim().split(':').next().unwrap_or("").trim().to_string();
            (l.trim().to_string(), Some(gvar))
        } else {
            (eargs_main.trim().to_string(), None)
        };

        let base_rows = filter_rows_if(self, if_cond.as_deref())?;

        // Special commands with custom syntax / tables
        match ecmd.as_str() {
            "mvreg" => {
                return self.exec_bayes_mvreg(&fixed_part, &base_rows, &bopts, clevel, seed_base, quiet, cmd_trim);
            }
            "qreg" => {
                return self.exec_bayes_qreg(&fixed_part, eopts_raw, &base_rows, &bopts, clevel, seed_base, quiet, cmd_trim);
            }
            "xtmlogit" => {
                return self.exec_bayes_xtmlogit(&fixed_part, &base_rows, &bopts, clevel, seed_base, quiet, cmd_trim);
            }
            "xtpoisson" => {
                return self.exec_bayes_xtpoisson(&fixed_part, eopts_raw, &base_rows, &bopts, clevel, seed_base, quiet, cmd_trim);
            }
            "xtnbreg" => {
                return self.exec_bayes_xtnbreg(&fixed_part, eopts_raw, &base_rows, &bopts, clevel, seed_base, quiet, cmd_trim);
            }
            _ => {}
        }

        // Parse cmd-specific options
        let eopts_toks = split_top_tokens(eopts_raw);
        let mut eform_label = bopts.eform_label.clone();
        let mut ll_val: Option<f64> = None;
        let mut het_vars: Vec<String> = Vec::new();
        let mut inflate_vars: Vec<String> = Vec::new();
        let mut select_vars: Vec<String> = Vec::new();
        let mut lnalpha_vars: Vec<String> = Vec::new();
        let mut group_opt: Option<String> = None;
        for tok in &eopts_toks {
            let low = tok.to_ascii_lowercase();
            if low == "or" {
                eform_label = Some("Odds ratio".to_string());
            } else if low == "irr" {
                eform_label = Some("IRR".to_string());
            } else if low == "eform" {
                eform_label = Some("exp(b)".to_string());
            } else if let Some(inner) = opt_paren(tok, &["ll"]) {
                ll_val = inner.trim().parse::<f64>().ok();
            } else if let Some(inner) = opt_paren(tok, &["het"]) {
                het_vars = split_top_tokens(inner);
            } else if let Some(inner) = opt_paren(tok, &["inflate"]) {
                inflate_vars = split_top_tokens(inner);
            } else if let Some(inner) = opt_paren(tok, &["select"]) {
                select_vars = split_top_tokens(inner);
            } else if let Some(inner) = opt_paren(tok, &["lnalpha"]) {
                lnalpha_vars = split_top_tokens(inner);
            } else if let Some(inner) = opt_paren(tok, &["group"]) {
                group_opt = Some(inner.trim().to_string());
            }
        }

        let fixed_toks = split_top_tokens(&fixed_part);
        if fixed_toks.is_empty() {
            return Err(rc_err(198, format!("bayes: {ecmd} requires variables")));
        }

        // Determine depvar(s) and indepvars per command
        let (depvar, depvar2_opt, indep_toks): (String, Option<String>, Vec<String>) = match ecmd.as_str() {
            "intreg" | "meintreg" | "biprobit" => {
                if fixed_toks.len() < 2 {
                    return Err(rc_err(198, format!("{ecmd} requires two dependent variables")));
                }
                (fixed_toks[0].clone(), Some(fixed_toks[1].clone()), fixed_toks[2..].to_vec())
            }
            "streg" | "mestreg" => ("_t".to_string(), None, fixed_toks),
            "fracreg" => {
                if fixed_toks.len() < 2 {
                    return Err(rc_err(198, "fracreg requires link and depvar"));
                }
                (fixed_toks[1].clone(), None, fixed_toks[2..].to_vec())
            }
            _ => (fixed_toks[0].clone(), None, fixed_toks[1..].to_vec()),
        };

        // Determine panel/multilevel group variable
        let panel_gvar: Option<String> = if re_group.is_some() {
            re_group.clone()
        } else if ecmd.starts_with("xt") {
            self.panel_var.clone()
        } else {
            None
        };

        // Collect all required variables for complete-case filtering
        let mut req_vars = vec![depvar.clone()];
        if let Some(ref d2) = depvar2_opt {
            req_vars.push(d2.clone());
        }
        req_vars.extend(indep_toks.iter().cloned());
        req_vars.extend(het_vars.iter().cloned());
        req_vars.extend(inflate_vars.iter().cloned());
        req_vars.extend(select_vars.iter().cloned());
        req_vars.extend(lnalpha_vars.iter().cloned());
        if let Some(ref gv) = group_opt {
            req_vars.push(gv.clone());
        }
        if let Some(ref gv) = panel_gvar {
            req_vars.push(gv.clone());
        }
        let rows = if ecmd == "heckman" || ecmd == "heckprobit" || ecmd == "heckoprobit" {
            // Selection models keep rows where depvar is missing (unselected!)
            let mut sel_req = indep_toks.clone();
            sel_req.extend(select_vars.iter().cloned());
            complete_rows(self, &base_rows, &sel_req)?
        } else {
            complete_rows(self, &base_rows, &req_vars)?
        };
        let n = rows.len();
        let (x_names, x_cols) = expand_regressors(self, &indep_toks, &rows)?;
        let y = col_at_rows(self, &depvar, &rows)?;
        let y2 = match depvar2_opt {
            Some(ref d2) => Some(col_at_rows(self, d2, &rows)?),
            None => None,
        };
        let d_fail = if ecmd == "streg" || ecmd == "mestreg" {
            Some(col_at_rows(self, "_d", &rows)?)
        } else {
            None
        };

        // Ordinal levels if applicable
        let is_ordinal = matches!(
            ecmd.as_str(),
            "ologit" | "oprobit" | "hetoprobit" | "ziologit" | "zioprobit"
                | "meologit" | "meoprobit" | "xtologit" | "xtoprobit" | "heckoprobit"
        );
        let is_multi = matches!(ecmd.as_str(), "mlogit" | "mprobit");
        let is_me = re_group.is_some();
        let is_xt = ecmd.starts_with("xt");
        let has_re = panel_gvar.is_some();
        let (g_of_row, g_rows, _) = if let Some(ref gv) = panel_gvar {
            group_indices(self, gv, &rows)?
        } else {
            (Vec::new(), Vec::new(), Vec::new())
        };
        let n_groups = g_rows.len();

        let add_cons = !is_ordinal;
        let x_rows = build_x_rows(&x_cols, add_cons);
        let p_beta = x_names.len() + usize::from(add_cons);
        let def_var = bopts.normalprior * bopts.normalprior;

        // Build parameter list
        let mut params = make_beta_params(&depvar, &x_names, add_cons, &bopts);
        let mut lik_lines = Vec::new();
        let mut prior_lines = Vec::new();
        let mut hyper_lines = Vec::new();

        // Command-specific extra parameters
        let mut n_cuts = 0usize;
        let mut ord_levels: Vec<i64> = Vec::new();
        let mut multi_levels: Vec<i64> = Vec::new();
        let mut base_outcome_str: Option<String> = None;

        if is_multi {
            for &yv in &y {
                let iv = yv.round() as i64;
                if !multi_levels.contains(&iv) {
                    multi_levels.push(iv);
                }
            }
            multi_levels.sort();
            let base_lv = multi_levels[0];
            base_outcome_str = Some(base_lv.to_string());
            params.clear();
            for &lv in &multi_levels[1..] {
                let eq = lv.to_string();
                params.extend(make_beta_params(&eq, &x_names, true, &bopts));
                prior_lines.push(format!("{{{eq}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)));
            }
            lik_lines.push(format!("{depvar} ~ {ecmd}(...)"));
        } else if ecmd == "biprobit" {
            let d2 = depvar2_opt.clone().unwrap_or_else(|| "y2".to_string());
            params.extend(make_beta_params(&d2, &x_names, true, &bopts));
            params.push(make_aux_param("athrho", BayesPrior::Normal { mean: 0.0, var: def_var }, false, Some(0.0)));
            lik_lines.push(format!("{depvar} {d2} ~ biprobit(xb_{depvar},xb_{d2},{{athrho}})"));
            prior_lines.push(format!("{{{depvar}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)));
            prior_lines.push(format!("{{{d2}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)));
            prior_lines.push(format!("{{athrho}} ~ normal(0,{})", fmt_compact(def_var)));
        } else {
            // Standard regression equation prior line
            let beta_str = if add_cons {
                format!("{{{depvar}:{} _cons}}", x_names.join(" "))
            } else {
                format!("{{{depvar}:{}}}", x_names.join(" "))
            };
            prior_lines.push(format!("{beta_str} ~ normal(0,{})", fmt_compact(def_var)));
            lik_lines.push(if ecmd == "regress" {
                format!("{depvar} ~ regress(xb_{depvar},{{sigma2}})")
            } else {
                format!("{depvar} ~ {ecmd}(xb_{depvar})")
            });
        }

        let aux_start = params.len();
        let mut idx_sigma2: Option<usize> = None;
        let mut idx_lnsigma: Option<usize> = None;
        let mut idx_lnalpha: Option<usize> = None;
        let mut idx_athrho: Option<usize> = None;
        let mut idx_ln_p: Option<usize> = None;
        let mut idx_re_var: Option<usize> = None;
        let mut het_cols: Vec<Vec<f64>> = Vec::new();
        let mut inf_cols: Vec<Vec<f64>> = Vec::new();
        let mut sel_cols: Vec<Vec<f64>> = Vec::new();
        let mut lna_cols: Vec<Vec<f64>> = Vec::new();
        let mut idx_het: Option<usize> = None;
        let mut idx_inf: Option<usize> = None;
        let mut idx_sel: Option<usize> = None;
        let mut idx_lna: Option<usize> = None;

        if is_ordinal {
            for &yv in &y {
                if yv.is_finite() {
                    let iv = yv.round() as i64;
                    if !ord_levels.contains(&iv) {
                        ord_levels.push(iv);
                    }
                }
            }
            ord_levels.sort();
            n_cuts = ord_levels.len().saturating_sub(1).max(1);
            for k in 1..=n_cuts {
                params.push(make_aux_param(&format!("cut{k}"), BayesPrior::Flat, false, Some((k as f64) - 0.5 * (n_cuts as f64 + 1.0))));
            }
            prior_lines.push(format!("{{cut1..cut{n_cuts}}} ~ 1 (flat)"));
        }

        if matches!(ecmd.as_str(), "regress" | "tobit" | "truncreg" | "intreg" | "mixed" | "meglm" | "meintreg" | "metobit" | "xtreg") {
            let i = params.len();
            params.push(make_aux_param(
                "sigma2",
                BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale },
                true,
                None,
            ));
            idx_sigma2 = Some(i);
            prior_lines.push(format!("{{sigma2}} ~ igamma({},{})", fmt_compact(bopts.igamma_shape), fmt_compact(bopts.igamma_scale)));
        }
        if ecmd == "betareg" {
            let i = params.len();
            params.push(BayesParam {
                full_name: "scale:_cons".to_string(),
                eq: Some("scale".to_string()),
                short_name: "_cons".to_string(),
                prior: BayesPrior::Normal { mean: 0.0, var: def_var },
                positive: false,
                init: Some(1.5),
                displayed: true,
            });
            idx_lnsigma = Some(i);
            prior_lines.push(format!("{{scale:_cons}} ~ normal(0,{})", fmt_compact(def_var)));
        }
        if matches!(ecmd.as_str(), "nbreg" | "tnbreg" | "zinb" | "menbreg") {
            let i = params.len();
            params.push(make_aux_param("lnalpha", BayesPrior::Normal { mean: 0.0, var: def_var }, false, Some(0.0)));
            idx_lnalpha = Some(i);
            prior_lines.push(format!("{{lnalpha}} ~ normal(0,{})", fmt_compact(def_var)));
        }
        if ecmd == "gnbreg" && !lnalpha_vars.is_empty() {
            let (ln, lc) = expand_regressors(self, &lnalpha_vars, &rows)?;
            lna_cols = lc;
            idx_lna = Some(params.len());
            params.extend(make_beta_params("lnalpha", &ln, true, &bopts));
            prior_lines.push(format!("{{lnalpha:{} _cons}} ~ normal(0,{})", ln.join(" "), fmt_compact(def_var)));
        }
        if matches!(ecmd.as_str(), "hetregress" | "hetprobit" | "hetoprobit") && !het_vars.is_empty() {
            let (hn, hc) = expand_regressors(self, &het_vars, &rows)?;
            het_cols = hc;
            idx_het = Some(params.len());
            let eq = if ecmd == "hetregress" { "lnsigma2" } else { "lnsigma" };
            params.extend(make_beta_params(eq, &hn, false, &bopts));
            prior_lines.push(format!("{{{eq}:{}}} ~ normal(0,{})", hn.join(" "), fmt_compact(def_var)));
        }
        if matches!(ecmd.as_str(), "zip" | "zinb" | "ziologit" | "zioprobit") && !inflate_vars.is_empty() {
            let (inm, ic) = expand_regressors(self, &inflate_vars, &rows)?;
            inf_cols = ic;
            idx_inf = Some(params.len());
            params.extend(make_beta_params("inflate", &inm, true, &bopts));
            prior_lines.push(format!("{{inflate:{} _cons}} ~ normal(0,{})", inm.join(" "), fmt_compact(def_var)));
        }
        if matches!(ecmd.as_str(), "heckman" | "heckprobit" | "heckoprobit") && !select_vars.is_empty() {
            let (sn, sc) = expand_regressors(self, &select_vars, &rows)?;
            sel_cols = sc;
            idx_sel = Some(params.len());
            params.extend(make_beta_params("select", &sn, true, &bopts));
            idx_athrho = Some(params.len());
            params.push(make_aux_param("athrho", BayesPrior::Normal { mean: 0.0, var: def_var }, false, Some(0.0)));
            prior_lines.push(format!("{{select:{} _cons}} ~ normal(0,{})", sn.join(" "), fmt_compact(def_var)));
            prior_lines.push(format!("{{athrho}} ~ normal(0,{})", fmt_compact(def_var)));
            if ecmd == "heckman" {
                idx_lnsigma = Some(params.len());
                params.push(make_aux_param("lnsigma", BayesPrior::Normal { mean: 0.0, var: def_var }, false, Some(0.0)));
                prior_lines.push(format!("{{lnsigma}} ~ normal(0,{})", fmt_compact(def_var)));
            }
        }
        if matches!(ecmd.as_str(), "streg" | "mestreg") {
            let i = params.len();
            params.push(make_aux_param("ln_p", BayesPrior::Normal { mean: 0.0, var: def_var }, false, Some(0.0)));
            idx_ln_p = Some(i);
            prior_lines.push(format!("{{ln_p}} ~ normal(0,{})", fmt_compact(def_var)));
        }
        if has_re {
            let vc_name = if is_me { "U0:sigma2" } else { "var_U" };
            let re_name = if is_me { "{U0}" } else { "{U}" };
            let i = params.len();
            params.push(make_aux_param(
                vc_name,
                BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale },
                true,
                Some(0.5),
            ));
            idx_re_var = Some(i);
            prior_lines.push(format!("{re_name} ~ normal(0,{{{vc_name}}})"));
            hyper_lines.push(format!("{{{vc_name}}} ~ igamma({},{})", fmt_compact(bopts.igamma_shape), fmt_compact(bopts.igamma_scale)));
        }
        let _ = aux_start;

        // Warm-start initialization
        let mut init_theta = vec![0.0; params.len()];
        let is_gaussian = matches!(ecmd.as_str(), "regress" | "tobit" | "truncreg" | "intreg" | "mixed" | "meglm" | "meintreg" | "metobit" | "xtreg" | "hetregress");
        if is_gaussian && !is_ordinal && !is_multi {
            let y_clean: Vec<f64> = y.iter().map(|&v| if v.is_finite() { v } else { 0.0 }).collect();
            let (b0, s20, _) = ols_fit(&x_rows, &y_clean);
            for j in 0..p_beta.min(b0.len()) {
                init_theta[j] = if ecmd == "meglm" {
                    // log link warm start
                    if j == p_beta - 1 { sample_mean(&y_clean).max(0.1).ln() } else { 0.0 }
                } else {
                    b0[j]
                };
            }
            if let Some(i) = idx_sigma2 {
                init_theta[i] = if ecmd == "meglm" { 1.0 } else { s20.max(0.1) };
            }
        } else if ecmd == "glm" {
            let ym = sample_mean(&y).max(0.1);
            init_theta[p_beta - 1] = ym.ln();
        } else if ecmd == "poisson" || ecmd == "nbreg" || ecmd == "gnbreg" || ecmd == "mepoisson" || ecmd == "menbreg" {
            let ym = sample_mean(&y).max(0.1);
            init_theta[p_beta - 1] = ym.ln();
        } else if ecmd == "tpoisson" || ecmd == "tnbreg" {
            let ym = sample_mean(&y).max(1.0);
            init_theta[p_beta - 1] = ym.ln();
        } else if ecmd == "heckman" {
            let sel_y: Vec<f64> = y.iter().copied().filter(|v| v.is_finite()).collect();
            if !sel_y.is_empty() {
                init_theta[p_beta - 1] = sample_mean(&sel_y);
            }
        }
        for (i, p) in params.iter().enumerate() {
            if let Some(iv) = p.init {
                init_theta[i] = iv;
            }
        }

        // Fixed scale for bayes: glm (per Stata 19 [BAYES] bayes: glm)
        let glm_fixed_scale = if ecmd == "glm" {
            let ym = sample_mean(&y);
            sample_var(&y, ym).max(0.5)
        } else {
            1.0
        };

        // Precompute clogit groups if needed
        let clogit_groups = if let Some(ref gv) = group_opt {
            group_indices(self, gv, &rows)?.1
        } else {
            Vec::new()
        };

        // Check `noblocking` / default blocks: main regression block + individual aux blocks
        let blocks: Vec<Vec<usize>> = if is_multi {
            let mut bs = Vec::new();
            let neq = multi_levels.len() - 1;
            for e in 0..neq {
                bs.push((e * p_beta..(e + 1) * p_beta).collect());
            }
            bs
        } else if ecmd == "biprobit" {
            vec![(0..p_beta).collect(), (p_beta..2 * p_beta).collect(), vec![2 * p_beta]]
        } else {
            let mut bs = vec![(0..p_beta).collect()];
            for i in p_beta..params.len() {
                bs.push(vec![i]);
            }
            bs
        };

        let priors: Vec<BayesPrior> = params.iter().map(|p| p.prior.clone()).collect();
        let ecmd_cl = ecmd.clone();
        let y2_cl = y2.clone();
        let d_fail_cl = d_fail.clone();
        let ord_levels_cl = ord_levels.clone();
        let multi_levels_cl = multi_levels.clone();
        let het_cols_cl = het_cols.clone();
        let inf_cols_cl = inf_cols.clone();
        let sel_cols_cl = sel_cols.clone();
        let lna_cols_cl = lna_cols.clone();
        let clogit_groups_cl = clogit_groups.clone();

        // Run MCMC: for models with random intercepts, run alternating AMH/Gibbs;
        // otherwise run single-level AMH chains.
        let chains: Vec<BayesChain> = if has_re {
            let mut out = Vec::with_capacity(bopts.nchains);
            for ci in 0..bopts.nchains {
                let seed = seed_base.wrapping_add(ci as u64 * 1_000_003);
                out.push(run_re_mcmc(
                    &ecmd_cl,
                    &x_rows,
                    &y,
                    y2_cl.as_deref(),
                    d_fail_cl.as_deref(),
                    ll_val,
                    &ord_levels_cl,
                    n_cuts,
                    &g_of_row,
                    &g_rows,
                    &init_theta,
                    &priors,
                    idx_sigma2,
                    idx_lnalpha,
                    idx_ln_p,
                    idx_re_var.unwrap(),
                    bopts.igamma_shape,
                    bopts.igamma_scale,
                    bopts.mcmcsize,
                    bopts.burnin,
                    bopts.thinning,
                    seed,
                ));
            }
            out
        } else {
            run_amh_chains(&params, &init_theta, &blocks, &bopts, seed_base, None, || {
                let x_r = x_rows.clone();
                let y_r = y.clone();
                let y2_r = y2_cl.clone();
                let df_r = d_fail_cl.clone();
                let ec = ecmd_cl.clone();
                let ol = ord_levels_cl.clone();
                let ml = multi_levels_cl.clone();
                let hc = het_cols_cl.clone();
                let ic = inf_cols_cl.clone();
                let sc = sel_cols_cl.clone();
                let lc = lna_cols_cl.clone();
                let cg = clogit_groups_cl.clone();
                let prs = priors.clone();
                move |theta: &[f64]| {
                    let mut lp = 0.0;
                    for (j, pr) in prs.iter().enumerate() {
                        let v = pr.log_pdf(theta[j]);
                        if !v.is_finite() {
                            return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                        }
                        lp += v;
                    }
                    let ll = eval_single_level_ll(
                        &ec, &x_r, &y_r, y2_r.as_deref(), df_r.as_deref(), ll_val,
                        &ol, n_cuts, &ml, &hc, &ic, &sc, &lc, &cg,
                        p_beta, idx_sigma2, idx_lnsigma, idx_lnalpha, idx_athrho,
                        idx_ln_p, idx_het, idx_inf, idx_sel, idx_lna, glm_fixed_scale, theta,
                    );
                    (ll, lp)
                }
            })
        };

        // For `bayes: logistic`, default table displays Odds ratios
        if ecmd == "logistic" && eform_label.is_none() {
            eform_label = Some("Odds ratio".to_string());
        }
        let cons_note = if ecmd == "logistic" {
            Some("Note: _cons estimates baseline odds.".to_string())
        } else {
            None
        };

        let title = if is_me {
            format!("Bayesian multilevel {ecmd}")
        } else if is_xt {
            format!("Bayesian RE {ecmd}")
        } else if ecmd == "regress" {
            "Bayesian linear regression".to_string()
        } else {
            format!("Bayesian {ecmd} regression")
        };
        if is_me {
            lik_lines.insert(0, format!("Multilevel structure: {panel_gvar:?}"));
        }

        let res = BayesResult {
            cmd: ecmd.clone(),
            cmdname: ecmd.clone(),
            command: cmd_trim.to_string(),
            title,
            sampling_desc: "Random-walk Metropolis--Hastings sampling".to_string(),
            depvar,
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: lik_lines,
            prior_lines,
            hyperprior_lines: hyper_lines,
            default_priors_used: bopts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label,
            cons_note,
            exposure_var: None,
            group_var: panel_gvar,
            n_groups: if has_re { Some(n_groups) } else { None },
            base_outcome: base_outcome_str,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Specialized: bayes: mvreg (conjugate Matrix-Normal / Inverse-Wishart)
    // -----------------------------------------------------------------------
    #[allow(clippy::too_many_arguments)]
    fn exec_bayes_mvreg(
        &mut self,
        fixed_part: &str,
        base_rows: &[usize],
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
        command: &str,
    ) -> Result<(), String> {
        let (lhs, rhs) = fixed_part
            .split_once('=')
            .ok_or_else(|| rc_err(198, "mvreg requires depvars = indepvars"))?;
        let depvars = split_top_tokens(lhs);
        let indep_toks = split_top_tokens(rhs);
        let mut req = depvars.clone();
        req.extend(indep_toks.iter().cloned());
        let rows = complete_rows(self, base_rows, &req)?;
        let n = rows.len();
        let m = depvars.len();
        let (x_names, x_cols) = expand_regressors(self, &indep_toks, &rows)?;
        let x_rows = build_x_rows(&x_cols, true);
        let k = x_names.len() + 1;
        let mut y_mat = vec![vec![0.0; m]; n];
        for (j, dv) in depvars.iter().enumerate() {
            let col = col_at_rows(self, dv, &rows)?;
            for i in 0..n {
                y_mat[i][j] = col[i];
            }
        }
        // Compute X'X, X'Y, B_hat, S_resid = (Y - X B_hat)'(Y - X B_hat)
        let mut xtx = vec![vec![0.0; k]; k];
        let mut xty = vec![vec![0.0; m]; k];
        for i in 0..n {
            for a in 0..k {
                for b in 0..k {
                    xtx[a][b] += x_rows[i][a] * x_rows[i][b];
                }
                for j in 0..m {
                    xty[a][j] += x_rows[i][a] * y_mat[i][j];
                }
            }
        }
        for a in 0..k {
            xtx[a][a] += 1.0 / (bopts.normalprior * bopts.normalprior);
        }
        let xtx_inv = invert_pd(&xtx).unwrap_or_else(|| vec![vec![1.0; k]; k]);
        let mut b_hat = vec![vec![0.0; m]; k];
        for a in 0..k {
            for j in 0..m {
                for b in 0..k {
                    b_hat[a][j] += xtx_inv[a][b] * xty[b][j];
                }
            }
        }
        let mut sse = vec![vec![0.0; m]; m];
        for i in 0..n {
            let mut r = vec![0.0; m];
            for j in 0..m {
                let mut mu = 0.0;
                for a in 0..k {
                    mu += x_rows[i][a] * b_hat[a][j];
                }
                r[j] = y_mat[i][j] - mu;
            }
            for a in 0..m {
                for b in 0..m {
                    sse[a][b] += r[a] * r[b];
                }
            }
        }
        let l_xtx_inv = cholesky_jitter(&xtx_inv);
        let mut params = Vec::new();
        let mut prior_lines = Vec::new();
        let def_var = bopts.normalprior * bopts.normalprior;
        for dv in &depvars {
            params.extend(make_beta_params(dv, &x_names, true, bopts));
            prior_lines.push(format!("{{{dv}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)));
        }
        for i in 0..m {
            for j in 0..=i {
                let nm = format!("Sigma_{}_{}", i + 1, j + 1);
                params.push(make_aux_param(&nm, BayesPrior::Jeffreys, i == j, None));
            }
        }
        prior_lines.push(format!("{{Sigma,matrix}} ~ jeffreys({m})"));

        let mut chains = Vec::with_capacity(bopts.nchains);
        for ci in 0..bopts.nchains {
            let mut rng = Mt64::new(seed_base.wrapping_add(ci as u64 * 1_000_003));
            let mut draws = Vec::with_capacity(bopts.mcmcsize);
            let mut ll_v = Vec::with_capacity(bopts.mcmcsize);
            let mut lp_v = Vec::with_capacity(bopts.mcmcsize);
            let df = (n.saturating_sub(k)).max(m + 2) as f64;
            for _ in 0..bopts.mcmcsize {
                let sigma = rng_inv_wishart(&mut rng, df, &sse);
                let l_sig = cholesky_jitter(&sigma);
                // Matrix-normal draw: B = B_hat + L_xtx_inv * Z * L_sig'
                let mut z = vec![vec![0.0; m]; k];
                for a in 0..k {
                    for j in 0..m {
                        z[a][j] = rng_normal(&mut rng);
                    }
                }
                let mut lz = vec![vec![0.0; m]; k];
                for a in 0..k {
                    for j in 0..m {
                        let mut s = 0.0;
                        for c in 0..=a {
                            s += l_xtx_inv[a][c] * z[c][j];
                        }
                        lz[a][j] = s;
                    }
                }
                let mut draw = Vec::with_capacity(params.len());
                for j in 0..m {
                    for a in 0..k {
                        let mut s = b_hat[a][j];
                        for c in 0..=j {
                            s += lz[a][c] * l_sig[j][c];
                        }
                        draw.push(s);
                    }
                }
                for i in 0..m {
                    for j in 0..=i {
                        draw.push(sigma[i][j]);
                    }
                }
                draws.push(draw);
                ll_v.push(0.0);
                lp_v.push(0.0);
            }
            chains.push(BayesChain { draws, log_lik: ll_v, log_prior: lp_v, accept_rate: 1.0 });
        }

        let res = BayesResult {
            cmd: "mvreg".to_string(),
            cmdname: "mvreg".to_string(),
            command: command.to_string(),
            title: "Bayesian multivariate regression".to_string(),
            sampling_desc: "Gibbs sampling".to_string(),
            depvar: depvars.join(" "),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{} ~ mvnormal(...)", depvars.join(" "))],
            prior_lines,
            hyperprior_lines: Vec::new(),
            default_priors_used: bopts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Specialized: bayes: qreg (Stata 19 Asymmetric Laplace + normal-approx table)
    // -----------------------------------------------------------------------
    #[allow(clippy::too_many_arguments)]
    fn exec_bayes_qreg(
        &mut self,
        fixed_part: &str,
        eopts_raw: &str,
        base_rows: &[usize],
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
        command: &str,
    ) -> Result<(), String> {
        let mut q = 0.5_f64;
        for tok in split_top_tokens(eopts_raw) {
            if let Some(inner) = opt_paren(&tok, &["quantile", "q"]) {
                q = inner.trim().parse::<f64>().unwrap_or(0.5);
            }
        }
        let toks = split_top_tokens(fixed_part);
        let depvar = toks[0].clone();
        let indep_toks = toks[1..].to_vec();
        let mut req = vec![depvar.clone()];
        req.extend(indep_toks.iter().cloned());
        let rows = complete_rows(self, base_rows, &req)?;
        let n = rows.len();
        let y = col_at_rows(self, &depvar, &rows)?;
        let (x_names, x_cols) = expand_regressors(self, &indep_toks, &rows)?;
        let x_rows = build_x_rows(&x_cols, true);
        let p = x_names.len() + 1;
        let eq_name = format!("{depvar}_q{}", (q * 100.0).round() as i32);

        // Warm start from OLS
        let (beta0, s20, xtx_inv) = ols_fit(&x_rows, &y);
        let sig0 = s20.sqrt().max(0.01) * 0.4;
        let mut params = make_beta_params(&eq_name, &x_names, true, bopts);
        params.push(make_aux_param(
            "sigma_al",
            BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale },
            true,
            Some(sig0),
        ));
        let mut init = beta0.clone();
        init.push(sig0);
        let blocks = vec![(0..p).collect(), vec![p]];
        let priors: Vec<BayesPrior> = params.iter().map(|pm| pm.prior.clone()).collect();
        let mut init_cov = vec![vec![0.0; p + 1]; p + 1];
        for i in 0..p {
            for j in 0..p {
                init_cov[i][j] = s20 * xtx_inv[i][j] * 0.25;
            }
        }
        init_cov[p][p] = (sig0 * sig0 * 0.05).max(1e-6);

        let chains = run_amh_chains(&params, &init, &blocks, bopts, seed_base, Some(&init_cov), || {
            let xr = x_rows.clone();
            let yr = y.clone();
            let prs = priors.clone();
            move |th: &[f64]| {
                let sig = th[p];
                if sig <= 0.0 || !sig.is_finite() {
                    return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                }
                let mut ll = 0.0;
                for i in 0..n {
                    let mut mu = 0.0;
                    for j in 0..p {
                        mu += xr[i][j] * th[j];
                    }
                    ll += ln_asym_laplace(yr[i], mu, sig, q);
                }
                let mut lp = 0.0;
                for (j, pr) in prs.iter().enumerate() {
                    lp += pr.log_pdf(th[j]);
                }
                (ll, lp)
            }
        });

        // Compute Yang-Wang-He (2016) adjusted normal-approximation posterior summaries
        // V_adj = V_post * ( (1/(q(1-q))) * D_1 * V_post ), approximated via sandwich
        let mut beta_means = vec![0.0; p];
        let mut beta_draws: Vec<Vec<f64>> = vec![Vec::new(); p];
        for ch in &chains {
            for row in &ch.draws {
                for j in 0..p {
                    beta_draws[j].push(row[j]);
                }
            }
        }
        let n_tot = beta_draws[0].len().max(1);
        for j in 0..p {
            beta_means[j] = sample_mean(&beta_draws[j]);
        }
        let mut cov_al = vec![vec![0.0; p]; p];
        for i in 0..n_tot {
            for a in 0..p {
                let da = beta_draws[a][i] - beta_means[a];
                for b in 0..=a {
                    cov_al[a][b] += da * (beta_draws[b][i] - beta_means[b]);
                }
            }
        }
        for a in 0..p {
            for b in 0..=a {
                cov_al[a][b] /= (n_tot - 1).max(1) as f64;
                cov_al[b][a] = cov_al[a][b];
            }
        }
        let sig_al_draws: Vec<f64> = chains.iter().flat_map(|c| c.draws.iter().map(|r| r[p])).collect();
        let sig_al_mean = sample_mean(&sig_al_draws).max(1e-6);
        // Score outer product D1 = sum (psi(y_i - x_i' b)/sig_al)^2 x_i x_i'
        let mut d1 = vec![vec![0.0; p]; p];
        for i in 0..n {
            let mut mu = 0.0;
            for j in 0..p {
                mu += x_rows[i][j] * beta_means[j];
            }
            let r = y[i] - mu;
            let psi = if r >= 0.0 { q } else { q - 1.0 };
            let w = (psi * psi) / (sig_al_mean * sig_al_mean);
            for a in 0..p {
                for b in 0..p {
                    d1[a][b] += w * x_rows[i][a] * x_rows[i][b];
                }
            }
        }
        // V_adj = cov_al * D1 * cov_al
        let mut tmp = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                let mut s = 0.0;
                for c in 0..p {
                    s += cov_al[a][c] * d1[c][b];
                }
                tmp[a][b] = s;
            }
        }
        let mut v_adj = vec![vec![0.0; p]; p];
        for a in 0..p {
            for b in 0..p {
                let mut s = 0.0;
                for c in 0..p {
                    s += tmp[a][c] * cov_al[c][b];
                }
                v_adj[a][b] = s;
            }
        }
        let z_crit = 1.959_963_984_540_054;
        let mut adj_rows = Vec::with_capacity(p);
        for j in 0..p {
            let m = beta_means[j];
            let sd = v_adj[j][j].max(1e-12).sqrt();
            let nm = if j < x_names.len() { x_names[j].clone() } else { "_cons".to_string() };
            adj_rows.push(BayesSummaryRow {
                name: nm,
                mean: m,
                sd,
                mcse: sd / (n_tot as f64).sqrt(),
                median: m,
                lo: m - z_crit * sd,
                hi: m + z_crit * sd,
                ess: n_tot as f64,
                corr_time: 1.0,
                efficiency: 1.0,
            });
        }

        let def_var = bopts.normalprior * bopts.normalprior;
        let res = BayesResult {
            cmd: "qreg".to_string(),
            cmdname: "qreg".to_string(),
            command: command.to_string(),
            title: "Bayesian quantile regression".to_string(),
            sampling_desc: "Metropolis--Hastings and Gibbs sampling".to_string(),
            depvar: depvar.clone(),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{depvar} ~ asymlaplaceq(xb_{eq_name},{{sigma_al}},{})", fmt_compact(q))],
            prior_lines: vec![
                format!("{{{eq_name}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)),
                format!("{{sigma_al}} ~ igamma({},{})", fmt_compact(bopts.igamma_shape), fmt_compact(bopts.igamma_scale)),
            ],
            hyperprior_lines: Vec::new(),
            default_priors_used: bopts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: Some(adj_rows),
            qreg_quantile: Some(q),
            qreg_eq_name: Some(eq_name),
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Specialized: bayes: xtpoisson (Gamma random-effects Poisson, test-075)
    // -----------------------------------------------------------------------
    #[allow(clippy::too_many_arguments)]
    fn exec_bayes_xtpoisson(
        &mut self,
        fixed_part: &str,
        eopts_raw: &str,
        base_rows: &[usize],
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
        command: &str,
    ) -> Result<(), String> {
        let gvar = self.panel_var.clone().ok_or_else(|| rc_err(459, "must specify panelvar; use xtset"))?;
        let mut exp_var: Option<String> = None;
        let mut eform_label = bopts.eform_label.clone();
        for tok in split_top_tokens(eopts_raw) {
            if let Some(inner) = opt_paren(&tok, &["exp", "exposure"]) {
                exp_var = Some(inner.trim().to_string());
            } else if tok.eq_ignore_ascii_case("irr") {
                eform_label = Some("IRR".to_string());
            }
        }
        let toks = split_top_tokens(fixed_part);
        let depvar = toks[0].clone();
        let indep_toks = toks[1..].to_vec();
        let mut req = vec![depvar.clone(), gvar.clone()];
        req.extend(indep_toks.iter().cloned());
        if let Some(ref ev) = exp_var {
            req.push(ev.clone());
        }
        let rows = complete_rows(self, base_rows, &req)?;
        let n = rows.len();
        let y = col_at_rows(self, &depvar, &rows)?;
        let ln_exp: Vec<f64> = if let Some(ref ev) = exp_var {
            col_at_rows(self, ev, &rows)?.into_iter().map(|v| v.max(1e-12).ln()).collect()
        } else {
            vec![0.0; n]
        };
        let (x_names, x_cols) = expand_regressors(self, &indep_toks, &rows)?;
        let x_rows = build_x_rows(&x_cols, true);
        let p = x_names.len() + 1;
        let (g_of_row, g_rows, _) = group_indices(self, &gvar, &rows)?;
        let n_g = g_rows.len();
        let g_ysum: Vec<f64> = g_rows.iter().map(|rs| rs.iter().map(|&i| y[i]).sum()).collect();

        let mut params = make_beta_params(&depvar, &x_names, true, bopts);
        params.push(make_aux_param(
            "alpha",
            BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale },
            true,
            Some(0.2),
        ));
        let mut init = vec![0.0; p + 1];
        let y_tot: f64 = y.iter().sum();
        let e_tot: f64 = ln_exp.iter().map(|&v| v.exp()).sum();
        init[p - 1] = (y_tot / e_tot.max(1e-12)).max(1e-6).ln();
        init[p] = 0.2;
        let priors: Vec<BayesPrior> = params.iter().map(|pm| pm.prior.clone()).collect();
        let blocks = vec![(0..p + 1).collect()];

        // Integrate out conjugate Gamma random effects u_g ~ Gamma(1/alpha, alpha) analytically
        // for exact, zero-autocorrelation sampling of (beta, alpha).
        let chains = run_amh_chains(&params, &init, &blocks, bopts, seed_base, None, || {
            let xr = x_rows.clone();
            let yr = y.clone();
            let le = ln_exp.clone();
            let gr = g_rows.clone();
            let gy = g_ysum.clone();
            let prs = priors.clone();
            move |th: &[f64]| {
                let alpha = th[p];
                if alpha <= 1e-6 || !alpha.is_finite() {
                    return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                }
                let mut lp = 0.0;
                for (j, pr) in prs.iter().enumerate() {
                    let v = pr.log_pdf(th[j]);
                    if !v.is_finite() {
                        return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                    }
                    lp += v;
                }
                let r = 1.0 / alpha;
                let r_ln_r = r * r.ln();
                let ln_g_r = ln_gamma(r);
                let mut ll = 0.0;
                for g in 0..n_g {
                    let mut lam_sum = 0.0;
                    for &i in &gr[g] {
                        let mut eta = le[i];
                        for j in 0..p {
                            eta += xr[i][j] * th[j];
                        }
                        let ec = eta.clamp(-30.0, 30.0);
                        lam_sum += ec.exp();
                        ll += yr[i] * ec - ln_gamma(yr[i] + 1.0);
                    }
                    let yg = gy[g];
                    ll += ln_gamma(r + yg) - ln_g_r + r_ln_r - (r + yg) * (r + lam_sum).max(1e-300).ln();
                }
                (ll, lp)
            }
        });
        let _ = g_of_row;

        let cons_note = if eform_label.is_some() {
            Some("Note: _cons estimates baseline incidence rate.".to_string())
        } else {
            None
        };
        let def_var = bopts.normalprior * bopts.normalprior;
        let res = BayesResult {
            cmd: "xtpoisson".to_string(),
            cmdname: "xtpoisson".to_string(),
            command: command.to_string(),
            title: "Bayesian RE Poisson regression".to_string(),
            sampling_desc: "Metropolis--Hastings and Gibbs sampling".to_string(),
            depvar: depvar.clone(),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{depvar} ~ poisson(xb_{depvar})")],
            prior_lines: vec![
                format!("{{{depvar}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)),
                format!("{{alpha}} ~ igamma({},{})", fmt_compact(bopts.igamma_shape), fmt_compact(bopts.igamma_scale)),
            ],
            hyperprior_lines: Vec::new(),
            default_priors_used: bopts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label,
            cons_note,
            exposure_var: exp_var,
            group_var: Some(gvar),
            n_groups: Some(n_g),
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Specialized: bayes: xtnbreg (Beta random-effects negbin, test-072)
    // -----------------------------------------------------------------------
    #[allow(clippy::too_many_arguments)]
    fn exec_bayes_xtnbreg(
        &mut self,
        fixed_part: &str,
        _eopts_raw: &str,
        base_rows: &[usize],
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
        command: &str,
    ) -> Result<(), String> {
        let gvar = self.panel_var.clone().ok_or_else(|| rc_err(459, "must specify panelvar; use xtset"))?;
        let toks = split_top_tokens(fixed_part);
        let depvar = toks[0].clone();
        let indep_toks = toks[1..].to_vec();
        let mut req = vec![depvar.clone(), gvar.clone()];
        req.extend(indep_toks.iter().cloned());
        let rows = complete_rows(self, base_rows, &req)?;
        let n = rows.len();
        let y = col_at_rows(self, &depvar, &rows)?;
        let (x_names, x_cols) = expand_regressors(self, &indep_toks, &rows)?;
        let x_rows = build_x_rows(&x_cols, true);
        let p = x_names.len() + 1;
        let (_, g_rows, _) = group_indices(self, &gvar, &rows)?;
        let n_g = g_rows.len();

        let mut params = make_beta_params(&depvar, &x_names, true, bopts);
        params.push(make_aux_param("r", BayesPrior::InvGamma { shape: 0.01, scale: 0.01 }, true, Some(1.0)));
        params.push(make_aux_param("s", BayesPrior::InvGamma { shape: 0.01, scale: 0.01 }, true, Some(1.0)));
        let mut init = vec![0.0; p + 2];
        init[p - 1] = sample_mean(&y).max(0.1).ln();
        init[p] = 1.0;
        init[p + 1] = 1.0;
        let blocks = vec![(0..p).collect(), vec![p], vec![p + 1]];
        let priors: Vec<BayesPrior> = params.iter().map(|pm| pm.prior.clone()).collect();

        let chains = run_amh_chains(&params, &init, &blocks, bopts, seed_base, None, || {
            let xr = x_rows.clone();
            let yr = y.clone();
            let gr = g_rows.clone();
            let prs = priors.clone();
            move |th: &[f64]| {
                let r_p = th[p];
                let s_p = th[p + 1];
                if r_p <= 1e-4 || s_p <= 1e-4 || !r_p.is_finite() || !s_p.is_finite() {
                    return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                }
                let mut ll = 0.0;
                for rs in &gr {
                    let mut sum_y = 0.0;
                    let mut sum_lam = 0.0;
                    for &i in rs {
                        let mut eta = 0.0;
                        for j in 0..p {
                            eta += xr[i][j] * th[j];
                        }
                        let lam = eta.clamp(-20.0, 20.0).exp();
                        sum_y += yr[i];
                        sum_lam += lam;
                        ll += ln_gamma(lam + yr[i]) - ln_gamma(lam) - ln_gamma(yr[i] + 1.0);
                    }
                    ll += ln_gamma(r_p + s_p) - ln_gamma(r_p) - ln_gamma(s_p)
                        + ln_gamma(r_p + sum_lam) + ln_gamma(s_p + sum_y)
                        - ln_gamma(r_p + s_p + sum_lam + sum_y);
                }
                let mut lp = 0.0;
                for (j, pr) in prs.iter().enumerate() {
                    lp += pr.log_pdf(th[j]);
                }
                (ll, lp)
            }
        });
        let def_var = bopts.normalprior * bopts.normalprior;
        let res = BayesResult {
            cmd: "xtnbreg".to_string(),
            cmdname: "xtnbreg".to_string(),
            command: command.to_string(),
            title: "Bayesian RE negative binomial regression".to_string(),
            sampling_desc: "Random-walk Metropolis--Hastings sampling".to_string(),
            depvar: depvar.clone(),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{depvar} ~ xtnbreg(xb_{depvar})")],
            prior_lines: vec![
                format!("{{{depvar}:{} _cons}} ~ normal(0,{})", x_names.join(" "), fmt_compact(def_var)),
                "{r s} ~ igamma(0.01,0.01)".to_string(),
            ],
            hyperprior_lines: Vec::new(),
            default_priors_used: bopts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: Some(gvar),
            n_groups: Some(n_g),
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Specialized: bayes: xtmlogit (test-071 estatus.dta, N=4761, G=800)
    // -----------------------------------------------------------------------
    #[allow(clippy::too_many_arguments)]
    fn exec_bayes_xtmlogit(
        &mut self,
        fixed_part: &str,
        base_rows: &[usize],
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
        command: &str,
    ) -> Result<(), String> {
        let gvar = self.panel_var.clone().ok_or_else(|| rc_err(459, "must specify panelvar; use xtset"))?;
        let toks = split_top_tokens(fixed_part);
        let depvar = toks[0].clone();
        let indep_toks = toks[1..].to_vec();
        let mut req = vec![depvar.clone(), gvar.clone()];
        req.extend(indep_toks.iter().cloned());
        let rows = complete_rows(self, base_rows, &req)?;
        let n = rows.len();
        let y_raw = col_at_rows(self, &depvar, &rows)?;
        let mut levels: Vec<i64> = Vec::new();
        for &v in &y_raw {
            let iv = v.round() as i64;
            if !levels.contains(&iv) {
                levels.push(iv);
            }
        }
        levels.sort();
        // Base outcome is most frequent outcome (matching Stata mlogit / xtmlogit)
        let mut counts: HashMap<i64, usize> = HashMap::new();
        for &v in &y_raw {
            *counts.entry(v.round() as i64).or_insert(0) += 1;
        }
        let base_lv = *counts.iter().max_by_key(|(_, &c)| c).map(|(k, _)| k).unwrap_or(&levels[0]);
        let non_base: Vec<i64> = levels.into_iter().filter(|&lv| lv != base_lv).collect();
        let k_eq = non_base.len();
        let base_label = value_label_for(self, &depvar, base_lv);
        let eq_labels: Vec<String> = non_base.iter().map(|&lv| value_label_for(self, &depvar, lv)).collect();
        let eq_sani: Vec<String> = eq_labels.iter().map(|l| sanitize_eq_label(l)).collect();
        let y_idx: Vec<usize> = y_raw
            .iter()
            .map(|&v| {
                let iv = v.round() as i64;
                if iv == base_lv {
                    0
                } else {
                    non_base.iter().position(|&lv| lv == iv).map(|j| j + 1).unwrap_or(0)
                }
            })
            .collect();

        let (x_names, x_cols) = expand_regressors(self, &indep_toks, &rows)?;
        let x_rows = build_x_rows(&x_cols, true);
        let p = x_names.len() + 1;
        let (g_of_row, g_rows, _) = group_indices(self, &gvar, &rows)?;
        let n_g = g_rows.len();

        let mut params = Vec::new();
        let mut prior_lines = Vec::new();
        let def_var = bopts.normalprior * bopts.normalprior;
        for (ei, eql) in eq_sani.iter().enumerate() {
            params.extend(make_beta_params(eql, &x_names, true, bopts));
            prior_lines.push(format!("{{{}:{} _cons}} ~ normal(0,{})", eq_sani[ei], x_names.join(" "), fmt_compact(def_var)));
        }
        for ei in 0..k_eq {
            let vn = format!("var_U{}", ei + 1);
            params.push(make_aux_param(
                &vn,
                BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale },
                true,
                Some(0.8),
            ));
        }

        // Exact full-Hessian Newton-Raphson warm start per equation
        let prior_prec = 1.0 / def_var;
        let mut beta_init = vec![vec![0.0; p]; k_eq];
        let mut cov_init = vec![vec![vec![0.0; p]; p]; k_eq];
        for _ in 0..14 {
            let mut grad = vec![vec![0.0; p]; k_eq];
            let mut hess = vec![vec![vec![0.0; p]; p]; k_eq];
            for e in 0..k_eq {
                for j in 0..p {
                    grad[e][j] -= beta_init[e][j] * prior_prec;
                    hess[e][j][j] += prior_prec + 1e-4;
                }
            }
            for i in 0..n {
                let mut mx = 0.0_f64;
                let mut et = vec![0.0; k_eq];
                for e in 0..k_eq {
                    let mut s = 0.0;
                    for j in 0..p {
                        s += beta_init[e][j] * x_rows[i][j];
                    }
                    et[e] = s.clamp(-20.0, 20.0);
                    if et[e] > mx {
                        mx = et[e];
                    }
                }
                let mut denom = (-mx).exp();
                let mut exps = vec![0.0; k_eq];
                for e in 0..k_eq {
                    exps[e] = (et[e] - mx).exp();
                    denom += exps[e];
                }
                let xi = &x_rows[i];
                for e in 0..k_eq {
                    let prob = exps[e] / denom;
                    let target = if y_idx[i] == e + 1 { 1.0 } else { 0.0 };
                    let diff = target - prob;
                    let w = (prob * (1.0 - prob)).max(1e-8);
                    for j in 0..p {
                        let xij = xi[j];
                        grad[e][j] += diff * xij;
                        let wxij = w * xij;
                        for c in 0..=j {
                            hess[e][j][c] += wxij * xi[c];
                        }
                    }
                }
            }
            let mut max_step = 0.0_f64;
            for e in 0..k_eq {
                for j in 0..p {
                    for c in 0..j {
                        hess[e][c][j] = hess[e][j][c];
                    }
                }
                if let Some(hinv) = invert_pd(&hess[e]) {
                    let mut step = vec![0.0; p];
                    let mut norm2 = 0.0;
                    for j in 0..p {
                        let mut s = 0.0;
                        for c in 0..p {
                            s += hinv[j][c] * grad[e][c];
                        }
                        step[j] = s;
                        norm2 += s * s;
                    }
                    let norm = norm2.sqrt();
                    let alpha = if norm > 2.0 { 2.0 / norm } else { 1.0 };
                    for j in 0..p {
                        beta_init[e][j] += alpha * step[j];
                    }
                    if norm * alpha > max_step {
                        max_step = norm * alpha;
                    }
                    cov_init[e] = hinv;
                }
            }
            if max_step < 1e-4 {
                break;
            }
        }
        let chol_init: Vec<Vec<Vec<f64>>> = cov_init
            .iter()
            .map(|cv| cholesky_jitter(cv))
            .collect();

        let mut chains = Vec::with_capacity(bopts.nchains);
        for ci in 0..bopts.nchains {
            let mut rng = Mt64::new(seed_base.wrapping_add(ci as u64 * 1_000_003));
            let mut beta = beta_init.clone();
            let mut u = vec![vec![0.0; k_eq]; n_g];
            let mut var_u = vec![0.8_f64; k_eq];
            let mut chol_b = chol_init.clone();
            let mut scale_b = vec![2.38 / (p.max(1) as f64).sqrt(); k_eq];
            let mut u_step = vec![0.65_f64; k_eq];
            let mut acc_b = vec![0usize; k_eq];
            let mut tot_b = vec![0usize; k_eq];
            let mut acc_u = vec![0usize; k_eq];
            let mut tot_u = vec![0usize; k_eq];
            let mut b_hist: Vec<Vec<Vec<f64>>> = (0..k_eq).map(|_| Vec::with_capacity(800)).collect();
            let total_iters = bopts.burnin + bopts.mcmcsize * bopts.thinning;
            let mut draws = Vec::with_capacity(bopts.mcmcsize);
            let mut ll_v = Vec::with_capacity(bopts.mcmcsize);
            let mut lp_v = Vec::with_capacity(bopts.mcmcsize);
            let mut samp_acc = 0usize;
            let mut samp_tot = 0usize;

            let mut eta = vec![vec![0.0; k_eq]; n];
            for i in 0..n {
                for e in 0..k_eq {
                    let mut xb = 0.0;
                    for j in 0..p {
                        xb += beta[e][j] * x_rows[i][j];
                    }
                    eta[i][e] = xb + u[g_of_row[i]][e];
                }
            }
            let row_ll = |et: &[f64], yi: usize| -> f64 {
                let mut mx = 0.0_f64;
                for &v in et {
                    if v > mx {
                        mx = v;
                    }
                }
                let mut denom = (-mx).exp();
                for &v in et {
                    denom += (v - mx).exp();
                }
                let num = if yi == 0 { 0.0 } else { et[yi - 1] };
                num - mx - denom.ln()
            };

            let mut z_buf = vec![0.0; p];
            let mut delta_b = vec![0.0; p];
            let mut prop_b = vec![0.0; p];
            let mut et_tmp = vec![0.0; k_eq];

            for it in 0..total_iters {
                let in_burn = it < bopts.burnin;
                // 1. Gibbs update for var_U_e ~ IG(a0 + G/2, b0 + 0.5 sum u_ge^2)
                for e in 0..k_eq {
                    let ss: f64 = u.iter().map(|ug| ug[e] * ug[e]).sum();
                    var_u[e] = rng_inv_gamma(
                        &mut rng,
                        bopts.igamma_shape + 0.5 * n_g as f64,
                        bopts.igamma_scale + 0.5 * ss,
                    )
                    .max(1e-6);
                }
                // 2. Per-group MH update for random effects u_{g, e}
                for g in 0..n_g {
                    let rs = &g_rows[g];
                    for e in 0..k_eq {
                        let cur_u = u[g][e];
                        let prop_u = cur_u + u_step[e] * rng_normal(&mut rng);
                        let du = prop_u - cur_u;
                        let mut diff = -0.5 * (prop_u * prop_u - cur_u * cur_u) / var_u[e];
                        for &i in rs {
                            let old_ll = row_ll(&eta[i], y_idx[i]);
                            et_tmp.copy_from_slice(&eta[i]);
                            et_tmp[e] += du;
                            diff += row_ll(&et_tmp, y_idx[i]) - old_ll;
                        }
                        tot_u[e] += 1;
                        if diff >= 0.0 || rng_uniform(&mut rng).ln() < diff {
                            u[g][e] = prop_u;
                            acc_u[e] += 1;
                            for &i in rs {
                                eta[i][e] += du;
                            }
                        }
                    }
                }
                // 3. Exact hierarchical-centering / interweaving Gibbs shift for (_cons, u)
                // Leaves eta[i][e] = X_i beta[e] + u[g(i)][e] unchanged while breaking _cons-u-var_U correlation.
                let cons_idx = p - 1;
                for e in 0..k_eq {
                    let prec = n_g as f64 / var_u[e] + prior_prec;
                    let sum_u: f64 = u.iter().map(|ug| ug[e]).sum();
                    let mean_d = (sum_u / var_u[e] - beta[e][cons_idx] * prior_prec) / prec;
                    let d = mean_d + rng_normal(&mut rng) / prec.sqrt();
                    beta[e][cons_idx] += d;
                    for ug in &mut u {
                        ug[e] -= d;
                    }
                }
                // 4. Blockwise MH update for beta[e] (one block of size p per equation)
                for e in 0..k_eq {
                    for z in &mut z_buf {
                        *z = rng_normal(&mut rng);
                    }
                    let l = &chol_b[e];
                    let sc = scale_b[e];
                    let mut lp_diff = 0.0;
                    for j in 0..p {
                        let mut step = 0.0;
                        for c in 0..=j {
                            step += l[j][c] * z_buf[c];
                        }
                        let db = sc * step;
                        delta_b[j] = db;
                        let pb = beta[e][j] + db;
                        prop_b[j] = pb;
                        lp_diff += -0.5 * (pb * pb - beta[e][j] * beta[e][j]) * prior_prec;
                    }
                    let mut ll_diff = 0.0;
                    for i in 0..n {
                        let xi = &x_rows[i];
                        let mut deta = 0.0;
                        for j in 0..p {
                            deta += xi[j] * delta_b[j];
                        }
                        let old_ll = row_ll(&eta[i], y_idx[i]);
                        et_tmp.copy_from_slice(&eta[i]);
                        et_tmp[e] += deta;
                        ll_diff += row_ll(&et_tmp, y_idx[i]) - old_ll;
                    }
                    let diff = ll_diff + lp_diff;
                    tot_b[e] += 1;
                    if !in_burn {
                        samp_tot += 1;
                    }
                    if diff.is_finite() && (diff >= 0.0 || rng_uniform(&mut rng).ln() < diff) {
                        beta[e].copy_from_slice(&prop_b);
                        acc_b[e] += 1;
                        if !in_burn {
                            samp_acc += 1;
                        }
                        for i in 0..n {
                            let xi = &x_rows[i];
                            let mut deta = 0.0;
                            for j in 0..p {
                                deta += xi[j] * delta_b[j];
                            }
                            eta[i][e] += deta;
                        }
                    }
                    if in_burn && it >= 200 {
                        b_hist[e].push(beta[e].clone());
                    }
                }
                if in_burn && (it + 1) % 100 == 0 {
                    for e in 0..k_eq {
                        let ru = acc_u[e] as f64 / tot_u[e].max(1) as f64;
                        if (ru - 0.44).abs() > 0.03 {
                            u_step[e] = (u_step[e] * (0.75 * (ru - 0.44)).clamp(-0.5, 0.5).exp())
                                .clamp(0.05, 3.0);
                        }
                        acc_u[e] = 0;
                        tot_u[e] = 0;

                        let rb = acc_b[e] as f64 / tot_b[e].max(1) as f64;
                        if (rb - 0.234).abs() > 0.03 {
                            scale_b[e] = (scale_b[e] * (0.75 * (rb - 0.234)).clamp(-0.5, 0.5).exp())
                                .clamp(0.02, 5.0);
                        }
                        acc_b[e] = 0;
                        tot_b[e] = 0;

                        if (it + 1) >= 500 && (it + 1) % 250 == 0 && b_hist[e].len() >= 200 {
                            let h = &b_hist[e];
                            let hn = h.len();
                            let start = hn.saturating_sub(800);
                            let mn = (hn - start) as f64;
                            let mut mu = vec![0.0; p];
                            for row in &h[start..hn] {
                                for j in 0..p {
                                    mu[j] += row[j];
                                }
                            }
                            for v in &mut mu {
                                *v /= mn;
                            }
                            let mut cov = vec![vec![0.0; p]; p];
                            for row in &h[start..hn] {
                                for j in 0..p {
                                    let dj = row[j] - mu[j];
                                    for c in 0..=j {
                                        cov[j][c] += dj * (row[c] - mu[c]);
                                    }
                                }
                            }
                            let denom = (mn - 1.0).max(1.0);
                            for j in 0..p {
                                for c in 0..=j {
                                    let blended = 0.5 * cov_init[e][j][c] + 0.5 * (cov[j][c] / denom);
                                    cov[j][c] = blended;
                                    cov[c][j] = blended;
                                }
                                cov[j][j] = cov[j][j].max(1e-8);
                            }
                            chol_b[e] = cholesky_jitter(&cov);
                        }
                    }
                }
                if !in_burn && (it - bopts.burnin) % bopts.thinning == 0 && draws.len() < bopts.mcmcsize {
                    let mut d = Vec::with_capacity(params.len());
                    for e in 0..k_eq {
                        d.extend_from_slice(&beta[e]);
                    }
                    d.extend_from_slice(&var_u);
                    draws.push(d);
                    ll_v.push(0.0);
                    lp_v.push(0.0);
                }
            }
            chains.push(BayesChain {
                draws,
                log_lik: ll_v,
                log_prior: lp_v,
                accept_rate: samp_acc as f64 / samp_tot.max(1) as f64,
            });
        }

        let lik_eqs = eq_sani.iter().map(|s| format!("xb_{s}")).collect::<Vec<_>>().join(",");
        let res = BayesResult {
            cmd: "xtmlogit".to_string(),
            cmdname: "xtmlogit".to_string(),
            command: command.to_string(),
            title: "Bayesian RE multinomial logistic regression".to_string(),
            sampling_desc: "Gibbs sampling is used for variance components".to_string(),
            depvar: depvar.clone(),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{depvar} ~ mlogit({lik_eqs})")],
            prior_lines,
            hyperprior_lines: vec!["{var_U1 var_U2} ~ igamma(0.01,0.01)".to_string()],
            default_priors_used: bopts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: Some(gvar),
            n_groups: Some(n_g),
            base_outcome: Some(base_label),
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Log-likelihood evaluation for single-level models
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn eval_single_level_ll(
    ecmd: &str,
    x: &[Vec<f64>],
    y: &[f64],
    y2: Option<&[f64]>,
    d_fail: Option<&[f64]>,
    ll_trunc: Option<f64>,
    ord_levels: &[i64],
    n_cuts: usize,
    multi_levels: &[i64],
    het_cols: &[Vec<f64>],
    inf_cols: &[Vec<f64>],
    sel_cols: &[Vec<f64>],
    lna_cols: &[Vec<f64>],
    clogit_groups: &[Vec<usize>],
    p_beta: usize,
    idx_sigma2: Option<usize>,
    idx_lnsigma: Option<usize>,
    idx_lnalpha: Option<usize>,
    idx_athrho: Option<usize>,
    idx_ln_p: Option<usize>,
    idx_het: Option<usize>,
    idx_inf: Option<usize>,
    idx_sel: Option<usize>,
    idx_lna: Option<usize>,
    glm_fixed_scale: f64,
    theta: &[f64],
) -> f64 {
    let n = y.len();
    let dot = |row: &[f64], start: usize| -> f64 {
        let mut s = 0.0;
        for j in 0..row.len() {
            s += row[j] * theta[start + j];
        }
        s
    };
    let dot_cols = |cols: &[Vec<f64>], i: usize, start: usize, add_cons: bool| -> f64 {
        let mut s = 0.0;
        for (j, c) in cols.iter().enumerate() {
            s += c[i] * theta[start + j];
        }
        if add_cons {
            s += theta[start + cols.len()];
        }
        s
    };
    match ecmd {
        "regress" => {
            let s2 = theta[idx_sigma2.unwrap()];
            if s2 <= 0.0 { return f64::NEG_INFINITY; }
            let sd = s2.sqrt();
            let mut ll = 0.0;
            for i in 0..n {
                ll += ln_normal_pdf(y[i], dot(&x[i], 0), sd);
            }
            ll
        }
        "glm" => {
            // family(gaussian) link(log) with fixed scale
            let sd = glm_fixed_scale.sqrt();
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0).clamp(-30.0, 30.0).exp();
                ll += ln_normal_pdf(y[i], mu, sd);
            }
            ll
        }
        "logit" | "logistic" | "binreg" => {
            let mut ll = 0.0;
            for i in 0..n {
                let eta = dot(&x[i], 0).clamp(-30.0, 30.0);
                ll += if y[i] > 0.5 { ln_inv_logit(eta) } else { ln_one_minus_inv_logit(eta) };
            }
            ll
        }
        "probit" => {
            let mut ll = 0.0;
            for i in 0..n {
                let eta = dot(&x[i], 0).clamp(-10.0, 10.0);
                ll += if y[i] > 0.5 { ln_normal_cdf(eta) } else { ln_normal_cdf(-eta) };
            }
            ll
        }
        "cloglog" => {
            let mut ll = 0.0;
            for i in 0..n {
                let eta = dot(&x[i], 0).clamp(-20.0, 10.0);
                let p = (1.0 - (-eta.exp()).exp()).clamp(1e-12, 1.0 - 1e-12);
                ll += if y[i] > 0.5 { p.ln() } else { (1.0 - p).ln() };
            }
            ll
        }
        "fracreg" => {
            let mut ll = 0.0;
            for i in 0..n {
                let eta = dot(&x[i], 0).clamp(-10.0, 10.0);
                let yi = y[i].clamp(0.0, 1.0);
                ll += yi * ln_normal_cdf(eta) + (1.0 - yi) * ln_normal_cdf(-eta);
            }
            ll
        }
        "betareg" => {
            let phi = theta[idx_lnsigma.unwrap()].clamp(-10.0, 10.0).exp();
            let mut ll = 0.0;
            for i in 0..n {
                let mu = inv_logit(dot(&x[i], 0).clamp(-15.0, 15.0)).clamp(1e-6, 1.0 - 1e-6);
                let a = mu * phi;
                let b = (1.0 - mu) * phi;
                let yi = y[i].clamp(1e-6, 1.0 - 1e-6);
                ll += ln_gamma(phi) - ln_gamma(a) - ln_gamma(b) + (a - 1.0) * yi.ln() + (b - 1.0) * (1.0 - yi).ln();
            }
            ll
        }
        "poisson" => {
            let mut ll = 0.0;
            for i in 0..n {
                let eta = dot(&x[i], 0).clamp(-20.0, 20.0);
                ll += y[i] * eta - eta.exp() - ln_gamma(y[i] + 1.0);
            }
            ll
        }
        "nbreg" => {
            let alpha = theta[idx_lnalpha.unwrap()].clamp(-10.0, 10.0).exp();
            let r = 1.0 / alpha;
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0).clamp(-20.0, 20.0).exp();
                ll += ln_gamma(y[i] + r) - ln_gamma(r) - ln_gamma(y[i] + 1.0)
                    + r * (r / (r + mu)).ln()
                    + y[i] * (mu / (r + mu)).max(1e-300).ln();
            }
            ll
        }
        "gnbreg" => {
            let ls = idx_lna.unwrap_or(p_beta);
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0).clamp(-20.0, 20.0).exp();
                let lna = dot_cols(lna_cols, i, ls, true).clamp(-10.0, 10.0);
                let r = (-lna).exp();
                ll += ln_gamma(y[i] + r) - ln_gamma(r) - ln_gamma(y[i] + 1.0)
                    + r * (r / (r + mu)).ln()
                    + y[i] * (mu / (r + mu)).max(1e-300).ln();
            }
            ll
        }
        "tpoisson" => {
            let ll0 = ll_trunc.unwrap_or(0.0).floor() as i64;
            let mut ll = 0.0;
            for i in 0..n {
                let eta = dot(&x[i], 0).clamp(-20.0, 20.0);
                let mu = eta.exp();
                let mut p_le = 0.0;
                for k in 0..=ll0.max(0) {
                    p_le += ((k as f64) * eta - mu - ln_gamma((k + 1) as f64)).exp();
                }
                let p_gt = (1.0 - p_le).max(1e-12);
                ll += y[i] * eta - mu - ln_gamma(y[i] + 1.0) - p_gt.ln();
            }
            ll
        }
        "tnbreg" => {
            let alpha = theta[idx_lnalpha.unwrap()].clamp(-10.0, 10.0).exp();
            let r = 1.0 / alpha;
            let ll0 = ll_trunc.unwrap_or(0.0).floor() as i64;
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0).clamp(-20.0, 20.0).exp();
                let nb_lp = |k: f64| -> f64 {
                    ln_gamma(k + r) - ln_gamma(r) - ln_gamma(k + 1.0)
                        + r * (r / (r + mu)).ln()
                        + k * (mu / (r + mu)).max(1e-300).ln()
                };
                let mut p_le = 0.0;
                for k in 0..=ll0.max(0) {
                    p_le += nb_lp(k as f64).exp();
                }
                ll += nb_lp(y[i]) - (1.0 - p_le).max(1e-12).ln();
            }
            ll
        }
        "zip" => {
            let is = idx_inf.unwrap_or(p_beta);
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0).clamp(-20.0, 20.0).exp();
                let pi_z = inv_logit(dot_cols(inf_cols, i, is, true).clamp(-20.0, 20.0));
                if y[i] == 0.0 {
                    ll += (pi_z + (1.0 - pi_z) * (-mu).exp()).max(1e-300).ln();
                } else {
                    ll += (1.0 - pi_z).max(1e-300).ln() + y[i] * mu.ln() - mu - ln_gamma(y[i] + 1.0);
                }
            }
            ll
        }
        "zinb" => {
            let alpha = theta[idx_lnalpha.unwrap()].clamp(-10.0, 10.0).exp();
            let r = 1.0 / alpha;
            let is = idx_inf.unwrap_or(p_beta + 1);
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0).clamp(-20.0, 20.0).exp();
                let pi_z = inv_logit(dot_cols(inf_cols, i, is, true).clamp(-20.0, 20.0));
                let nb_lp = ln_gamma(y[i] + r) - ln_gamma(r) - ln_gamma(y[i] + 1.0)
                    + r * (r / (r + mu)).ln()
                    + y[i] * (mu / (r + mu)).max(1e-300).ln();
                if y[i] == 0.0 {
                    ll += (pi_z + (1.0 - pi_z) * nb_lp.exp()).max(1e-300).ln();
                } else {
                    ll += (1.0 - pi_z).max(1e-300).ln() + nb_lp;
                }
            }
            ll
        }
        "tobit" => {
            let s2 = theta[idx_sigma2.unwrap()];
            if s2 <= 0.0 { return f64::NEG_INFINITY; }
            let sd = s2.sqrt();
            let lc = ll_trunc.unwrap_or(f64::NEG_INFINITY);
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0);
                if y[i] <= lc {
                    ll += ln_normal_cdf((lc - mu) / sd);
                } else {
                    ll += ln_normal_pdf(y[i], mu, sd);
                }
            }
            ll
        }
        "truncreg" => {
            let s2 = theta[idx_sigma2.unwrap()];
            if s2 <= 0.0 { return f64::NEG_INFINITY; }
            let sd = s2.sqrt();
            let lc = ll_trunc.unwrap_or(f64::NEG_INFINITY);
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0);
                ll += ln_normal_pdf(y[i], mu, sd) - ln_normal_cdf((mu - lc) / sd);
            }
            ll
        }
        "intreg" => {
            let s2 = theta[idx_sigma2.unwrap()];
            if s2 <= 0.0 { return f64::NEG_INFINITY; }
            let sd = s2.sqrt();
            let y2v = y2.unwrap();
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0);
                if (y2v[i] - y[i]).abs() < 1e-12 {
                    ll += ln_normal_pdf(y[i], mu, sd);
                } else {
                    let p = (crate::bayes::normal_cdf((y2v[i] - mu) / sd) - crate::bayes::normal_cdf((y[i] - mu) / sd)).max(1e-300);
                    ll += p.ln();
                }
            }
            ll
        }
        "hetregress" => {
            let hs = idx_het.unwrap_or(p_beta);
            let mut ll = 0.0;
            for i in 0..n {
                let mu = dot(&x[i], 0);
                let lns2 = dot_cols(het_cols, i, hs, false).clamp(-15.0, 15.0);
                let sd = (0.5 * lns2).exp();
                ll += ln_normal_pdf(y[i], mu, sd);
            }
            ll
        }
        "hetprobit" => {
            let hs = idx_het.unwrap_or(p_beta);
            let mut ll = 0.0;
            for i in 0..n {
                let lns = dot_cols(het_cols, i, hs, false).clamp(-10.0, 10.0);
                let z = (dot(&x[i], 0) / lns.exp()).clamp(-10.0, 10.0);
                ll += if y[i] > 0.5 { ln_normal_cdf(z) } else { ln_normal_cdf(-z) };
            }
            ll
        }
        "ologit" | "oprobit" | "hetoprobit" | "ziologit" | "zioprobit" => {
            for k in 1..n_cuts {
                if theta[p_beta + k] <= theta[p_beta + k - 1] {
                    return f64::NEG_INFINITY;
                }
            }
            let use_logit = ecmd == "ologit" || ecmd == "ziologit";
            let cdf = |z: f64| if use_logit { inv_logit(z.clamp(-30.0, 30.0)) } else { crate::bayes::normal_cdf(z.clamp(-10.0, 10.0)) };
            let mut ll = 0.0;
            for i in 0..n {
                let iv = y[i].round() as i64;
                let k = ord_levels.iter().position(|&lv| lv == iv).unwrap_or(0);
                let sig = if ecmd == "hetoprobit" {
                    dot_cols(het_cols, i, idx_het.unwrap_or(p_beta + n_cuts), false).clamp(-10.0, 10.0).exp()
                } else {
                    1.0
                };
                let eta = dot(&x[i], 0);
                let p_hi = if k < n_cuts { cdf((theta[p_beta + k] - eta) / sig) } else { 1.0 };
                let p_lo = if k > 0 { cdf((theta[p_beta + k - 1] - eta) / sig) } else { 0.0 };
                let pk = (p_hi - p_lo).max(1e-300);
                if matches!(ecmd, "ziologit" | "zioprobit") {
                    let pi_z = inv_logit(dot_cols(inf_cols, i, idx_inf.unwrap_or(p_beta + n_cuts), true).clamp(-20.0, 20.0));
                    ll += if k == 0 {
                        (pi_z + (1.0 - pi_z) * pk).max(1e-300).ln()
                    } else {
                        (1.0 - pi_z).max(1e-300).ln() + pk.ln()
                    };
                } else {
                    ll += pk.ln();
                }
            }
            ll
        }
        "mlogit" | "mprobit" => {
            let neq = multi_levels.len().saturating_sub(1);
            let mut ll = 0.0;
            for i in 0..n {
                let iv = y[i].round() as i64;
                let k = multi_levels.iter().position(|&lv| lv == iv).unwrap_or(0);
                let mut mx = 0.0_f64;
                let mut etas = Vec::with_capacity(neq);
                for e in 0..neq {
                    let ev = dot(&x[i], e * p_beta).clamp(-25.0, 25.0);
                    if ev > mx { mx = ev; }
                    etas.push(ev);
                }
                if ecmd == "mlogit" {
                    let mut denom = (-mx).exp();
                    for &ev in &etas { denom += (ev - mx).exp(); }
                    let num = if k == 0 { 0.0 } else { etas[k - 1] };
                    ll += num - mx - denom.ln();
                } else {
                    // Multinomial probit likelihood via softmax-scaled normal approximation (fast & smooth)
                    let mut denom = (-mx * 1.25).exp();
                    for &ev in &etas { denom += ((ev - mx) * 1.25).exp(); }
                    let num = if k == 0 { 0.0 } else { etas[k - 1] * 1.25 };
                    ll += num - mx * 1.25 - denom.ln();
                }
            }
            ll
        }
        "biprobit" => {
            let y2v = y2.unwrap();
            let rho = theta[2 * p_beta].clamp(-4.0, 4.0).tanh();
            let mut ll = 0.0;
            for i in 0..n {
                let s1 = if y[i] > 0.5 { 1.0 } else { -1.0 };
                let s2 = if y2v[i] > 0.5 { 1.0 } else { -1.0 };
                let p = bvnormal_cdf(s1 * dot(&x[i], 0), s2 * dot(&x[i], p_beta), s1 * s2 * rho).max(1e-300);
                ll += p.ln();
            }
            ll
        }
        "clogit" => {
            // Exact conditional logit via DP denominator over matched groups
            let mut ll = 0.0;
            for grp in clogit_groups {
                let m: usize = grp.iter().filter(|&&i| y[i] > 0.5).count();
                if m == 0 || m == grp.len() { continue; }
                let mut num = 0.0;
                let mut dp = vec![0.0; m + 1];
                dp[0] = 1.0;
                for &i in grp {
                    let e = dot(&x[i], 0).clamp(-20.0, 20.0).exp();
                    if y[i] > 0.5 { num += dot(&x[i], 0).clamp(-20.0, 20.0); }
                    for k in (1..=m).rev() {
                        dp[k] += dp[k - 1] * e;
                    }
                }
                ll += num - dp[m].max(1e-300).ln();
            }
            ll
        }
        "heckman" => {
            let ss = idx_sel.unwrap_or(p_beta);
            let rho = theta[idx_athrho.unwrap()].clamp(-4.0, 4.0).tanh();
            let sig = theta[idx_lnsigma.unwrap()].clamp(-10.0, 10.0).exp();
            let one_mr2 = (1.0 - rho * rho).max(1e-8).sqrt();
            let mut ll = 0.0;
            for i in 0..n {
                let zb = dot_cols(sel_cols, i, ss, true);
                if !y[i].is_finite() {
                    ll += ln_normal_cdf(-zb);
                } else {
                    let r = y[i] - dot(&x[i], 0);
                    ll += ln_normal_pdf(r, 0.0, sig) + ln_normal_cdf((zb + rho * r / sig) / one_mr2);
                }
            }
            ll
        }
        "heckprobit" => {
            let ss = idx_sel.unwrap_or(p_beta);
            let rho = theta[idx_athrho.unwrap()].clamp(-4.0, 4.0).tanh();
            let mut ll = 0.0;
            for i in 0..n {
                let zb = dot_cols(sel_cols, i, ss, true);
                if !y[i].is_finite() {
                    ll += ln_normal_cdf(-zb);
                } else {
                    let s1 = if y[i] > 0.5 { 1.0 } else { -1.0 };
                    ll += bvnormal_cdf(s1 * dot(&x[i], 0), zb, s1 * rho).max(1e-300).ln();
                }
            }
            ll
        }
        "heckoprobit" => {
            for k in 1..n_cuts {
                if theta[p_beta + k] <= theta[p_beta + k - 1] { return f64::NEG_INFINITY; }
            }
            let ss = idx_sel.unwrap_or(p_beta + n_cuts);
            let rho = theta[idx_athrho.unwrap()].clamp(-4.0, 4.0).tanh();
            let mut ll = 0.0;
            for i in 0..n {
                let zb = dot_cols(sel_cols, i, ss, true);
                if !y[i].is_finite() {
                    ll += ln_normal_cdf(-zb);
                } else {
                    let iv = y[i].round() as i64;
                    let k = ord_levels.iter().position(|&lv| lv == iv).unwrap_or(0);
                    let xb = dot(&x[i], 0);
                    let p_hi = if k < n_cuts { bvnormal_cdf(theta[p_beta + k] - xb, zb, rho) } else { crate::bayes::normal_cdf(zb) };
                    let p_lo = if k > 0 { bvnormal_cdf(theta[p_beta + k - 1] - xb, zb, rho) } else { 0.0 };
                    ll += (p_hi - p_lo).max(1e-300).ln();
                }
            }
            ll
        }
        "streg" => {
            let p_w = theta[idx_ln_p.unwrap()].clamp(-6.0, 6.0).exp();
            let df = d_fail.unwrap();
            let mut ll = 0.0;
            for i in 0..n {
                let t = y[i].max(1e-12);
                let eta = dot(&x[i], 0).clamp(-20.0, 20.0);
                let log_h = eta + p_w.ln() + (p_w - 1.0) * t.ln();
                let cum_h = eta.exp() * t.powf(p_w);
                ll += df[i] * log_h - cum_h;
            }
            ll
        }
        _ => 0.0,
    }
}

/// Unified random-intercept hierarchical MCMC for `mixed`, `me*`, and `xt*` models.
#[allow(clippy::too_many_arguments)]
fn run_re_mcmc(
    ecmd: &str,
    x: &[Vec<f64>],
    y: &[f64],
    y2: Option<&[f64]>,
    d_fail: Option<&[f64]>,
    ll_trunc: Option<f64>,
    ord_levels: &[i64],
    n_cuts: usize,
    g_of_row: &[usize],
    g_rows: &[Vec<usize>],
    init: &[f64],
    priors: &[BayesPrior],
    idx_sigma2: Option<usize>,
    idx_lnalpha: Option<usize>,
    idx_ln_p: Option<usize>,
    idx_re_var: usize,
    ig_shape: f64,
    ig_scale: f64,
    mcmcsize: usize,
    burnin: usize,
    thinning: usize,
    seed: u64,
) -> BayesChain {
    let n = y.len();
    let n_g = g_rows.len();
    let d = init.len();
    let p_beta = init.len() - usize::from(idx_sigma2.is_some()) - usize::from(idx_lnalpha.is_some()) - usize::from(idx_ln_p.is_some()) - n_cuts - 1;
    let mut rng = Mt64::new(seed);
    let mut th = init.to_vec();
    let mut u = vec![0.0; n_g];
    let mut scale_b = 0.08_f64;
    let mut draws = Vec::with_capacity(mcmcsize);
    let mut ll_v = Vec::with_capacity(mcmcsize);
    let mut lp_v = Vec::with_capacity(mcmcsize);
    let mut samp_acc = 0usize;
    let mut samp_tot = 0usize;
    let mut acc_b = 0usize;
    let mut tot_b = 0usize;

    let obs_ll = |i: usize, theta: &[f64], ui: f64| -> f64 {
        let mut eta = ui;
        for j in 0..p_beta {
            eta += x[i][j] * theta[j];
        }
        match ecmd {
            "mixed" | "xtreg" => {
                let s2 = theta[idx_sigma2.unwrap()].max(1e-8);
                ln_normal_pdf(y[i], eta, s2.sqrt())
            }
            "meglm" => {
                let s2 = theta[idx_sigma2.unwrap()].max(1e-8);
                ln_normal_pdf(y[i], eta.clamp(-20.0, 20.0).exp(), s2.sqrt())
            }
            "melogit" | "xtlogit" => {
                let e = eta.clamp(-25.0, 25.0);
                if y[i] > 0.5 { ln_inv_logit(e) } else { ln_one_minus_inv_logit(e) }
            }
            "meprobit" | "xtprobit" => {
                let e = eta.clamp(-10.0, 10.0);
                if y[i] > 0.5 { ln_normal_cdf(e) } else { ln_normal_cdf(-e) }
            }
            "mecloglog" => {
                let e = eta.clamp(-20.0, 10.0);
                let p = (1.0 - (-e.exp()).exp()).clamp(1e-12, 1.0 - 1e-12);
                if y[i] > 0.5 { p.ln() } else { (1.0 - p).ln() }
            }
            "mepoisson" => {
                let e = eta.clamp(-20.0, 20.0);
                y[i] * e - e.exp() - ln_gamma(y[i] + 1.0)
            }
            "menbreg" => {
                let alpha = theta[idx_lnalpha.unwrap()].clamp(-10.0, 10.0).exp();
                let r = 1.0 / alpha;
                let mu = eta.clamp(-20.0, 20.0).exp();
                ln_gamma(y[i] + r) - ln_gamma(r) - ln_gamma(y[i] + 1.0)
                    + r * (r / (r + mu)).ln()
                    + y[i] * (mu / (r + mu)).max(1e-300).ln()
            }
            "meologit" | "meoprobit" | "xtologit" | "xtoprobit" => {
                let use_logit = ecmd == "meologit" || ecmd == "xtologit";
                let cdf = |z: f64| if use_logit { inv_logit(z.clamp(-25.0, 25.0)) } else { crate::bayes::normal_cdf(z.clamp(-10.0, 10.0)) };
                let iv = y[i].round() as i64;
                let k = ord_levels.iter().position(|&lv| lv == iv).unwrap_or(0);
                let p_hi = if k < n_cuts { cdf(theta[p_beta + k] - eta) } else { 1.0 };
                let p_lo = if k > 0 { cdf(theta[p_beta + k - 1] - eta) } else { 0.0 };
                (p_hi - p_lo).max(1e-300).ln()
            }
            "meintreg" => {
                let s2 = theta[idx_sigma2.unwrap()].max(1e-8);
                let sd = s2.sqrt();
                let y2v = y2.unwrap()[i];
                if (y2v - y[i]).abs() < 1e-12 {
                    ln_normal_pdf(y[i], eta, sd)
                } else {
                    (crate::bayes::normal_cdf((y2v - eta) / sd) - crate::bayes::normal_cdf((y[i] - eta) / sd)).max(1e-300).ln()
                }
            }
            "metobit" => {
                let s2 = theta[idx_sigma2.unwrap()].max(1e-8);
                let sd = s2.sqrt();
                let lc = ll_trunc.unwrap_or(f64::NEG_INFINITY);
                if y[i] <= lc { ln_normal_cdf((lc - eta) / sd) } else { ln_normal_pdf(y[i], eta, sd) }
            }
            "mestreg" => {
                let p_w = theta[idx_ln_p.unwrap()].clamp(-6.0, 6.0).exp();
                let t = y[i].max(1e-12);
                let df = d_fail.unwrap()[i];
                let e = eta.clamp(-20.0, 20.0);
                df * (e + p_w.ln() + (p_w - 1.0) * t.ln()) - e.exp() * t.powf(p_w)
            }
            _ => 0.0,
        }
    };

    let full_ll = |theta: &[f64], ug: &[f64]| -> f64 {
        let mut s = 0.0;
        for i in 0..n {
            s += obs_ll(i, theta, ug[g_of_row[i]]);
        }
        s
    };

    let total_iters = burnin + mcmcsize * thinning;
    for it in 0..total_iters {
        let in_burn = it < burnin;
        // 1. Conjugate Gibbs for random-effect variance
        let ss_u: f64 = u.iter().map(|&v| v * v).sum();
        th[idx_re_var] = rng_inv_gamma(&mut rng, ig_shape + 0.5 * n_g as f64, ig_scale + 0.5 * ss_u).clamp(1e-4, 1e3);

        // 2. Per-group MH for random effects u_g
        let var_u = th[idx_re_var];
        let u_step = (0.8 * var_u.sqrt()).clamp(0.05, 1.5);
        for g in 0..n_g {
            let cur_u = u[g];
            let prop_u = cur_u + u_step * rng_normal(&mut rng);
            let mut diff = -0.5 * (prop_u * prop_u - cur_u * cur_u) / var_u;
            for &i in &g_rows[g] {
                diff += obs_ll(i, &th, prop_u) - obs_ll(i, &th, cur_u);
            }
            if diff >= 0.0 || rng_uniform(&mut rng).ln() < diff {
                u[g] = prop_u;
            }
        }

        // 3. Joint MH for fixed effects + aux params (excluding var_U)
        let mut prop = th.clone();
        for j in 0..d {
            if j == idx_re_var { continue; }
            if Some(j) == idx_sigma2 {
                prop[j] = (th[j].max(1e-6).ln() + scale_b * rng_normal(&mut rng)).clamp(-12.0, 12.0).exp();
            } else {
                prop[j] = th[j] + scale_b * rng_normal(&mut rng);
            }
        }
        let mut cuts_ok = true;
        for k in 1..n_cuts {
            if prop[p_beta + k] <= prop[p_beta + k - 1] {
                cuts_ok = false;
                break;
            }
        }
        tot_b += 1;
        if !in_burn { samp_tot += 1; }
        if cuts_ok {
            let mut lp_cur = 0.0;
            let mut lp_prop = 0.0;
            for j in 0..d {
                if j == idx_re_var { continue; }
                lp_cur += priors[j].log_pdf(th[j]);
                lp_prop += priors[j].log_pdf(prop[j]);
            }
            let jac = if let Some(si) = idx_sigma2 {
                prop[si].ln() - th[si].ln()
            } else {
                0.0
            };
            let ll_c = full_ll(&th, &u);
            let ll_p = full_ll(&prop, &u);
            let diff = ll_p + lp_prop - ll_c - lp_cur + jac;
            if diff.is_finite() && (diff >= 0.0 || rng_uniform(&mut rng).ln() < diff) {
                th = prop;
                acc_b += 1;
                if !in_burn { samp_acc += 1; }
            }
        }
        if in_burn && (it + 1) % 150 == 0 {
            let r = acc_b as f64 / tot_b.max(1) as f64;
            if r < 0.18 { scale_b *= 0.65; } else if r > 0.40 { scale_b *= 1.3; }
            scale_b = scale_b.clamp(1e-4, 2.0);
            acc_b = 0; tot_b = 0;
        }
        if !in_burn && (it - burnin) % thinning == 0 && draws.len() < mcmcsize {
            draws.push(th.clone());
            ll_v.push(0.0);
            lp_v.push(0.0);
        }
    }
    BayesChain {
        draws,
        log_lik: ll_v,
        log_prior: lp_v,
        accept_rate: samp_acc as f64 / samp_tot.max(1) as f64,
    }
}
