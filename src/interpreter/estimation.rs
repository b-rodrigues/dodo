use super::*;

impl Interpreter {

    pub(super) fn exec_regress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut vce = VceMode::Ols;
        let mut boot_vce_opts: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype_raw, vrest) = split_word(inner.trim());
                let vtype = vtype_raw.trim_end_matches(',');
                let vrest_clean = vrest.trim().trim_start_matches(',').trim();
                match vtype.to_ascii_lowercase().as_str() {
                    "ols" => vce = VceMode::Ols,
                    "robust" | "r" | "hc1" => vce = VceMode::Robust,
                    "hc2" => vce = VceMode::Hc2,
                    "hc3" => vce = VceMode::Hc3,
                    "bootstrap" | "boot" | "bs" => {
                        boot_vce_opts = Some(vrest_clean.to_string());
                    }
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("regress vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("regress option is not implemented: {opt}"));
            }
        }
        if let Some(bopts) = boot_vce_opts {
            let nocons_str = if noconstant { ", noconstant" } else { "" };
            let bs_spec = if bopts.is_empty() {
                format!(": regress {main}{nocons_str}")
            } else {
                format!(", {bopts}: regress {main}{nocons_str}")
            };
            return self.exec_bootstrap(&bs_spec, quiet);
        }
        let (main_no_weight, weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_weight)?;
        let raw_tokens = split_names(&varlist_str);
        let Some((raw_depvar, raw_rhs_tokens)) = raw_tokens.split_first() else {
            return Err("regress requires a dependent variable".to_string());
        };
        let (eff_depvar, eff_rhs_tokens, ts_temp_map) =
            self.materialize_ts_tokens(raw_depvar, raw_rhs_tokens)?;
        let depvar = eff_depvar.as_str();
        let rhs_tokens = eff_rhs_tokens.as_slice();

        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weight = match weight_clause {
                Some((kind, var_name)) => Some(WeightSpec {
                    kind,
                    col: dataset.column_index(&var_name)?,
                }),
                None => None,
            };
            fit_ols(dataset, depvar, rhs_tokens, &mask, noconstant, vce, weight)
        };
        if let Some(ds) = self.dataset.as_mut() {
            for (tmp_name, _) in &ts_temp_map {
                let _ = ds.drop_variable(tmp_name);
            }
        }
        let mut fitted = fitted?;
        for (tmp_name, orig_name) in &ts_temp_map {
            if fitted.depvar_name == *tmp_name {
                fitted.depvar_name = orig_name.clone();
            }
            for t in &mut fitted.term_names {
                if t == tmp_name {
                    *t = orig_name.clone();
                }
            }
        }

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            if matches!(fitted.vce, VceMode::Ols | VceMode::Oim) {
                println!("      Source |       SS           df       MS      Number of obs   = {:>9}", fitted.n_obs);
                println!("-------------+----------------------------------   R-squared       = {:>9.4}", fitted.r2);
                println!(
                    "       Model | {:>11.4} {:>8} {:>11.4}   Adj R-squared   = {:>9.4}",
                    fitted.mss,
                    fitted.df_m,
                    if fitted.df_m > 0 { fitted.mss / fitted.df_m as f64 } else { 0.0 },
                    fitted.r2_a
                );
                println!(
                    "    Residual | {:>11.4} {:>8} {:>11.4}   Root MSE        = {:>9.4}",
                    fitted.rss,
                    fitted.df_r,
                    if fitted.df_r > 0 { fitted.rss / fitted.df_r as f64 } else { 0.0 },
                    fitted.rmse
                );
                println!("-------------+----------------------------------");
            } else {
                // Robust / cluster VCE: Stata prints a "Linear regression" header
                // with the Wald F test instead of the (meaningless) ANOVA table.
                println!("Linear regression                               Number of obs   = {:>9}", fitted.n_obs);
                if let Some(f) = fitted.f_stat {
                    let p = crate::regression::f_sf(f, fitted.df_m as f64, fitted.df_r as f64);
                    println!(
                        "                                                F({:>3}, {:>6})  = {:>9.2}",
                        fitted.df_m, fitted.df_r, f
                    );
                    println!("                                                Prob > F        = {:>9.4}", p);
                }
                println!("                                                R-squared       = {:>9.4}", fitted.r2);
                println!("                                                Root MSE        = {:>9.4}", fitted.rmse);
                if let VceMode::Cluster(cv) = &fitted.vce {
                    if let Some(g) = fitted.n_clust {
                        println!("(Std. err. adjusted for {g} clusters in {cv})");
                    }
                }
            }
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_areg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut absorb_var: Option<String> = None;
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["absorb", "a", "ab", "abs", "abso", "absor"]) {
                absorb_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "ols" => vce = VceMode::Ols,
                    "robust" | "r" | "hc1" => vce = VceMode::Robust,
                    "hc2" => vce = VceMode::Hc2,
                    "hc3" => vce = VceMode::Hc3,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("areg vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("areg option is not implemented: {opt}"));
            }
        }
        let absvar = absorb_var.ok_or_else(|| "areg requires absorb(varname)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("areg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_areg(dataset, depvar, rhs_tokens, &absvar, &mask, vce)?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Linear regression, absorbing indicators (N = {}, R2 = {:.4}, absorb = {})",
                fitted.n_obs, fitted.r2, absvar
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_qreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut quantile = 0.5_f64;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["quantile", "q"]) {
                let mut q = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| format!("qreg invalid quantile(): {inner}"))?;
                if q > 1.0 && q < 100.0 {
                    q /= 100.0;
                }
                quantile = q;
            } else if parse_paren_option(&opt, &["vce", "level", "wlsiter"]).is_some()
                || opt.eq_ignore_ascii_case("nolog")
            {
                // accepted compatibility options
            } else {
                return Err(format!("qreg option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("qreg requires a dependent variable and at least one regressor".to_string());
        }
        let depvar = &tokens[0];
        let rhs = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_qreg(dataset, depvar, rhs, &mask, quantile)?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Median/Quantile regression (q = {quantile:.2})   Number of obs = {}", fitted.n_obs);
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_rreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut tol = 0.01_f64;
        let mut max_iter = 1000usize;
        let mut genwt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
                tol = inner
                    .parse::<f64>()
                    .map_err(|_| format!("invalid tolerance({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
                max_iter = inner
                    .parse::<usize>()
                    .map_err(|_| format!("invalid iterate({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["genwt", "genweights", "genw"]) {
                genwt = Some(inner);
            } else if opt.eq_ignore_ascii_case("nolog") {
                // accepted
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("rreg option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("rreg requires a dependent variable".to_string());
        };
        let (fitted, wt_cells) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_rreg(dataset, depvar, rhs_tokens, &mask, tol, max_iter)?
        };
        if let Some(wt_var) = genwt {
            self.dataset
                .as_mut()
                .unwrap()
                .add_variable(wt_var, VariableType::Double, wt_cells)?;
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Robust regression (N = {})", fitted.n_obs);
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_ivregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (est_word, after_est) = split_word(rest.trim());
        if !est_word.eq_ignore_ascii_case("2sls") {
            return Err(format!("ivregress estimator '{est_word}' is not implemented (use 2sls)"));
        }
        let (main, options) = split_comma(after_est.trim());
        let mut noconstant = false;
        let mut small = false;
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "unadjusted" | "ols" => vce = VceMode::Ols,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("ivregress vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("ivregress option is not implemented: {opt}"));
            }
        }
        let (main_spec, qualifiers) = split_qualifiers(main)?;
        let open = main_spec
            .find('(')
            .ok_or_else(|| "ivregress requires (endog = instruments)".to_string())?;
        let close = main_spec
            .rfind(')')
            .ok_or_else(|| "ivregress missing ')' in (endog = instruments)".to_string())?;
        let before_paren = main_spec[..open].trim();
        let after_paren = main_spec[close + 1..].trim();
        let inside_paren = main_spec[open + 1..close].trim();
        let eq_pos = inside_paren
            .find('=')
            .ok_or_else(|| "ivregress (endog = instruments) requires '='".to_string())?;
        let endog_tokens = split_names(inside_paren[..eq_pos].trim());
        let instr_tokens = split_names(inside_paren[eq_pos + 1..].trim());
        let mut head_tokens = split_names(before_paren);
        head_tokens.extend(split_names(after_paren));
        let Some((depvar, exog_tokens)) = head_tokens.split_first() else {
            return Err("ivregress requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_ivregress_2sls(
                dataset,
                depvar,
                exog_tokens,
                &endog_tokens,
                &instr_tokens,
                &mask,
                noconstant,
                vce,
                small,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Instrumental variables 2SLS regression (N = {})", fitted.n_obs);
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_xtreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("fe") {
                is_fe = true;
            } else if opt.eq_ignore_ascii_case("re") {
                is_fe = false;
            } else if opt.eq_ignore_ascii_case("theta") || opt.eq_ignore_ascii_case("sa") {
                // accepted xtreg, re options
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "conventional" | "ols" => vce = VceMode::Ols,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("xtreg vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("xtreg option is not implemented: {opt}"));
            }
        }
        let panel_var = self
            .panel_var
            .clone()
            .ok_or_else(|| "must xtset data before xtreg".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("xtreg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            if is_fe {
                crate::regression::fit_xtreg_fe(dataset, depvar, rhs_tokens, &panel_var, &mask, vce)?
            } else {
                crate::regression::fit_xtreg_re(dataset, depvar, rhs_tokens, &panel_var, &mask, vce)?
            }
        };
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("xtreg".to_string()));
        self.e_results.insert(
            "model".to_string(),
            Cell::String(if is_fe { "fe" } else { "re" }.to_string()),
        );
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        if !quiet {
            println!(
                "xtreg ({}) N = {}, R2 = {:.4}",
                if is_fe { "fe" } else { "re" },
                fitted.n_obs,
                fitted.r2
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if is_fe && fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_zip(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut infl_spec: Option<String> = None;
        let mut use_probit = false;
        let mut count_nocons = false;
        let mut show_irr = false;
        let mut offset_var: Option<(String, bool)> = None;
        let mut vce = VceMode::Oim;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["inflate", "inf"]) {
                infl_spec = Some(inner);
            } else if opt.eq_ignore_ascii_case("probit") {
                use_probit = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                count_nocons = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                show_irr = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some((inner.trim().to_string(), true));
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some((inner.trim().to_string(), false));
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("zip option is not implemented: {opt}"));
            }
        }
        let infl_raw = infl_spec.ok_or_else(|| "zip requires inflate(varlist | _cons)".to_string())?;
        let (infl_vars_str, infl_opts) = split_comma(&infl_raw);
        let infl_nocons = split_option_tokens(infl_opts)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("noconstant") || o.eq_ignore_ascii_case("nocons"));
        let infl_tokens: Vec<String> = if infl_vars_str.trim().eq_ignore_ascii_case("_cons") {
            Vec::new()
        } else {
            split_names(infl_vars_str)
        };

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("zip requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (c_names, c_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (i_names, i_terms) = expand_rhs_design(dataset, &infl_tokens, &row_indices)?;
            fit_zip_mle(
                dataset,
                depvar_col,
                depvar_name,
                c_names,
                c_terms,
                count_nocons,
                i_names,
                i_terms,
                infl_nocons,
                &row_indices,
                use_probit,
                offset_col,
                offset_is_log,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Zero-inflated Poisson regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_irr { Some("IRR") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_truncreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut ll_limit: Option<f64> = None;
        let mut ul_limit: Option<f64> = None;
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
                let env = self.scalar_env();
                ll_limit = evaluate(inner.trim(), &env)?.as_number();
            } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
                let env = self.scalar_env();
                ul_limit = evaluate(inner.trim(), &env)?.as_number();
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("truncreg option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("truncreg requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_truncreg_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                ll_limit,
                ul_limit,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Truncated regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(&fitted, &fitted.depvar_name, None, None, self.level);
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_zinb(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut infl_spec: Option<String> = None;
        let mut use_probit = false;
        let mut count_nocons = false;
        let mut show_irr = false;
        let mut offset_var: Option<(String, bool)> = None;
        let mut vce = VceMode::Oim;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["inflate", "inf"]) {
                infl_spec = Some(inner);
            } else if opt.eq_ignore_ascii_case("probit") {
                use_probit = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                count_nocons = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                show_irr = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some((inner.trim().to_string(), true));
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some((inner.trim().to_string(), false));
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("zip")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("zinb option is not implemented: {opt}"));
            }
        }
        let infl_raw =
            infl_spec.ok_or_else(|| "zinb requires inflate(varlist | _cons)".to_string())?;
        let (infl_vars_str, infl_opts) = split_comma(&infl_raw);
        let infl_nocons = split_option_tokens(infl_opts)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("noconstant") || o.eq_ignore_ascii_case("nocons"));
        let infl_tokens: Vec<String> = if infl_vars_str.trim().eq_ignore_ascii_case("_cons") {
            Vec::new()
        } else {
            split_names(infl_vars_str)
        };

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("zinb requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (c_names, c_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (i_names, i_terms) = expand_rhs_design(dataset, &infl_tokens, &row_indices)?;
            fit_zinb_mle(
                dataset,
                depvar_col,
                depvar_name,
                c_names,
                c_terms,
                count_nocons,
                i_names,
                i_terms,
                infl_nocons,
                &row_indices,
                use_probit,
                offset_col,
                offset_is_log,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Zero-inflated negative binomial regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_irr { Some("IRR") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_mvreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let Some(eq_pos) = find_top_level_char(&spec_str, '=') else {
            return Err("mvreg requires 'depvars = indepvars'".to_string());
        };
        let deps = spec_str[..eq_pos].trim();
        let rhs = spec_str[eq_pos + 1..].trim();
        let mut noconstant = false;
        let mut corr = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("corr") {
                corr = true;
            } else if opt.eq_ignore_ascii_case("notable")
                || opt.eq_ignore_ascii_case("noheader")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("mvreg option is not implemented: {opt}"));
            }
        }
        let eq_part = if noconstant {
            format!("({deps} = {rhs}, noconstant)")
        } else {
            format!("({deps} = {rhs})")
        };
        let mut qual_str = String::new();
        if let Some(ref cond) = qualifiers.condition {
            qual_str.push_str(&format!(" if {cond}"));
        }
        if let Some(ref in_r) = qualifiers.in_range {
            qual_str.push_str(&format!(" in {in_r}"));
        }
        let corr_opt = if corr { " corr" } else { "" };
        let sureg_cmd = format!("{eq_part}{qual_str}, small dfk{corr_opt}");
        self.exec_sureg(&sureg_cmd, quiet)?;
        self.e_results
            .insert("cmd".to_string(), Cell::String("mvreg".to_string()));
        if let Some(ref mut reg) = self.last_regression {
            reg.extra_e
                .insert("cmd".to_string(), Cell::String("mvreg".to_string()));
        }
        Ok(())
    }

    pub(super) fn exec_binary_mle(&mut self, rest: &str, quiet: bool, kind: ModelKind) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut or_display = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("or") {
                or_display = true;
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else if opt.eq_ignore_ascii_case("nolog") {
                // accepted display option (no iteration log is printed)
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("model requires a dependent variable".to_string());
        };
        if matches!(weight_raw, Some((WeightKind::AWeight, _))) {
            return Err(crate::errors::rc_err(101, "aweights not allowed"));
        }
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            fit_binary_mle(dataset, depvar, rhs_tokens, &mask, noconstant, vce, kind, weights)?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let label = if kind == ModelKind::Logit { "Logistic" } else { "Probit" };
            println!(
                "{label} regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if or_display && kind == ModelKind::Logit { Some("Odds ratio") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_poisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut irr = false;
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        let mut offset_is_log = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                irr = true;
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted display options
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some(inner);
                offset_is_log = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
                offset_is_log = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("poisson option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("poisson requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_poisson_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
                weights,
                offset_col,
                offset_is_log,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Poisson regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_ologit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut or_mode = false;
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("or") {
                or_mode = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("ologit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("ologit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_ologit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                vce,
                weights,
                offset_col,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Ordered logistic regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if or_mode { Some("Odds ratio") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_mlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut rrr = false;
        let mut base_outcome_opt: Option<f64> = None;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("rrr") {
                rrr = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) =
                parse_paren_option(&opt, &["baseoutcome", "base", "b", "basecategory"])
            {
                base_outcome_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| format!("invalid baseoutcome({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("mlogit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("mlogit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            fit_mlogit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                base_outcome_opt,
                vce,
                weights,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Multinomial logistic regression (N = {}, Base outcome = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.base_outcome.unwrap_or(0.0),
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if rrr { Some("RRR") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_nbreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut irr = false;
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        let mut offset_is_log = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                irr = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some(inner);
                offset_is_log = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
                offset_is_log = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("nbreg option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("nbreg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_nbreg_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
                weights,
                offset_col,
                offset_is_log,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Negative binomial regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_tobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        let mut ll_limit: Option<Option<f64>> = None; // Some(None) => min(y), Some(Some(v)) => v
        let mut ul_limit: Option<Option<f64>> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("ll") {
                ll_limit = Some(None);
            } else if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
                let v = if inner.trim().is_empty() {
                    None
                } else {
                    Some(
                        inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| format!("invalid ll({inner})"))?,
                    )
                };
                ll_limit = Some(v);
            } else if opt.eq_ignore_ascii_case("ul") {
                ul_limit = Some(None);
            } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
                let v = if inner.trim().is_empty() {
                    None
                } else {
                    Some(
                        inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| format!("invalid ul({inner})"))?,
                    )
                };
                ul_limit = Some(v);
            } else if opt.eq_ignore_ascii_case("nolog") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("tobit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("tobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let resolved_ll = match ll_limit {
                Some(Some(v)) => Some(v),
                Some(None) => row_indices
                    .iter()
                    .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
                    .reduce(f64::min),
                None => None,
            };
            let resolved_ul = match ul_limit {
                Some(Some(v)) => Some(v),
                Some(None) => row_indices
                    .iter()
                    .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
                    .reduce(f64::max),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            fit_tobit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                resolved_ll,
                resolved_ul,
                vce,
                weights,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Tobit regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(&fitted, &fitted.depvar_name, None, None, self.level);
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_heckman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut twostep = false;
        let mut vce = VceMode::Oim;
        let mut select_spec: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("twostep") || opt.eq_ignore_ascii_case("two") {
                twostep = true;
            } else if opt.eq_ignore_ascii_case("mle")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("first")
                || opt.eq_ignore_ascii_case("noskip")
            {
                // accepted
            } else if let Some(inner) = parse_paren_option(&opt, &["select", "sel"]) {
                select_spec = Some(inner);
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("heckman option is not implemented: {opt}"));
            }
        }
        let sel_str = select_spec.ok_or_else(|| "heckman requires select(...)".to_string())?;
        let (sel_main, _) = split_comma(&sel_str);
        let (sel_dep_opt, sel_rhs_str) = if let Some(eq_pos) = sel_main.find('=') {
            (Some(sel_main[..eq_pos].trim().to_string()), sel_main[eq_pos + 1..].trim())
        } else {
            (None, sel_main.trim())
        };
        let z_tokens = split_names(sel_rhs_str);

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("heckman requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let sel_depvar_col = match &sel_dep_opt {
                Some(sd) => Some(dataset.column_index(sd)?),
                None => None,
            };
            let (x_term_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_term_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            fit_heckman(
                dataset,
                depvar_col,
                depvar_name,
                x_term_names,
                x_terms,
                sel_depvar_col,
                z_term_names,
                z_terms,
                &row_indices,
                noconstant,
                twostep,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Heckman selection model (N = {}, Selected = {}, Log likelihood = {:.4})",
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_selected")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(f64::NAN)
            );
            print_coef_table(&fitted, &fitted.depvar_name, None, None, self.level);
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_mixed(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(bar_pos) = rest.find("||") else {
            return Err("mixed requires '|| groupvar:' random-effects specification".to_string());
        };
        let fe_part = rest[..bar_pos].trim();
        let re_and_opts = rest[bar_pos + 2..].trim();
        let (re_part, options) = split_comma(re_and_opts);
        let mut noconstant = false;
        let mut re_noconstant = false;
        let mut reml = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("reml") {
                reml = true;
            } else if opt.eq_ignore_ascii_case("mle")
                || opt.eq_ignore_ascii_case("ml")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("variance")
                || opt.eq_ignore_ascii_case("stddeviations")
                || parse_paren_option(&opt, &["cov", "covariance"]).is_some()
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                re_noconstant = true;
            } else {
                return Err(format!("mixed option is not implemented: {opt}"));
            }
        }
        let (fe_main, fe_opts) = split_comma(fe_part);
        for opt in split_option_tokens(fe_opts) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            }
        }
        let Some(colon_pos) = re_part.find(':') else {
            return Err("mixed random-effects part requires 'groupvar: [varlist]'".to_string());
        };
        let group_var = re_part[..colon_pos].trim();
        let re_rhs_str = re_part[colon_pos + 1..].trim();
        let z_tokens = split_names(re_rhs_str);

        let (varlist_str, qualifiers) = split_qualifiers(fe_main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, x_tokens)) = tokens.split_first() else {
            return Err("mixed requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let group_col = dataset.column_index(group_var)?;
            let (x_term_names, x_terms) = expand_rhs_design(dataset, x_tokens, &row_indices)?;
            let (z_term_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            fit_mixed(
                dataset,
                depvar_col,
                depvar_name,
                x_term_names,
                x_terms,
                group_col,
                z_term_names,
                z_terms,
                &row_indices,
                noconstant,
                re_noconstant,
                reml,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Mixed-effects {} regression (N = {}, Groups = {}, Log likelihood = {:.4})",
                if reml { "REML" } else { "ML" },
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_g")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_oprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("oprobit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("oprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_oprobit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                vce,
                weights,
                offset_col,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Ordered probit regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            print_coef_table(&fitted, &fitted.depvar_name, None, None, self.level);
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_glm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut family = "gaussian".to_string();
        let mut link: Option<String> = None;
        let mut noconstant = false;
        let mut eform = false;
        let mut vce = VceMode::Oim;
        let mut vce_opt_str = String::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["family", "fam", "f"]) {
                family = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["link", "l"]) {
                link = Some(inner.trim().to_ascii_lowercase());
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("eform") {
                eform = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("ml") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
                vce_opt_str = "vce(robust)".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner.clone());
                vce_opt_str = format!("vce(cluster {inner})");
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" | "eim" => vce = VceMode::Oim,
                    "robust" | "r" => {
                        vce = VceMode::Robust;
                        vce_opt_str = "vce(robust)".to_string();
                    }
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        vce = VceMode::Cluster(cvar.to_string());
                        vce_opt_str = format!("vce(cluster {cvar})");
                    }
                    other => return Err(format!("glm vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("glm option is not implemented: {opt}"));
            }
        }
        let fam_norm = match family.as_str() {
            "g" | "gau" | "gaus" | "gauss" | "gaussian" | "normal" => "gaussian",
            "b" | "bin" | "binom" | "binomial" | "bernoulli" => "binomial",
            "p" | "poi" | "pois" | "poisson" => "poisson",
            "gam" | "gamma" => "gamma",
            other => return Err(format!("glm family({other}) is not implemented")),
        };
        let eff_link = link.unwrap_or_else(|| match fam_norm {
            "gaussian" => "identity".to_string(),
            "binomial" => "logit".to_string(),
            "poisson" | "gamma" => "log".to_string(),
            _ => "identity".to_string(),
        });
        let nocons_str = if noconstant { " noconstant" } else { "" };
        match (fam_norm, eff_link.as_str()) {
            ("gaussian", "identity" | "id" | "i") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_regress(&cmd, quiet)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("binomial", "logit" | "logi") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_binary_mle(&cmd, quiet, ModelKind::Logit)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("binomial", "probit" | "prob") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_binary_mle(&cmd, quiet, ModelKind::Probit)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("poisson", "log") => {
                let eform_s = if eform { " irr" } else { "" };
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}{eform_s}");
                self.exec_poisson(&cmd, quiet)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("gamma", "log") => {
                let (main_no_w, _) = split_weight_clause(main)?;
                let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
                let tokens = split_names(&varlist_str);
                let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                    return Err("glm requires a dependent variable".to_string());
                };
                let fitted = {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mask = self.selected_mask(dataset, &qualifiers)?;
                    let row_indices: Vec<usize> = mask
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                        .collect();
                    let depvar_col = dataset.column_index(depvar)?;
                    let depvar_name = dataset.variables[depvar_col].name.clone();
                    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
                    fit_glm_gamma_log(
                        dataset,
                        depvar_col,
                        depvar_name,
                        term_names,
                        terms,
                        &row_indices,
                        noconstant,
                        vce,
                    )?
                };
                self.e_results = fitted.to_e_results();
                self.b_coefs = Some(fitted.coef_map());
                self.se_coefs = Some(fitted.se_map());
                self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
                if !quiet {
                    println!("Generalized linear model (family=gamma, link=log, N = {})", fitted.n_obs);
                    print_coef_table(
                        &fitted,
                        &fitted.depvar_name,
                        None,
                        if eform { Some("exp(b)") } else { None },
                        self.level,
                    );
                }
                self.last_regression = Some(fitted);
                Ok(())
            }
            (f, l) => Err(format!("glm family({f}) link({l}) is not implemented")),
        }
    }

    pub(super) fn exec_newey(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut lag_opt: Option<usize> = None;
        let mut noconstant = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lag", "lags"]) {
                lag_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid lag({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("newey option is not implemented: {opt}"));
            }
        }
        let lag = lag_opt.ok_or_else(|| "newey requires lag(#)".to_string())?;
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before newey)".to_string())?;
        let pname = self.panel_var.clone();

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("newey requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let time_col = dataset.column_index(&tname)?;
            let panel_col = match pname {
                Some(ref pv) => Some(dataset.column_index(pv)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some(WeightSpec {
                    kind,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_newey(
                dataset,
                depvar,
                rhs_tokens,
                &mask,
                time_col,
                panel_col,
                lag,
                noconstant,
                weight,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Regression with Newey-West standard errors (N = {}, Maximum lag = {lag})",
                fitted.n_obs
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_xtlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut ivar_opt: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut vce = VceMode::Oim;
        let mut show_or = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("fe") {
                is_fe = true;
            } else if opt.eq_ignore_ascii_case("or") {
                show_or = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i", "group"]) {
                ivar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset"]) {
                offset_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("xtlogit option is not implemented: {opt}"));
            }
        }
        if !is_fe {
            return Err("xtlogit currently supports the fe option (conditional fixed-effects logit)".to_string());
        }
        let ivar = ivar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| "must xtset data or specify i(varname) before xtlogit".to_string())?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("xtlogit requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let mut fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let offset_col = match offset_var {
                Some(ref ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some((kind, dataset.column_index(wvar)?)),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_clogit(
                dataset,
                depvar_col,
                depvar_name,
                group_col,
                ivar.clone(),
                term_names,
                terms,
                &row_indices,
                offset_col,
                weight,
                vce,
            )?
        };
        fitted
            .extra_e
            .insert("cmd".to_string(), Cell::String("xtlogit".to_string()));
        fitted
            .extra_e
            .insert("model".to_string(), Cell::String("fe".to_string()));
        fitted
            .extra_e
            .insert("ivar".to_string(), Cell::String(ivar));
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Conditional fixed-effects logistic regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_or { Some("Odds ratio") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_xtpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut ivar_opt: Option<String> = None;
        let mut offset_var: Option<(String, bool)> = None;
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        let mut show_irr = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("fe") {
                is_fe = true;
            } else if opt.eq_ignore_ascii_case("re") || opt.eq_ignore_ascii_case("nolog") {
                // accepted (re is default)
            } else if opt.eq_ignore_ascii_case("irr") {
                show_irr = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i", "group"]) {
                ivar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some((inner.trim().to_string(), true));
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some((inner.trim().to_string(), false));
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // accepted
            } else {
                return Err(format!("xtpoisson option is not implemented: {opt}"));
            }
        }
        let ivar = ivar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| "must xtset data or specify i(varname) before xtpoisson".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("xtpoisson requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            if is_fe {
                fit_xtpoisson_fe(
                    dataset,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar,
                    term_names,
                    terms,
                    &row_indices,
                    offset_col,
                    offset_is_log,
                    vce,
                )?
            } else {
                fit_xtpoisson_re(
                    dataset,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar,
                    term_names,
                    terms,
                    &row_indices,
                    noconstant,
                    offset_col,
                    offset_is_log,
                )?
            }
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let title = if is_fe {
                "Conditional fixed-effects Poisson regression"
            } else {
                "Random-effects Poisson regression"
            };
            println!(
                "{title} (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_irr { Some("IRR") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_prais(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut corc = false;
        let mut twostep = false;
        let mut noconstant = false;
        let mut rhotype = "regress".to_string();
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("corc") {
                corc = true;
            } else if opt.eq_ignore_ascii_case("twostep") {
                twostep = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["rhotype"]) {
                rhotype = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, _) = split_word(inner.trim());
                if vtype.eq_ignore_ascii_case("robust") || vtype.eq_ignore_ascii_case("r") {
                    vce = VceMode::Robust;
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("log")
                || parse_paren_option(&opt, &["level", "l", "iterate", "tol", "tolerance"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("prais option is not implemented: {opt}"));
            }
        }
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before prais)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("prais requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(depvar)?;
            let time_col = dataset.column_index(&tname)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_prais(
                dataset,
                depvar_col,
                depvar.clone(),
                term_names,
                terms,
                &row_indices,
                time_col,
                corc,
                twostep,
                noconstant,
                &rhotype,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let label = if corc { "Cochrane-Orcutt" } else { "Prais-Winsten" };
            let rho = fitted
                .extra_e
                .get("rho")
                .and_then(Cell::as_number)
                .unwrap_or(0.0);
            println!("{label} AR(1) regression (N = {}, rho = {rho:.6})", fitted.n_obs);
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_sureg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut isure = false;
        let mut dfk = false;
        let mut dfk2 = false;
        let mut small = false;
        let mut show_corr = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("isure") {
                isure = true;
            } else if opt.eq_ignore_ascii_case("dfk") {
                dfk = true;
            } else if opt.eq_ignore_ascii_case("dfk2") {
                dfk2 = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else if opt.eq_ignore_ascii_case("corr") {
                show_corr = true;
            } else if opt.eq_ignore_ascii_case("notable")
                || opt.eq_ignore_ascii_case("noheader")
                || opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l", "iterate", "tolerance"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("sureg option is not implemented: {opt}"));
            }
        }

        // Parse parenthesized equation blocks `(eq1) (eq2) ...` and trailing `if`/`in`
        let mut raw_eqs: Vec<String> = Vec::new();
        let mut tail_start = 0usize;
        let chars: Vec<(usize, char)> = main.char_indices().collect();
        let mut ci = 0usize;
        while ci < chars.len() {
            while ci < chars.len() && chars[ci].1.is_whitespace() {
                ci += 1;
            }
            if ci >= chars.len() || chars[ci].1 != '(' {
                if ci < chars.len() {
                    tail_start = chars[ci].0;
                } else {
                    tail_start = main.len();
                }
                break;
            }
            let open_byte = chars[ci].0;
            let mut depth = 0usize;
            while ci < chars.len() {
                if chars[ci].1 == '(' {
                    depth += 1;
                } else if chars[ci].1 == ')' {
                    depth -= 1;
                    if depth == 0 {
                        let close_byte = chars[ci].0;
                        raw_eqs.push(main[open_byte + 1..close_byte].trim().to_string());
                        ci += 1;
                        tail_start = if ci < chars.len() { chars[ci].0 } else { main.len() };
                        break;
                    }
                }
                ci += 1;
            }
        }
        if raw_eqs.is_empty() {
            return Err("sureg requires one or more parenthesized equations".to_string());
        }
        let (_, qualifiers) = split_qualifiers(main[tail_start..].trim())?;

        let (fitted, sigma, chi2_bp, df_bp) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();

            let mut eq_specs: Vec<SuregEqSpec> = Vec::new();
            for raw in &raw_eqs {
                let (eq_body, eq_opts) = split_comma(raw);
                let eq_nocons = split_option_tokens(eq_opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("noconstant") || o.eq_ignore_ascii_case("nocons"));
                let (explicit_name, vars_part) = if let Some(cpos) = eq_body.find(':') {
                    (Some(eq_body[..cpos].trim().to_string()), eq_body[cpos + 1..].trim())
                } else {
                    (None, eq_body.trim())
                };
                if let Some(eq_pos) = vars_part.find('=') {
                    // Shorthand `(dep1 dep2 = indepvars)`
                    let deps = split_names(vars_part[..eq_pos].trim());
                    let rhs = split_names(vars_part[eq_pos + 1..].trim());
                    for dep in deps {
                        let dep_col = dataset.column_index(&dep)?;
                        let (tnames, terms) = expand_rhs_design(dataset, &rhs, &row_indices)?;
                        eq_specs.push(SuregEqSpec {
                            eq_name: dep,
                            depvar_col: dep_col,
                            term_names: tnames,
                            terms,
                            noconstant: eq_nocons,
                        });
                    }
                } else {
                    let toks = split_names(vars_part);
                    let Some((dep, rhs)) = toks.split_first() else {
                        return Err(format!("invalid sureg equation: ({raw})"));
                    };
                    let dep_col = dataset.column_index(dep)?;
                    let (tnames, terms) = expand_rhs_design(dataset, rhs, &row_indices)?;
                    eq_specs.push(SuregEqSpec {
                        eq_name: explicit_name.unwrap_or_else(|| dep.clone()),
                        depvar_col: dep_col,
                        term_names: tnames,
                        terms,
                        noconstant: eq_nocons,
                    });
                }
            }
            fit_sureg(dataset, eq_specs, &row_indices, isure, dfk, dfk2, small)?
        };

        let m = sigma.len();
        let eq_names: Vec<String> = fitted
            .extra_e
            .get("eqnames")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                _ => None,
            })
            .unwrap_or_else(|| (0..m).map(|i| format!("eq{}", i + 1)).collect());
        let sigma_mat = StataMatrix {
            rows: m,
            cols: m,
            data: sigma.into_iter().flatten().collect(),
            row_names: eq_names.clone(),
            col_names: eq_names,
            row_eqs: vec![String::new(); m],
            col_eqs: vec![String::new(); m],
        };

        self.e_results = fitted.to_e_results();
        self.e_matrices.insert("Sigma".to_string(), sigma_mat);
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Seemingly unrelated regression (N = {}, Equations = {m})", fitted.n_obs);
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>20} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
            if show_corr && df_bp > 0 {
                let p_bp = chi2_sf(chi2_bp, df_bp as f64);
                println!("Breusch-Pagan test of independence: chi2({df_bp}) = {chi2_bp:.3}, Pr = {p_bp:.4}");
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_clogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut group_var: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut vce = VceMode::Oim;
        let mut show_or = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["group", "gr", "strata"]) {
                group_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset"]) {
                offset_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("or") {
                show_or = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("nonest")
                || opt.eq_ignore_ascii_case("collinear")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("clogit option is not implemented: {opt}"));
            }
        }

        // Replay existing clogit estimates if no varlist given (e.g., `clogit, or`)
        if main.trim().is_empty() {
            if let Some(ref fitted) = self.last_regression {
                if fitted.kind == ModelKind::Clogit {
                    self.r_matrices
                        .insert("table".to_string(), build_r_table(fitted));
                    if !quiet {
                        println!(
                            "Conditional (fixed-effects) logistic regression (N = {}, Log likelihood = {:.6})",
                            fitted.n_obs,
                            fitted.ll.unwrap_or(0.0)
                        );
                        for (idx, name) in fitted.param_names().iter().enumerate() {
                            let (c, s) = if show_or {
                                let orv = fitted.coefs[idx].exp();
                                (orv, orv * fitted.ses[idx])
                            } else {
                                (fitted.coefs[idx], fitted.ses[idx])
                            };
                            println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
                        }
                    }
                    return Ok(());
                }
            }
            return Err("last estimates not found".to_string());
        }

        let gvar = group_var.ok_or_else(|| "clogit requires group(varname)".to_string())?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("clogit requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&gvar)?;
            let offset_col = match offset_var {
                Some(ref ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some((kind, dataset.column_index(wvar)?)),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_clogit(
                dataset,
                depvar_col,
                depvar_name,
                group_col,
                gvar,
                term_names,
                terms,
                &row_indices,
                offset_col,
                weight,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Conditional (fixed-effects) logistic regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_or { Some("Odds ratio") } else { None },
                self.level,
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_melogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (fe_part, re_and_opts) = rest
            .split_once("||")
            .ok_or_else(|| "melogit requires random-effects equation: melogit y x || group:".to_string())?;
        let (re_part, options) = split_comma(re_and_opts);
        let group_var = re_part
            .split(':')
            .next()
            .unwrap_or("")
            .trim()
            .to_string();
        if group_var.is_empty() {
            return Err("melogit requires a group variable before ':'".to_string());
        }
        let mut vce = VceMode::Oim;
        let mut show_or = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "or" {
                show_or = true;
            } else if low == "robust" || low == "r" {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vt, vr) = split_word(inner.trim());
                match vt.to_ascii_lowercase().as_str() {
                    "oim" | "conventional" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vr.trim().to_string()),
                    other => return Err(format!("melogit vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["intpoints", "intmethod", "level", "covariance"]).is_some()
                || low == "nolog"
                || low == "nofvlabel"
            {
                // accepted
            } else {
                return Err(format!("melogit option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(fe_part.trim())?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("melogit requires a dependent variable".to_string());
        };
        let (fitted, n_g, var_u, se_var_u) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_melogit(ds, depvar, rhs_tokens, &group_var, &mask, vce)?
        };
        if !quiet {
            println!(
                "Mixed-effects logistic regression    Number of obs = {}, Groups = {}, LL = {:.4}",
                fitted.n_obs,
                n_g,
                fitted.ll.unwrap_or(f64::NAN)
            );
            for (i, name) in fitted.term_names.iter().enumerate() {
                let b = fitted.coefs[i];
                let se = fitted.ses[i];
                if show_or {
                    println!("  {:14} | OR = {:10.6}  SE = {:10.6}", name, b.exp(), b.exp() * se);
                } else {
                    println!("  {:14} | {:10.6}  {:10.6}", name, b, se);
                }
            }
            let c_idx = fitted.coefs.len() - 1;
            println!("  {:14} | {:10.6}  {:10.6}", "_cons", fitted.coefs[c_idx], fitted.ses[c_idx]);
            println!("  {group_var}: var(_cons) = {var_u:.6}  (SE = {se_var_u:.6})");
        }
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("melogit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_mepoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (fe_part, re_and_opts) = rest
            .split_once("||")
            .ok_or_else(|| "mepoisson requires random-effects equation: mepoisson y x || group:".to_string())?;
        let (fe_main, fe_opts) = split_comma(fe_part);
        let (re_part, re_opts) = split_comma(re_and_opts);
        let group_var = re_part
            .split(':')
            .next()
            .unwrap_or("")
            .trim()
            .to_string();
        if group_var.is_empty() {
            return Err("mepoisson requires a group variable before ':'".to_string());
        }
        let mut vce = VceMode::Oim;
        let mut show_irr = false;
        let mut offset_var: Option<String> = None;
        let mut offset_is_log = false;
        for opts_src in [fe_opts, re_opts] {
            for opt in split_option_tokens(opts_src) {
                let low = opt.to_ascii_lowercase();
                if low == "irr" {
                    show_irr = true;
                } else if low == "robust" || low == "r" {
                    vce = VceMode::Robust;
                } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                    offset_var = Some(inner.trim().to_string());
                    offset_is_log = true;
                } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                    offset_var = Some(inner.trim().to_string());
                    offset_is_log = false;
                } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                    let (vt, vr) = split_word(inner.trim());
                    match vt.to_ascii_lowercase().as_str() {
                        "oim" | "conventional" => vce = VceMode::Oim,
                        "robust" | "r" => vce = VceMode::Robust,
                        "cluster" | "cl" => vce = VceMode::Cluster(vr.trim().to_string()),
                        other => return Err(format!("mepoisson vce({other}) is not implemented")),
                    }
                } else if parse_paren_option(&opt, &["intpoints", "intmethod", "level", "covariance"]).is_some()
                    || low == "nolog"
                    || low == "nofvlabel"
                {
                    // accepted
                } else {
                    return Err(format!("mepoisson option is not implemented: {opt}"));
                }
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(fe_main.trim())?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("mepoisson requires a dependent variable".to_string());
        };
        let (fitted, n_g, var_u, se_var_u) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_mepoisson(
                ds,
                depvar,
                rhs_tokens,
                &group_var,
                &mask,
                vce,
                offset_var.as_deref(),
                offset_is_log,
            )?
        };
        if !quiet {
            println!(
                "Mixed-effects Poisson regression    Number of obs = {}, Groups = {}, LL = {:.5}",
                fitted.n_obs,
                n_g,
                fitted.ll.unwrap_or(f64::NAN)
            );
            for (i, name) in fitted.term_names.iter().enumerate() {
                let b = fitted.coefs[i];
                let se = fitted.ses[i];
                if show_irr {
                    println!("  {:14} | IRR = {:10.6}  SE = {:10.6}", name, b.exp(), b.exp() * se);
                } else {
                    println!("  {:14} | {:10.6}  {:10.6}", name, b, se);
                }
            }
            let c_idx = fitted.coefs.len() - 1;
            println!("  {:14} | {:10.6}  {:10.6}", "_cons", fitted.coefs[c_idx], fitted.ses[c_idx]);
            println!("  {group_var}: var(_cons) = {var_u:.7}  (SE = {se_var_u:.7})");
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.last_regression = Some(fitted);
        Ok(())
    }

    pub(super) fn exec_xtivreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let panel_var = self
            .panel_var
            .clone()
            .ok_or_else(|| "panel variable not set; use xtset".to_string())?;
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "fe" {
                is_fe = true;
            } else if low == "first" || low == "regress" {
                // accepted
            } else {
                return Err(format!("xtivreg option is not implemented: {opt} (supported: fe)"));
            }
        }
        if !is_fe {
            return Err("xtivreg currently requires the fe option".to_string());
        }
        let open = main
            .find('(')
            .ok_or_else(|| "xtivreg requires (endog = instruments)".to_string())?;
        let close = main
            .rfind(')')
            .ok_or_else(|| "unclosed '(' in xtivreg".to_string())?;
        let before = main[..open].trim();
        let inside = main[open + 1..close].trim();
        let after = main[close + 1..].trim();
        let (endog_str, instr_str) = inside
            .split_once('=')
            .ok_or_else(|| "xtivreg requires '=' inside (endog = instruments)".to_string())?;
        let (_, qualifiers) = split_qualifiers(after)?;
        let before_tokens = split_names(before);
        let Some((depvar, exog_tokens)) = before_tokens.split_first() else {
            return Err("xtivreg requires a dependent variable".to_string());
        };
        let endog_tokens = split_names(endog_str);
        let instr_tokens = split_names(instr_str);
        if endog_tokens.is_empty() || instr_tokens.is_empty() {
            return Err("xtivreg requires endogenous variables and instruments".to_string());
        }

        let (fitted, n_g, sigma_u, sigma_e, rho) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_xtivreg_fe(
                ds,
                depvar,
                exog_tokens,
                &endog_tokens,
                &instr_tokens,
                &panel_var,
                &mask,
            )?
        };
        if !quiet {
            println!(
                "Fixed-effects (within) IV regression   Obs = {}, Groups = {}, sigma_u = {:.6}, sigma_e = {:.6}, rho = {:.6}",
                fitted.n_obs, n_g, sigma_u, sigma_e, rho
            );
            for (i, name) in fitted.term_names.iter().enumerate() {
                println!("  {:14} | {:11.7}  {:10.7}", name, fitted.coefs[i], fitted.ses[i]);
            }
            let ci = fitted.coefs.len() - 1;
            println!("  {:14} | {:11.7}  {:10.7}", "_cons", fitted.coefs[ci], fitted.ses[ci]);
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.last_regression = Some(fitted);
        Ok(())
    }
}
