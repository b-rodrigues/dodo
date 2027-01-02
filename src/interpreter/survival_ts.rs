use super::*;
use crate::output::println;

impl Interpreter {

    pub(super) fn exec_stset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut fail_var: Option<String> = None;
        let mut fail_vals: Option<Vec<f64>> = None;
        let mut enter_var: Option<String> = None;
        let mut origin_var: Option<String> = None;
        let mut scale = 1.0f64;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["failure", "failur", "failu", "fail", "fai", "fa", "f"],
            ) {
                let inner_t = inner.trim();
                if inner_t.is_empty() {
                    return Err(rc_err(198, "failure() requires a variable name"));
                }
                let eq_pos = inner_t.find(|c: char| matches!(c, '=' | '!' | '<' | '>' | '~'));
                if let Some(p) = eq_pos {
                    let op_end = if inner_t[p..].starts_with("==") { p + 2 } else { p + 1 };
                    if !inner_t[p..op_end].chars().all(|c| c == '=') {
                        return Err(rc_err(198, format!("invalid failure({inner_t}): only = or == numlist is allowed")));
                    }
                    let vname = inner_t[..p].trim();
                    if vname.is_empty() {
                        return Err(rc_err(198, format!("invalid failure({inner_t}): variable name required")));
                    }
                    fail_var = Some(vname.to_string());
                    let rhs = inner_t[op_end..].trim();
                    let vals = parse_numlist(rhs)
                        .and_then(|v| v.iter().map(|s| s.parse::<f64>().map_err(|e| e.to_string())).collect::<Result<Vec<f64>, String>>())
                        .map_err(|_| rc_err(198, format!("invalid numlist in failure({inner_t})")))?;
                    if vals.is_empty() {
                        return Err(rc_err(198, format!("invalid numlist in failure({inner_t})")));
                    }
                    fail_vals = Some(vals);
                } else {
                    fail_var = Some(inner_t.to_string());
                    fail_vals = None;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["enter", "time0"]) {
                let t = inner.trim();
                let v = t.strip_prefix("time ").or_else(|| t.strip_prefix("TIME ")).unwrap_or(t).trim();
                enter_var = Some(v.to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["origin"]) {
                let t = inner.trim();
                let v = t.strip_prefix("time ").or_else(|| t.strip_prefix("TIME ")).unwrap_or(t).trim();
                origin_var = Some(v.to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["scale"]) {
                scale = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid scale({inner})")))?;
                if scale <= 0.0 || !scale.is_finite() {
                    return Err(rc_err(198, "scale() must be positive"));
                }
            } else if parse_paren_option(&opt, &["id", "exit"]).is_some()
                || opt.eq_ignore_ascii_case("noshow")
            {
                // accepted
            } else {
                return Err(format!("stset option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let timevar = var_str.trim();
        if timevar.is_empty() {
            return self.exec_stset_display(quiet);
        }
        let (st_col, d_col, t_col, t0_col, n_obs, n_fail, total_risk) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tv_idx = ds.column_index(timevar)?;
            let fv_idx = match &fail_var {
                Some(fv) => Some(ds.column_index(fv)?),
                None => None,
            };
            let ev_idx = match &enter_var {
                Some(ev) => Some(ds.column_index(ev)?),
                None => None,
            };
            let ov_idx = match &origin_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let n = ds.row_count();
            let mut st_vals = Vec::with_capacity(n);
            let mut d_vals = Vec::with_capacity(n);
            let mut t_vals = Vec::with_capacity(n);
            let mut t0_vals = Vec::with_capacity(n);
            let mut cnt_ok = 0usize;
            let mut cnt_fail = 0usize;
            let mut risk_sum = 0.0;
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                }
                let origin = ov_idx
                    .and_then(|c| row[c].as_number())
                    .unwrap_or(0.0);
                let Some(raw_t) = row[tv_idx].as_number() else {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                };
                let t = (raw_t - origin) / scale;
                let t0 = ev_idx
                    .and_then(|c| row[c].as_number())
                    .map(|v| (v - origin) / scale)
                    .unwrap_or(0.0);
                if t <= t0 {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                }
                let failed = if let Some(fc) = fv_idx {
                    match row[fc].as_number() {
                        Some(v) => {
                            if let Some(ref targets) = fail_vals {
                                targets.iter().any(|&tv| (tv - v).abs() < 1e-9)
                            } else {
                                v != 0.0
                            }
                        }
                        None => false,
                    }
                } else {
                    true
                };
                cnt_ok += 1;
                if failed {
                    cnt_fail += 1;
                }
                risk_sum += t - t0;
                st_vals.push(Cell::Number(1.0));
                d_vals.push(Cell::Number(if failed { 1.0 } else { 0.0 }));
                t_vals.push(Cell::Number(t));
                t0_vals.push(Cell::Number(t0));
            }
            (st_vals, d_vals, t_vals, t0_vals, cnt_ok, cnt_fail, risk_sum)
        };
        let ds = self.dataset.as_mut().unwrap();
        for v in ["_st", "_d", "_t", "_t0"] {
            let _ = ds.drop_variable(v);
        }
        ds.add_variable("_st".to_string(), VariableType::Byte, st_col)?;
        ds.add_variable("_d".to_string(), VariableType::Byte, d_col)?;
        ds.add_variable("_t".to_string(), VariableType::Double, t_col)?;
        ds.add_variable("_t0".to_string(), VariableType::Double, t0_col)?;
        for (cname, cval) in [
            ("st_t", Some(timevar)),
            ("st_bt", Some(timevar)),
            ("st_d", fail_var.as_deref()),
            ("st_bd", fail_var.as_deref()),
            ("st_t0", enter_var.as_deref()),
        ] {
            ds.characteristics.retain(|c| {
                !(matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && c.name() == cname)
            });
            if let Some(val) = cval {
                if let Ok(ch) = crate::dataset::make_characteristic(
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                    cname,
                    val,
                ) {
                    ds.characteristics.push(ch);
                }
            }
        }
        if !quiet {
            println!("stset: {n_obs} observations, {n_fail} failures, total time at risk = {total_risk:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_stcox(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut efron = false;
        let mut nohr = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("efron") {
                efron = true;
            } else if opt.eq_ignore_ascii_case("breslow")
                || opt.eq_ignore_ascii_case("hr")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("noshow")
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("nohr") {
                nohr = true;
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
                return Err(format!("stcox option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let rhs_tokens = split_names(&varlist_str);
        if rhs_tokens.is_empty() {
            return Err("stcox requires at least one covariate".to_string());
        }
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let t_col = dataset
                .variable_index("_t")
                .ok_or_else(|| "data not stset (missing _t)".to_string())?;
            let d_col = dataset
                .variable_index("_d")
                .ok_or_else(|| "data not stset (missing _d)".to_string())?;
            let t0_col = dataset.variable_index("_t0");
            let st_col = dataset.variable_index("_st");
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, &rhs_tokens, &row_indices)?;
            fit_stcox(
                dataset,
                t_col,
                t0_col,
                d_col,
                st_col,
                term_names,
                terms,
                &row_indices,
                efron,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let n_fail = fitted
                .extra_e
                .get("N_fail")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let ll = fitted.ll.unwrap_or(0.0);
            let ll_0 = fitted.ll_0.unwrap_or(ll);
            let df_m = fitted.df_m;
            let lr_chi2 = fitted.chi2.unwrap_or((2.0 * (ll - ll_0)).max(0.0));
            let p_chi2 = if df_m > 0 {
                1.0 - crate::regression::nchi2_cdf(df_m as f64, 0.0, lr_chi2)
            } else {
                f64::NAN
            };
            let r2_p = if ll_0 < 0.0 { 1.0 - ll / ll_0 } else { f64::NAN };
            let title = if fitted.extra_e.get("ties").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }) == Some("efron") {
                "Cox regression -- Efron method for ties"
            } else {
                "Cox regression -- Breslow method for ties"
            };
            println!();
            println!("{title}");
            println!();
            println!("{:<48}Number of obs     = {:>10}", "No. of subjects = ".to_string() + &crate::interpreter::coef_table::fmt_int_commas(fitted.n_obs), crate::interpreter::coef_table::fmt_int_commas(fitted.n_obs));
            println!("{:<48}", format!("No. of failures = {}", crate::interpreter::coef_table::fmt_int_commas(n_fail)));
            println!("{:<48}LR chi2({df_m})        = {:>10.2}", "Entry time _t0", lr_chi2);
            if p_chi2.is_finite() {
                println!("{:<48}Prob > chi2       = {:>10.4}", "", p_chi2);
            }
            if r2_p.is_finite() {
                println!("{:<48}Pseudo R2         = {:>10.4}", format!("Log likelihood = {:>11.4}", ll), r2_p);
            } else {
                println!("Log likelihood = {:>11.4}", ll);
            }
            let lvl = self.level;
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - lvl / 100.0) / 2.0);
            let col_lbl = if !nohr { "Haz. ratio" } else { "Coefficient" };
            println!("{}", "-".repeat(78));
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{lvl:.0}% conf. interval]",
                fitted.depvar_name, col_lbl, "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            for i in 0..fitted.term_names.len() {
                let raw_b = fitted.coefs[i];
                let raw_se = fitted.ses[i];
                let z = if raw_se > 0.0 && raw_se.is_finite() {
                    raw_b / raw_se
                } else {
                    0.0
                };
                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                let (disp_b, disp_se, disp_lo, disp_hi) = if !nohr {
                    let e = raw_b.exp();
                    (e, e * raw_se, (raw_b - zcrit * raw_se).exp(), (raw_b + zcrit * raw_se).exp())
                } else {
                    (raw_b, raw_se, raw_b - zcrit * raw_se, raw_b + zcrit * raw_se)
                };
                println!(
                    "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3}   {:>10} {:>10}",
                    fitted.term_names[i],
                    super::coef_table::fmt_g(disp_b, 9),
                    super::coef_table::fmt_g(disp_se, 9),
                    z,
                    pv,
                    super::coef_table::fmt_g(disp_lo, 9),
                    super::coef_table::fmt_g(disp_hi, 9),
                );
            }
            println!("{}", "-".repeat(78));
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_stdes(&mut self, _rest: &str, quiet: bool) -> Result<(), String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let st_col = ds.column_index("_st")?;
        let d_col = ds.column_index("_d")?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let mut n_sub = 0usize;
        let mut n_fail = 0usize;
        let mut total_risk = 0.0;
        let mut t_min = f64::INFINITY;
        let mut t_max = f64::NEG_INFINITY;
        for row in &ds.rows {
            if row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
                continue;
            };
            n_sub += 1;
            if row[d_col].as_number().unwrap_or(0.0) != 0.0 {
                n_fail += 1;
            }
            total_risk += (t - t0).max(0.0);
            t_min = t_min.min(t);
            t_max = t_max.max(t);
        }
        self.r_results.clear();
        self.r_results.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
        self.r_results.insert("N_total".to_string(), Cell::Number(n_sub as f64));
        self.r_results.insert("N_fail".to_string(), Cell::Number(n_fail as f64));
        self.r_results.insert("tr".to_string(), Cell::Number(total_risk));
        if n_sub > 0 {
            self.r_results.insert("t1min".to_string(), Cell::Number(t_min));
            self.r_results.insert("t1max".to_string(), Cell::Number(t_max));
        }
        if !quiet {
            println!("stdescribe: subjects = {n_sub}, failures = {n_fail}, time at risk = {total_risk:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_stsum(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (_vars, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let st_col = ds.column_index("_st")?;
        let d_col = ds.column_index("_d")?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let mut obs: Vec<(f64, f64, bool)> = Vec::new();
        for (r, row) in ds.rows.iter().enumerate() {
            if !mask[r] || row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
                continue;
            };
            let fail = row[d_col].as_number().unwrap_or(0.0) != 0.0;
            obs.push((t0, t, fail));
        }
        let n_sub = obs.len();
        let n_fail = obs.iter().filter(|x| x.2).count();
        let risk: f64 = obs.iter().map(|x| (x.1 - x.0).max(0.0)).sum();
        let ir = if risk > 0.0 { (n_fail as f64) / risk } else { f64::NAN };
        let km = km_curve(&obs);
        let pct_time = |q: f64| -> Option<f64> {
            let target = 1.0 - q;
            km.iter().find(|&&( _, s, _ )| s <= target).map(|&(t, _, _)| t)
        };
        let p25 = pct_time(0.25);
        let p50 = pct_time(0.50);
        let p75 = pct_time(0.75);
        self.r_results.clear();
        self.r_results.insert("N_sub".to_string(), Cell::Number(n_sub as f64));
        self.r_results.insert("risk".to_string(), Cell::Number(risk));
        self.r_results.insert("ir".to_string(), if ir.is_finite() { Cell::Number(ir) } else { Cell::Missing });
        self.r_results.insert("p25".to_string(), p25.map(Cell::Number).unwrap_or(Cell::Missing));
        self.r_results.insert("p50".to_string(), p50.map(Cell::Number).unwrap_or(Cell::Missing));
        self.r_results.insert("p75".to_string(), p75.map(Cell::Number).unwrap_or(Cell::Missing));
        if !quiet {
            println!(
                "stsum: time at risk = {risk:.4}, incidence rate = {ir:.6}, subjects = {n_sub}, p25 = {}, p50 = {}, p75 = {}",
                p25.map(|v| format!("{v:.4}")).unwrap_or_else(|| ".".to_string()),
                p50.map(|v| format!("{v:.4}")).unwrap_or_else(|| ".".to_string()),
                p75.map(|v| format!("{v:.4}")).unwrap_or_else(|| ".".to_string()),
            );
        }
        Ok(())
    }

    pub(super) fn exec_strate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut per = 1.0_f64;
        let mut include_missing = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["per"]) {
                per = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid per({inner})")))?;
            } else if matches!(opt.to_ascii_lowercase().as_str(), "m" | "mi" | "miss" | "missing") {
                include_missing = true;
            } else if opt.eq_ignore_ascii_case("noshow")
                || opt.eq_ignore_ascii_case("jackknife")
                || parse_paren_option(&opt, &["level", "l", "output", "smr"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("strate option is not implemented: {opt}"));
            }
        }
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let gvars = split_names(&vars_raw);
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let st_col = ds.column_index("_st")?;
        let d_col = ds.column_index("_d")?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let gcols: Vec<usize> = gvars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        let mut groups: std::collections::BTreeMap<String, (usize, f64)> = std::collections::BTreeMap::new();
        for (r, row) in ds.rows.iter().enumerate() {
            if !mask[r] || row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
                continue;
            };
            if !include_missing && gcols.iter().any(|&c| row[c].is_missing()) {
                continue;
            }
            let key = if gcols.is_empty() {
                "Total".to_string()
            } else {
                gcols
                    .iter()
                    .map(|&c| format_cell_for_display(&row[c]))
                    .collect::<Vec<_>>()
                    .join(" ")
            };
            let entry = groups.entry(key).or_insert((0, 0.0));
            if row[d_col].as_number().unwrap_or(0.0) != 0.0 {
                entry.0 += 1;
            }
            entry.1 += (t - t0).max(0.0);
        }
        let z = normal_inv_cdf(0.5 + self.level / 200.0);
        if !quiet {
            println!("Estimated rates (per {per}) and lower/upper bounds of {}% CIs:", self.level);
            println!("{:>16} {:>8} {:>12} {:>12} {:>12} {:>12}", "Group", "D", "Y", "Rate", "Lower", "Upper");
            for (k, &(d, y)) in &groups {
                let y_scaled = y / per;
                let rate = if y_scaled > 0.0 { (d as f64) / y_scaled } else { f64::NAN };
                let (lo, hi) = if d > 0 && y_scaled > 0.0 {
                    let se_ln = 1.0 / (d as f64).sqrt();
                    (rate * (-z * se_ln).exp(), rate * (z * se_ln).exp())
                } else {
                    (f64::NAN, f64::NAN)
                };
                println!("{k:>16} {d:>8} {y_scaled:>12.4} {rate:>12.6} {lo:>12.6} {hi:>12.6}");
            }
        }
        Ok(())
    }

    pub(super) fn exec_lrtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut df_override: Option<f64> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_override = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid df({inner})")))?,
                );
            } else if matches!(low.as_str(), "force" | "stats" | "dir") {
                // accepted
            } else {
                return Err(format!("lrtest option is not implemented: {opt}"));
            }
        }
        // Parse modelspec groups: either `m1 m2` or parenthesized composite groups `(m1) (m2 m3 ...)`.
        let mut groups: Vec<(String, Vec<String>)> = Vec::new();
        let mtrimmed = main.trim();
        if mtrimmed.contains('(') {
            let mut cur = mtrimmed;
            while let Some(lp) = cur.find('(') {
                let before = cur[..lp].trim();
                for nm in split_names(before) {
                    groups.push((nm.clone(), vec![nm]));
                }
                let rest_g = &cur[lp + 1..];
                let Some(rp) = rest_g.find(')') else {
                    return Err(rc_err(198, "unmatched '(' in lrtest"));
                };
                let inside = rest_g[..rp].trim();
                let mems = split_names(inside);
                if mems.is_empty() {
                    return Err(rc_err(198, "empty modelspec group in lrtest"));
                }
                groups.push((format!("({})", mems.join(" ")), mems));
                cur = rest_g[rp + 1..].trim();
            }
            for nm in split_names(cur) {
                groups.push((nm.clone(), vec![nm]));
            }
        } else {
            for nm in split_names(mtrimmed) {
                groups.push((nm.clone(), vec![nm]));
            }
        }
        if groups.is_empty() {
            return Err(rc_err(198, "lrtest requires at least one stored estimation name"));
        }
        if groups.len() == 1 {
            groups.push((".".to_string(), vec![".".to_string()]));
        }
        let resolve = |nm: &str| -> Result<FittedRegression, String> {
            if nm == "." {
                self.active_regression_or_eclass()
            } else if let Some(r) = self.stored_estimates.get(nm) {
                Ok(r.clone())
            } else {
                Err(rc_err(111, format!("estimation '{nm}' not found")))
            }
        };
        let sum_group = |mems: &[String]| -> Result<(f64, usize), String> {
            let mut ll_sum = 0.0_f64;
            let mut rank_sum = 0usize;
            for nm in mems {
                let m = resolve(nm)?;
                let Some(ll) = m.ll else {
                    return Err(rc_err(301, "lrtest requires likelihood-based estimation results"));
                };
                ll_sum += ll;
                rank_sum += m.rank;
            }
            Ok((ll_sum, rank_sum))
        };
        let (m1_name, m1_mems) = (&groups[0].0, &groups[0].1);
        let (m2_name, m2_mems) = (&groups[1].0, &groups[1].1);
        let (ll1, rank1) = sum_group(m1_mems)?;
        let (ll2, rank2) = sum_group(m2_mems)?;
        let chi2 = (2.0 * (ll1 - ll2).abs()).max(0.0);
        let df = df_override.unwrap_or_else(|| rank1.abs_diff(rank2).max(1) as f64);
        let p = chi2_sf(chi2, df);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if !quiet {
            let (nested, full) = if rank1 <= rank2 {
                (m1_name.as_str(), m2_name.as_str())
            } else {
                (m2_name.as_str(), m1_name.as_str())
            };
            println!("Likelihood-ratio test");
            println!("Assumption: {nested} nested within {full}");
            println!();
            println!(" LR chi2({df:.0}) = {chi2:>6.2}");
            println!("Prob > chi2 = {p:>6.4}");
        }
        Ok(())
    }

    pub(super) fn exec_sts(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_raw, after) = split_word(trimmed);
        let sub_clean = sub_raw.trim_end_matches(',').to_ascii_lowercase();
        let after_full = if sub_raw.ends_with(',') {
            format!(", {after}")
        } else {
            after.to_string()
        };
        match sub_clean.as_str() {
            "test" => self.exec_sts_test(after_full.trim(), quiet),
            "list" | "l" => self.exec_sts_list(after_full.trim(), quiet),
            "graph" | "g" => {
                if self.options.allow_gui_noop {
                    if !quiet {
                        println!("[dodo] skipping GUI/graph command: sts graph");
                    }
                    Ok(())
                } else {
                    Err(rc_err(
                        198,
                        "GUI/graph command 'sts graph' is not supported in headless mode (pass --allow-gui-noop to skip)",
                    ))
                }
            }
            other => Err(subcommand_err("sts", other)),
        }
    }

    fn exec_sts_list(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        let mut at_times: Vec<f64> = Vec::new();
        let mut failure = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_times = parse_numlist(&inner)?
                    .into_iter()
                    .map(|s| {
                        s.parse::<f64>()
                            .map_err(|_| rc_err(121, format!("invalid numlist value '{s}'")))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
            } else if matches!(opt.to_ascii_lowercase().as_str(), "f" | "fail" | "failure") {
                failure = true;
            } else if opt.eq_ignore_ascii_case("noshow")
                || opt.eq_ignore_ascii_case("compare")
                || parse_paren_option(&opt, &["level", "l", "saving"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("sts list option is not implemented: {opt}"));
            }
        }
        let (_vars, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let st_col = ds.column_index("_st")?;
        let d_col = ds.column_index("_d")?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        let mut groups: std::collections::BTreeMap<String, Vec<(f64, f64, bool)>> =
            std::collections::BTreeMap::new();
        for (r, row) in ds.rows.iter().enumerate() {
            if !mask[r] || row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
                continue;
            };
            let fail = row[d_col].as_number().unwrap_or(0.0) != 0.0;
            let key = if by_cols.is_empty() {
                "Total".to_string()
            } else {
                by_cols
                    .iter()
                    .map(|&c| format_cell_for_display(&row[c]))
                    .collect::<Vec<_>>()
                    .join(" ")
            };
            groups.entry(key).or_default().push((t0, t, fail));
        }
        if !quiet {
            let fn_lbl = if failure { "Failure" } else { "Survivor" };
            for (gkey, obs) in &groups {
                let km = km_curve(obs);
                println!("sts list ({gkey}): {fn_lbl} function");
                if at_times.is_empty() {
                    for &(t, s, se) in km.iter().take(20) {
                        let val = if failure { 1.0 - s } else { s };
                        println!("  t = {t:8.4}  {fn_lbl} = {val:8.4}  SE = {se:8.4}");
                    }
                } else {
                    for &at_t in &at_times {
                        let (s, se) = km
                            .iter()
                            .rev()
                            .find(|&&(t, _, _)| t <= at_t)
                            .map(|&(_, s, se)| (s, se))
                            .unwrap_or((1.0, 0.0));
                        let val = if failure { 1.0 - s } else { s };
                        println!("  t = {at_t:8.4}  {fn_lbl} = {val:8.4}  SE = {se:8.4}");
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_sts_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut weight_mode = "logrank";
        let mut strata_vars: Vec<String> = Vec::new();
        let mut trend = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("logrank") || opt.eq_ignore_ascii_case("l") {
                weight_mode = "logrank";
            } else if opt.eq_ignore_ascii_case("wilcoxon") || opt.eq_ignore_ascii_case("w") {
                weight_mode = "wilcoxon";
            } else if opt.eq_ignore_ascii_case("tware") || opt.eq_ignore_ascii_case("tw") {
                weight_mode = "tware";
            } else if matches!(opt.to_ascii_lowercase().as_str(), "tr" | "tre" | "tren" | "trend") {
                trend = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("detail")
                || opt.eq_ignore_ascii_case("noshow")
                || opt.eq_ignore_ascii_case("notitle")
            {
                // accepted
            } else {
                return Err(format!("sts test option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let gvar = var_str.trim();
        if gvar.is_empty() {
            return Err("sts test requires a grouping variable".to_string());
        }

        struct SurvRec {
            t0: f64,
            t: f64,
            d: bool,
            g_idx: usize,
            stratum: String,
        }
        let (records, group_labels) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let t_col = ds
                .variable_index("_t")
                .ok_or_else(|| "data not stset (missing _t)".to_string())?;
            let d_col = ds
                .variable_index("_d")
                .ok_or_else(|| "data not stset (missing _d)".to_string())?;
            let t0_col = ds.variable_index("_t0");
            let st_col = ds.variable_index("_st");
            let g_col = ds.column_index(gvar)?;
            let s_cols: Vec<usize> = strata_vars
                .iter()
                .map(|sv| ds.column_index(sv))
                .collect::<Result<Vec<_>, _>>()?;
            let mask = self.selected_mask(ds, &qualifiers)?;

            let mut group_keys: Vec<String> = Vec::new();
            let mut raw_recs: Vec<(f64, f64, bool, String, String)> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(sc) = st_col {
                    if row[sc].as_number().unwrap_or(0.0) == 0.0 {
                        continue;
                    }
                }
                let Some(tv) = row[t_col].as_number() else {
                    continue;
                };
                let Some(dv) = row[d_col].as_number() else {
                    continue;
                };
                let t0v = t0_col
                    .and_then(|c| row[c].as_number())
                    .unwrap_or(0.0);
                if row[g_col].is_missing() {
                    continue;
                }
                let gkey = match &row[g_col] {
                    Cell::Number(v) => format!("{v}"),
                    Cell::String(s) => s.clone(),
                    _ => continue,
                };
                let mut skey = String::new();
                let mut s_ok = true;
                for &sc in &s_cols {
                    if row[sc].is_missing() {
                        s_ok = false;
                        break;
                    }
                    match &row[sc] {
                        Cell::Number(v) => skey.push_str(&format!("|{v}")),
                        Cell::String(s) => skey.push_str(&format!("|{s}")),
                        _ => {}
                    }
                }
                if !s_ok {
                    continue;
                }
                if !group_keys.contains(&gkey) {
                    group_keys.push(gkey.clone());
                }
                raw_recs.push((t0v, tv, dv != 0.0, gkey, skey));
            }
            group_keys.sort();
            let recs: Vec<SurvRec> = raw_recs
                .into_iter()
                .map(|(t0, t, d, gkey, stratum)| {
                    let g_idx = group_keys.iter().position(|k| k == &gkey).unwrap();
                    SurvRec {
                        t0,
                        t,
                        d,
                        g_idx,
                        stratum,
                    }
                })
                .collect();
            (recs, group_keys)
        };

        let g_cnt = group_labels.len();
        if g_cnt < 2 {
            return Err("sts test requires at least 2 groups".to_string());
        }

        // Partition by stratum
        let mut by_stratum: HashMap<String, Vec<&SurvRec>> = HashMap::new();
        for rec in &records {
            by_stratum.entry(rec.stratum.clone()).or_default().push(rec);
        }

        let mut u_vec = vec![0.0; g_cnt];
        let mut v_mat = vec![vec![0.0; g_cnt]; g_cnt];
        let mut obs_events = vec![0.0; g_cnt];
        let mut exp_events = vec![0.0; g_cnt];

        for s_recs in by_stratum.values() {
            let mut fail_times: Vec<f64> = s_recs
                .iter()
                .filter(|r| r.d)
                .map(|r| r.t)
                .collect();
            fail_times.sort_by(|a, b| a.total_cmp(b));
            fail_times.dedup_by(|a, b| (*a - *b).abs() < 1e-12);

            for &ti in &fail_times {
                let mut n_ij = vec![0.0; g_cnt];
                let mut d_ij = vec![0.0; g_cnt];
                for rec in s_recs {
                    if rec.t0 < ti && ti <= rec.t {
                        n_ij[rec.g_idx] += 1.0;
                    }
                    if rec.d && (rec.t - ti).abs() < 1e-12 {
                        d_ij[rec.g_idx] += 1.0;
                    }
                }
                let n_i: f64 = n_ij.iter().sum();
                let d_i: f64 = d_ij.iter().sum();
                if n_i <= 0.0 || d_i <= 0.0 {
                    continue;
                }
                let w_i = match weight_mode {
                    "wilcoxon" => n_i,
                    "tware" => n_i.sqrt(),
                    _ => 1.0,
                };
                for j in 0..g_cnt {
                    let e_ij = d_i * (n_ij[j] / n_i);
                    obs_events[j] += d_ij[j];
                    exp_events[j] += e_ij;
                    u_vec[j] += w_i * (d_ij[j] - e_ij);
                }
                if n_i > 1.0 {
                    let factor = w_i * w_i * d_i * (n_i - d_i) / (n_i * n_i * (n_i - 1.0));
                    for j in 0..g_cnt {
                        for k in 0..g_cnt {
                            let delta = if j == k { n_i } else { 0.0 };
                            v_mat[j][k] += factor * n_ij[j] * (delta - n_ij[k]);
                        }
                    }
                }
            }
        }

        let (chi2, df, p) = if trend {
            let scores: Vec<f64> = group_labels
                .iter()
                .enumerate()
                .map(|(j, lbl)| lbl.parse::<f64>().unwrap_or(j as f64))
                .collect();
            let num: f64 = (0..g_cnt).map(|j| scores[j] * u_vec[j]).sum();
            let mut den = 0.0_f64;
            for j in 0..g_cnt {
                for k in 0..g_cnt {
                    den += scores[j] * v_mat[j][k] * scores[k];
                }
            }
            let c2 = if den > 0.0 { (num * num / den).max(0.0) } else { 0.0 };
            (c2, 1usize, chi2_sf(c2, 1.0))
        } else {
            // Quadratic form u_{1..G-1}' V_{1..G-1}^{-1} u_{1..G-1}
            let df = g_cnt - 1;
            let mut v_sub = vec![vec![0.0; df]; df];
            for j in 0..df {
                for k in 0..df {
                    v_sub[j][k] = v_mat[j][k];
                }
            }
            let v_inv = invert_matrix(&v_sub)
                .map_err(|_| "sts test: singular covariance matrix".to_string())?;
            let mut chi2 = 0.0;
            for j in 0..df {
                for k in 0..df {
                    chi2 += u_vec[j] * v_inv[j][k] * u_vec[k];
                }
            }
            chi2 = chi2.max(0.0);
            (chi2, df, chi2_sf(chi2, df as f64))
        };

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if trend {
            self.r_results.insert("chi2_tr".to_string(), Cell::Number(chi2));
            self.r_results.insert("p_tr".to_string(), Cell::Number(p));
        }

        if !quiet {
            let label = if trend { format!("{weight_mode} trend test") } else { format!("{weight_mode} test") };
            println!("Equality of survivor functions ({label})");
            for (j, lbl) in group_labels.iter().enumerate() {
                println!(
                    "  {lbl:>10} | Observed = {:>6.0}  Expected = {:>8.2}",
                    obs_events[j], exp_events[j]
                );
            }
            println!("  chi2({df}) = {chi2:.2}, Pr>chi2 = {p:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_stmh(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut compare_pair: Option<(f64, f64)> = None;
        let mut by_vars_opt: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["compare", "c"]) {
                let parts: Vec<f64> = inner
                    .replace(',', " ")
                    .split_whitespace()
                    .map(|s| s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid compare({inner})"))))
                    .collect::<Result<Vec<_>, _>>()?;
                if parts.len() != 2 {
                    return Err(rc_err(198, "stmh compare() requires two values"));
                }
                compare_pair = Some((parts[0], parts[1]));
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars_opt = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("noshow")
                || opt.eq_ignore_ascii_case("missing")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("stmh option is not implemented: {opt}"));
            }
        }
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let mut vars = split_names(&vars_raw);
        if vars.is_empty() {
            return Err(rc_err(100, "stmh requires an exposure variable"));
        }
        let exp_var = vars.remove(0);
        let mut adj_vars = vars;
        adj_vars.extend(by_vars_opt);

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let st_col = ds.column_index("_st")?;
        let d_col = ds.column_index("_d")?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let exp_col = ds.column_index(&exp_var)?;
        let adj_cols: Vec<usize> = adj_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        // Determine (num, den) levels
        let (v_num, v_den) = if let Some(pair) = compare_pair {
            pair
        } else {
            let mut uniq: Vec<f64> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] || row[st_col].as_number() != Some(1.0) {
                    continue;
                }
                if let Some(v) = row[exp_col].as_number() {
                    if !uniq.iter().any(|&u| (u - v).abs() < 1e-12) {
                        uniq.push(v);
                    }
                }
            }
            uniq.sort_by(|a, b| a.total_cmp(b));
            if uniq.len() < 2 {
                return Err(rc_err(459, "stmh requires at least 2 exposure levels"));
            }
            (uniq[1], uniq[0])
        };

        // Accumulate (D1, Y1, D0, Y0) per stratum
        let mut strata: std::collections::BTreeMap<String, (f64, f64, f64, f64)> =
            std::collections::BTreeMap::new();
        for (r, row) in ds.rows.iter().enumerate() {
            if !mask[r] || row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t), Some(t0), Some(ev)) = (
                row[t_col].as_number(),
                row[t0_col].as_number(),
                row[exp_col].as_number(),
            ) else {
                continue;
            };
            if adj_cols.iter().any(|&c| row[c].is_missing()) {
                continue;
            }
            let is_num = (ev - v_num).abs() < 1e-12;
            let is_den = (ev - v_den).abs() < 1e-12;
            if !is_num && !is_den {
                continue;
            }
            let key = if adj_cols.is_empty() {
                String::new()
            } else {
                adj_cols
                    .iter()
                    .map(|&c| format_cell_for_display(&row[c]))
                    .collect::<Vec<_>>()
                    .join("|")
            };
            let e = strata.entry(key).or_insert((0.0, 0.0, 0.0, 0.0));
            let d = if row[d_col].as_number().unwrap_or(0.0) != 0.0 { 1.0 } else { 0.0 };
            let y = (t - t0).max(0.0);
            if is_num {
                e.0 += d;
                e.1 += y;
            } else {
                e.2 += d;
                e.3 += y;
            }
        }

        let mut q = 0.0_f64;
        let mut r_den = 0.0_f64;
        let mut v_score = 0.0_f64;
        let mut u_score = 0.0_f64;
        for &(d1, y1, d0, y0) in strata.values() {
            let y_tot = y1 + y0;
            let d_tot = d1 + d0;
            if y_tot <= 0.0 {
                continue;
            }
            q += d1 * y0 / y_tot;
            r_den += d0 * y1 / y_tot;
            v_score += d_tot * y1 * y0 / (y_tot * y_tot);
            u_score += d1 - d_tot * y1 / y_tot;
        }
        let rr = if r_den > 0.0 { q / r_den } else { f64::NAN };
        let chi2 = if v_score > 0.0 { (u_score * u_score / v_score).max(0.0) } else { f64::NAN };
        let p = if chi2.is_finite() { chi2_sf(chi2, 1.0) } else { f64::NAN };
        let z = normal_inv_cdf(0.5 + self.level / 200.0);
        let (lb, ub) = if rr.is_finite() && rr > 0.0 && q > 0.0 && r_den > 0.0 {
            let se_ln = (v_score / (q * r_den)).max(0.0).sqrt();
            (rr * (-z * se_ln).exp(), rr * (z * se_ln).exp())
        } else {
            (f64::NAN, f64::NAN)
        };
        self.r_results.clear();
        self.r_results.insert("rr".to_string(), if rr.is_finite() { Cell::Number(rr) } else { Cell::Missing });
        self.r_results.insert("chi2".to_string(), if chi2.is_finite() { Cell::Number(chi2) } else { Cell::Missing });
        self.r_results.insert("p".to_string(), if p.is_finite() { Cell::Number(p) } else { Cell::Missing });
        self.r_results.insert("lb".to_string(), if lb.is_finite() { Cell::Number(lb) } else { Cell::Missing });
        self.r_results.insert("ub".to_string(), if ub.is_finite() { Cell::Number(ub) } else { Cell::Missing });
        if !quiet {
            println!("Mantel-Haenszel estimate of the rate ratio ({exp_var}=={v_num} vs {v_den}):");
            println!("  Rate ratio = {rr:.3}  chi2 = {chi2:.2}  P>chi2 = {p:.4}  [{}% CI: {lb:.3}, {ub:.3}]", self.level);
        }
        Ok(())
    }

    pub(super) fn exec_stsplit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let newvar = main.trim();
        if newvar.is_empty() {
            return Err(rc_err(100, "stsplit requires a new variable name"));
        }
        let mut at_cuts: Vec<f64> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                let norm = inner.replace(',', " ");
                at_cuts = parse_numlist(&norm)?
                    .into_iter()
                    .map(|s| s.parse::<f64>().map_err(|_| rc_err(121, format!("invalid stsplit at({s})"))))
                    .collect::<Result<Vec<_>, _>>()?;
            } else if opt.eq_ignore_ascii_case("nopreserve")
                || parse_paren_option(&opt, &["after", "trim"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("stsplit option is not implemented: {opt}"));
            }
        }
        if at_cuts.is_empty() {
            return Err(rc_err(198, "stsplit requires at(numlist)"));
        }
        at_cuts.sort_by(|a, b| a.total_cmp(b));
        at_cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let mut all_bounds = vec![0.0_f64];
        for &c in &at_cuts {
            if c > 0.0 {
                all_bounds.push(c);
            }
        }

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let st_col = ds.column_index("_st")?;
        let d_col = ds.column_index("_d")?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        if ds.variable_index(newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        let orig_rows = ds.row_count();
        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(orig_rows * 2);
        let mut split_vals: Vec<Cell> = Vec::with_capacity(orig_rows * 2);

        for row in &ds.rows {
            if row[st_col].as_number() != Some(1.0) {
                new_rows.push(row.clone());
                split_vals.push(Cell::Missing);
                continue;
            }
            let (Some(t0), Some(t)) = (row[t0_col].as_number(), row[t_col].as_number()) else {
                new_rows.push(row.clone());
                split_vals.push(Cell::Missing);
                continue;
            };
            let orig_d = row[d_col].clone();
            let mut pts = vec![t0];
            for &c in &at_cuts {
                if c > t0 + 1e-12 && c < t - 1e-12 {
                    pts.push(c);
                }
            }
            pts.push(t);
            for w in 0..(pts.len() - 1) {
                let s0 = pts[w];
                let s1 = pts[w + 1];
                let mut ep = row.clone();
                ep[t0_col] = Cell::Number(s0);
                ep[t_col] = Cell::Number(s1);
                ep[d_col] = if w + 2 == pts.len() { orig_d.clone() } else { Cell::Number(0.0) };
                let label_val = all_bounds
                    .iter()
                    .rev()
                    .find(|&&b| b <= s0 + 1e-12)
                    .copied()
                    .unwrap_or(0.0);
                new_rows.push(ep);
                split_vals.push(Cell::Number(label_val));
            }
        }
        let created = new_rows.len().saturating_sub(orig_rows);
        ds.rows = new_rows;
        ds.add_variable(newvar.to_string(), VariableType::Float, split_vals)?;
        if !quiet {
            println!("({created} observations (episodes) created)");
        }
        Ok(())
    }

    pub(super) fn exec_estat_phtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut detail = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "d" | "de" | "det" | "deta" | "detai" | "detail") {
                detail = true;
            } else if matches!(low.as_str(), "log" | "rank" | "km") {
                // accepted (default identity analysis time)
            } else {
                return Err(format!("estat phtest option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if reg.kind != crate::regression::ModelKind::Stcox {
            return Err(rc_err(301, "estat phtest is only valid after stcox"));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let d_col = ds.column_index("_d")?;
        let st_col = ds.column_index("_st")?;

        let k = reg.coefs.len();
        if k == 0 {
            return Err(rc_err(301, "estat phtest: no covariates in model"));
        }
        // Build active design matrix rows matching reg.sample_mask
        let mut active: Vec<(f64, f64, bool, Vec<f64>)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s || ds.rows[r][st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t0), Some(t)) = (ds.rows[r][t0_col].as_number(), ds.rows[r][t_col].as_number()) else {
                continue;
            };
            let fail = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
            let mut xrow = Vec::with_capacity(k);
            let mut ok = true;
            for term in &reg.terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => xrow.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                active.push((t0, t, fail, xrow));
            }
        }
        let exp_xb: Vec<f64> = active
            .iter()
            .map(|(_, _, _, x)| {
                let eta: f64 = x.iter().zip(&reg.coefs).map(|(xi, bi)| xi * bi).sum();
                eta.exp()
            })
            .collect();

        // Collect Schoenfeld residuals r_i = x_i - E[x | risk set at t_i] at each failure event
        let mut g_vals: Vec<f64> = Vec::new();
        let mut r_mat: Vec<Vec<f64>> = Vec::new();
        for (idx, &(_, ti, fail, ref xi)) in active.iter().enumerate() {
            if !fail {
                continue;
            }
            let _ = idx;
            let mut w_sum = 0.0_f64;
            let mut wx = vec![0.0_f64; k];
            for (j, &(t0j, tj, _, ref xj)) in active.iter().enumerate() {
                if t0j < ti && ti <= tj {
                    let w = exp_xb[j];
                    w_sum += w;
                    for c in 0..k {
                        wx[c] += w * xj[c];
                    }
                }
            }
            if w_sum > 0.0 {
                let r_i: Vec<f64> = (0..k).map(|c| xi[c] - wx[c] / w_sum).collect();
                g_vals.push(ti);
                r_mat.push(r_i);
            }
        }
        let d_tot = g_vals.len() as f64;
        if g_vals.len() < 2 {
            return Err(rc_err(2000, "estat phtest: insufficient failure events"));
        }
        let g_bar: f64 = g_vals.iter().sum::<f64>() / d_tot;
        let g_tilde: Vec<f64> = g_vals.iter().map(|&g| g - g_bar).collect();
        let sum_g2: f64 = g_tilde.iter().map(|&g| g * g).sum();

        // Active (non-omitted) covariate indices
        let free: Vec<usize> = (0..k)
            .filter(|&j| reg.vcov.get(j).and_then(|row| row.get(j)).copied().unwrap_or(0.0) > 1e-15)
            .collect();
        let df_global = free.len();

        // Global test: T = sum_i g_tilde_i * r_i; chi2 = (T' * (d_tot * V) * T) / sum_g2
        let mut t_vec = vec![0.0_f64; k];
        for i in 0..r_mat.len() {
            for j in 0..k {
                t_vec[j] += g_tilde[i] * r_mat[i][j];
            }
        }
        let mut chi2_global = 0.0_f64;
        for &j in &free {
            for &l in &free {
                chi2_global += t_vec[j] * (d_tot * reg.vcov[j][l]) * t_vec[l];
            }
        }
        chi2_global = if sum_g2 > 0.0 { (chi2_global / sum_g2).max(0.0) } else { 0.0 };
        let p_global = if df_global > 0 { chi2_sf(chi2_global, df_global as f64) } else { f64::NAN };

        // Per-covariate scaled Schoenfeld residuals s_i = d_tot * V * r_i
        let mut phtest_flat: Vec<f64> = Vec::with_capacity(k * 4);
        let mut per_var: Vec<(String, f64, f64, f64)> = Vec::with_capacity(k);
        for j in 0..k {
            let vjj = reg.vcov.get(j).and_then(|row| row.get(j)).copied().unwrap_or(0.0);
            if vjj <= 1e-15 {
                phtest_flat.extend_from_slice(&[f64::NAN, f64::NAN, 1.0, f64::NAN]);
                per_var.push((reg.term_names[j].clone(), f64::NAN, f64::NAN, f64::NAN));
                continue;
            }
            let s_j: Vec<f64> = r_mat
                .iter()
                .map(|r_i| {
                    let sum: f64 = reg.vcov[j].iter().zip(r_i).map(|(&vjl, &rl)| vjl * rl).sum();
                    d_tot * sum
                })
                .collect();
            let s_bar: f64 = s_j.iter().sum::<f64>() / d_tot;
            let cov_gs: f64 = g_tilde.iter().zip(&s_j).map(|(&gt, &sj)| gt * (sj - s_bar)).sum();
            let var_s: f64 = s_j.iter().map(|&sj| (sj - s_bar).powi(2)).sum();
            let rho = if sum_g2 > 0.0 && var_s > 0.0 {
                cov_gs / (sum_g2 * var_s).sqrt()
            } else {
                0.0
            };
            let chi2_j = if sum_g2 > 0.0 {
                (cov_gs * cov_gs / (d_tot * vjj * sum_g2)).max(0.0)
            } else {
                0.0
            };
            let p_j = chi2_sf(chi2_j, 1.0);
            phtest_flat.extend_from_slice(&[rho, chi2_j, 1.0, p_j]);
            per_var.push((reg.term_names[j].clone(), rho, chi2_j, p_j));
        }

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2_global));
        self.r_results.insert("df".to_string(), Cell::Number(df_global as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_global));
        let mut pmat = StataMatrix::new(k, 4, phtest_flat);
        pmat.row_names = reg.term_names.clone();
        pmat.col_names = vec!["rho".to_string(), "chi2".to_string(), "df".to_string(), "p".to_string()];
        self.r_matrices.insert("phtest".to_string(), pmat);

        if !quiet {
            println!("Test of proportional-hazards assumption");
            if detail {
                println!("{:>16} | {:>10} {:>8} {:>4} {:>10}", "", "rho", "chi2", "df", "Prob>chi2");
                for (nm, rho, c2, pv) in &per_var {
                    if rho.is_finite() {
                        println!("{nm:>16} | {rho:>10.5} {c2:>8.2} {:>4} {pv:>10.4}", 1);
                    } else {
                        println!("{nm:>16} | {:>10} {:>8} {:>4} {:>10}", ".", ".", 1, ".");
                    }
                }
            }
            println!("     Global test |            {chi2_global:>8.2} {df_global:>4} {p_global:>10.4}");
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop, clippy::type_complexity)]
    pub(super) fn exec_varsoc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut maxlag: usize = 4;
        let mut lutstats = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["maxlag", "maxl"]) {
                maxlag = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid maxlag({inner})"))?;
            } else if opt.eq_ignore_ascii_case("lutstats") || opt.eq_ignore_ascii_case("lut") {
                lutstats = true;
            } else if parse_paren_option(&opt, &["exog", "level"]).is_some()
                || opt.eq_ignore_ascii_case("noconstant")
            {
                // accepted
            } else {
                return Err(format!("varsoc option is not implemented: {opt}"));
            }
        }
        let (k_vars, rows_all, sel_mask) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.is_empty() {
                return Err("varsoc requires at least one variable".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, r)
                })
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rows_all: Vec<Option<Vec<f64>>> = Vec::with_capacity(order.len());
            let mut sel_mask: Vec<bool> = Vec::with_capacity(order.len());
            for (_, r) in order {
                sel_mask.push(mask[r]);
                let mut vals = Vec::with_capacity(cols.len());
                let mut ok = true;
                for &c in &cols {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        vals.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                rows_all.push(if ok { Some(vals) } else { None });
            }
            (cols.len(), rows_all, sel_mask)
        };

        let mut common_t: Vec<usize> = Vec::new();
        for t in maxlag..rows_all.len() {
            if !sel_mask[t] {
                continue;
            }
            if (0..=maxlag).all(|l| rows_all[t - l].is_some()) {
                common_t.push(t);
            }
        }
        let n_obs = common_t.len();
        if n_obs <= k_vars * maxlag + 1 {
            return Err("insufficient observations for varsoc".to_string());
        }

        let mut stats_rows: Vec<(usize, f64, f64, usize, f64, f64, f64, f64, f64)> = Vec::new();
        let mut prev_ll: Option<f64> = None;
        let k_f = k_vars as f64;
        let t_f = n_obs as f64;
        for lag in 0..=maxlag {
            let p_cols = 1 + k_vars * lag;
            let mut x_mat: Vec<Vec<f64>> = Vec::with_capacity(n_obs);
            for &t in &common_t {
                let mut row = Vec::with_capacity(p_cols);
                row.push(1.0);
                for l in 1..=lag {
                    let prev = rows_all[t - l].as_ref().unwrap();
                    row.extend_from_slice(prev);
                }
                x_mat.push(row);
            }
            let mut resids = vec![vec![0.0; k_vars]; n_obs];
            for eq in 0..k_vars {
                let y_vec: Vec<f64> = common_t
                    .iter()
                    .map(|&t| rows_all[t].as_ref().unwrap()[eq])
                    .collect();
                let (beta, _, _) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
                for i in 0..n_obs {
                    let yhat: f64 = (0..p_cols).map(|j| x_mat[i][j] * beta[j]).sum();
                    resids[i][eq] = y_vec[i] - yhat;
                }
            }
            let mut sigma = vec![vec![0.0; k_vars]; k_vars];
            for row in &resids {
                for a in 0..k_vars {
                    for b in 0..k_vars {
                        sigma[a][b] += row[a] * row[b];
                    }
                }
            }
            for row in &mut sigma {
                for v in row.iter_mut() {
                    *v /= t_f;
                }
            }
            let (evals, _) = crate::regression::jacobi_eigen_symmetric(&sigma);
            let det_sig: f64 = evals.iter().copied().map(|v| v.max(1e-300)).product();
            let ln_det = det_sig.ln();
            let ll = -0.5 * t_f * (k_f * (2.0 * std::f64::consts::PI).ln() + ln_det + k_f);
            let (lr, df_lr, p_lr) = if let Some(pl) = prev_ll {
                let stat = 2.0 * (ll - pl);
                let df = k_vars * k_vars;
                (stat, df, chi2_sf(stat.max(0.0), df as f64))
            } else {
                (f64::NAN, 0, f64::NAN)
            };
            prev_ll = Some(ll);
            let fpe = det_sig * ((t_f + (p_cols as f64)) / (t_f - (p_cols as f64))).powf(k_f);
            let n_params = (k_vars * p_cols) as f64;
            let (aic, hqic, sbic) = if lutstats {
                let k2p = (k_vars * k_vars * lag) as f64;
                (
                    ln_det + 2.0 * k2p / t_f,
                    ln_det + 2.0 * t_f.ln().ln() * k2p / t_f,
                    ln_det + t_f.ln() * k2p / t_f,
                )
            } else {
                (
                    -2.0 * ll / t_f + 2.0 * n_params / t_f,
                    -2.0 * ll / t_f + 2.0 * t_f.ln().ln() * n_params / t_f,
                    -2.0 * ll / t_f + t_f.ln() * n_params / t_f,
                )
            };
            stats_rows.push((lag, ll, lr, df_lr, p_lr, fpe, aic, hqic, sbic));
        }

        if !quiet {
            println!("Selection-order criteria                Number of obs = {n_obs}");
            println!("  Lag       LL        LR    df      p       FPE        AIC       HQIC       SBIC");
            for &(lag, ll, lr, df, p, fpe, aic, hqic, sbic) in &stats_rows {
                if lag == 0 {
                    println!(
                        "  {lag:3}  {ll:9.3}                        {fpe:9.2e}  {aic:9.4}  {hqic:9.4}  {sbic:9.4}"
                    );
                } else {
                    println!(
                        "  {lag:3}  {ll:9.3}  {lr:8.3}  {df:4}  {p:5.3}  {fpe:9.2e}  {aic:9.4}  {hqic:9.4}  {sbic:9.4}"
                    );
                }
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        r_map.insert("mlag".to_string(), Cell::Number(maxlag as f64));
        self.r_results = r_map;
        let mut flat = Vec::with_capacity(stats_rows.len() * 9);
        for &(lag, ll, lr, df, p, fpe, aic, hqic, sbic) in &stats_rows {
            flat.extend_from_slice(&[lag as f64, ll, lr, df as f64, p, fpe, aic, hqic, sbic]);
        }
        self.r_matrices
            .insert("stats".to_string(), StataMatrix::new(stats_rows.len(), 9, flat));
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_dfuller(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let varname = split_names(&var_part)
            .into_iter()
            .next()
            .ok_or_else(|| "dfuller requires a variable name".to_string())?;
        let mut lags: usize = 0;
        let mut trend = false;
        let mut drift = false;
        let mut noconstant = false;
        let mut show_reg = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                lags = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid lags({inner})"))?;
            } else if low == "trend" {
                trend = true;
            } else if low == "drift" {
                drift = true;
            } else if is_noconstant_opt(&low) {
                noconstant = true;
            } else if low == "regress" || low == "reg" {
                show_reg = true;
            } else {
                return Err(format!("dfuller option is not implemented: {opt}"));
            }
        }
        let series: Vec<(f64, Option<f64>, bool)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&varname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut rows: Vec<(f64, Option<f64>, bool)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, ds.rows[r][col].as_number(), mask[r])
                })
                .collect();
            rows.sort_by(|a, b| a.0.total_cmp(&b.0));
            rows
        };

        let mut x_mat: Vec<Vec<f64>> = Vec::new();
        let mut y_vec: Vec<f64> = Vec::new();
        for t in (lags + 1)..series.len() {
            if !series[t].2 {
                continue;
            }
            let (Some(yt), Some(yt1)) = (series[t].1, series[t - 1].1) else {
                continue;
            };
            let mut row = vec![yt1];
            let mut ok = true;
            for l in 1..=lags {
                match (series[t - l].1, series[t - l - 1].1) {
                    (Some(a), Some(b)) => row.push(a - b),
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if trend {
                row.push((t + 1) as f64);
            }
            if !noconstant {
                row.push(1.0);
            }
            x_mat.push(row);
            y_vec.push(yt - yt1);
        }
        let n = y_vec.len();
        let p = x_mat.first().map(|r| r.len()).unwrap_or(0);
        if n <= p {
            return Err("insufficient observations for dfuller".to_string());
        }
        let (beta, r_mat, rank) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
        let mut rss = 0.0;
        for i in 0..n {
            let yhat: f64 = (0..p).map(|j| x_mat[i][j] * beta[j]).sum();
            rss += (y_vec[i] - yhat).powi(2);
        }
        let s2 = rss / ((n - rank) as f64);
        let xtx_inv = crate::regression::compute_xtx_inv_pub(&r_mat, p);
        let se_beta0 = (s2 * xtx_inv[0][0]).max(0.0).sqrt();
        let zt = beta[0] / se_beta0;

        // MacKinnon (1994) finite-sample critical values (1%, 5%, 10%)
        let t_f = n as f64;
        let (cv1, cv5, cv10) = if noconstant {
            (
                -2.5658 - 1.960 / t_f - 10.04 / (t_f * t_f),
                -1.9393 - 0.398 / t_f,
                -1.6156 - 0.181 / t_f,
            )
        } else if trend {
            (
                -3.9638 - 8.353 / t_f - 47.44 / (t_f * t_f),
                -3.4126 - 4.039 / t_f - 17.83 / (t_f * t_f),
                -3.1279 - 2.418 / t_f - 7.58 / (t_f * t_f),
            )
        } else if drift {
            let df = (n - rank) as f64;
            (
                -crate::regression::t_inv_cdf(0.99, df),
                -crate::regression::t_inv_cdf(0.95, df),
                -crate::regression::t_inv_cdf(0.90, df),
            )
        } else {
            (
                -3.4336 - 5.999 / t_f - 29.25 / (t_f * t_f),
                -2.8621 - 2.738 / t_f - 8.36 / (t_f * t_f),
                -2.5671 - 1.438 / t_f - 4.48 / (t_f * t_f),
            )
        };
        if !quiet {
            println!("Augmented Dickey-Fuller test for unit root");
            println!("  Variable: {varname}    Number of obs = {n}    Number of lags = {lags}");
            println!("  Z(t) = {zt:.3}   (1%: {cv1:.3}, 5%: {cv5:.3}, 10%: {cv10:.3})");
            if show_reg {
                println!("  L1.{varname}: coef = {:.7}, SE = {:.7}, t = {:.2}", beta[0], se_beta0, zt);
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n as f64));
        r_map.insert("lags".to_string(), Cell::Number(lags as f64));
        r_map.insert("Zt".to_string(), Cell::Number(zt));
        r_map.insert("cv1".to_string(), Cell::Number(cv1));
        r_map.insert("cv5".to_string(), Cell::Number(cv5));
        r_map.insert("cv10".to_string(), Cell::Number(cv10));
        self.r_results = r_map;
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_pperron(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let varname = split_names(&var_part)
            .into_iter()
            .next()
            .ok_or_else(|| "pperron requires a variable name".to_string())?;
        let mut lags_opt: Option<usize> = None;
        let mut trend = false;
        let mut noconstant = false;
        let mut show_reg = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                lags_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid lags({inner})"))?,
                );
            } else if low == "trend" {
                trend = true;
            } else if is_noconstant_opt(&low) {
                noconstant = true;
            } else if low == "regress" || low == "reg" {
                show_reg = true;
            } else {
                return Err(format!("pperron option is not implemented: {opt}"));
            }
        }
        let series: Vec<(f64, Option<f64>, bool)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&varname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut rows: Vec<(f64, Option<f64>, bool)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, ds.rows[r][col].as_number(), mask[r])
                })
                .collect();
            rows.sort_by(|a, b| a.0.total_cmp(&b.0));
            rows
        };

        // Fit y_t = alpha + rho * y_{t-1} + delta * (t - T/2) + u_t
        let mut x_mat: Vec<Vec<f64>> = Vec::new();
        let mut y_vec: Vec<f64> = Vec::new();
        let mut t_idx = 0usize;
        for t in 1..series.len() {
            if !series[t].2 {
                continue;
            }
            let (Some(yt), Some(yt1)) = (series[t].1, series[t - 1].1) else {
                continue;
            };
            t_idx += 1;
            let mut row = vec![yt1];
            if trend {
                row.push(t_idx as f64);
            }
            if !noconstant {
                row.push(1.0);
            }
            x_mat.push(row);
            y_vec.push(yt);
        }
        let n = y_vec.len();
        let p = x_mat.first().map(|r| r.len()).unwrap_or(0);
        if n <= p {
            return Err("insufficient observations for pperron".to_string());
        }
        let n_f = n as f64;
        // Default Newey-West lags: floor(4 * (T/100)^(2/9))
        let q = lags_opt.unwrap_or_else(|| (4.0 * (n_f / 100.0).powf(2.0 / 9.0)).floor() as usize);
        let (beta, r_mat, rank) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
        let mut u = vec![0.0; n];
        let mut rss = 0.0;
        for i in 0..n {
            let yhat: f64 = (0..p).map(|j| x_mat[i][j] * beta[j]).sum();
            u[i] = y_vec[i] - yhat;
            rss += u[i] * u[i];
        }
        let s2 = rss / ((n - rank) as f64);
        let gamma0 = rss / n_f;
        let mut lambda2 = gamma0;
        for j in 1..=q.min(n - 1) {
            let mut gj = 0.0;
            for t in j..n {
                gj += u[t] * u[t - j];
            }
            gj /= n_f;
            let wj = 1.0 - (j as f64) / ((q + 1) as f64);
            lambda2 += 2.0 * wj * gj;
        }
        let xtx_inv = crate::regression::compute_xtx_inv_pub(&r_mat, p);
        let se_rho = (s2 * xtx_inv[0][0]).max(0.0).sqrt();
        let rho_hat = beta[0];
        let t_ols = (rho_hat - 1.0) / se_rho;

        // Exact Phillips-Perron (1988) / Hamilton (1994 ch. 17) Z(rho) and Z(t)
        let z_rho = n_f * (rho_hat - 1.0) - 0.5 * (n_f * n_f * se_rho * se_rho / s2) * (lambda2 - gamma0);
        let z_t = (gamma0 / lambda2).sqrt() * t_ols
            - (0.5 * (lambda2 - gamma0) / lambda2.sqrt()) * (n_f * se_rho / s2.sqrt());

        if !quiet {
            println!("Phillips-Perron test for unit root     Number of obs = {n}   Newey-West lags = {q}");
            println!("  Z(rho) = {z_rho:.3},  Z(t) = {z_t:.3}");
            if show_reg {
                println!("  L1.{varname}: coef = {:.7}, SE = {:.7}", rho_hat, se_rho);
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n_f));
        r_map.insert("lags".to_string(), Cell::Number(q as f64));
        r_map.insert("Zrho".to_string(), Cell::Number(z_rho));
        r_map.insert("Zt".to_string(), Cell::Number(z_t));
        self.r_results = r_map;
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_var(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut lags: Vec<usize> = vec![1, 2];
        let mut noconstant = false;
        let mut lutstats = false;
        let mut dfk = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let parsed: Vec<usize> = parse_numlist(&inner)?
                    .into_iter()
                    .filter_map(|s| s.parse::<usize>().ok())
                    .filter(|&k| k >= 1)
                    .collect();
                if !parsed.is_empty() {
                    lags = parsed;
                }
            } else if is_noconstant_opt(&low) {
                noconstant = true;
            } else if low == "lutstats" || low == "lut" {
                lutstats = true;
            } else if low == "dfk" {
                dfk = true;
            } else if low == "nolog" || low == "noisure" {
                // accepted
            } else {
                return Err(format!("var option is not implemented: {opt}"));
            }
        }
        let maxlag = *lags.iter().max().unwrap_or(&2);
        let (var_names, rows_all, sel_mask, time_vals, orig_rows, ds_nrows, tfmt) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.is_empty() {
                return Err("var requires at least one dependent variable".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let tfmt = tcol
                .map(|c| ds.variables[c].format.clone())
                .unwrap_or_default();
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, r)
                })
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rows_all: Vec<Option<Vec<f64>>> = Vec::with_capacity(order.len());
            let mut sel_mask: Vec<bool> = Vec::with_capacity(order.len());
            let mut time_vals: Vec<f64> = Vec::with_capacity(order.len());
            let mut orig_rows: Vec<usize> = Vec::with_capacity(order.len());
            for (tv, r) in order {
                time_vals.push(tv);
                sel_mask.push(mask[r]);
                orig_rows.push(r);
                let mut vals = Vec::with_capacity(cols.len());
                let mut ok = true;
                for &c in &cols {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        vals.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                rows_all.push(if ok { Some(vals) } else { None });
            }
            let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (names, rows_all, sel_mask, time_vals, orig_rows, ds.row_count(), tfmt)
        };

        let k_vars = var_names.len();
        let mut sample_t: Vec<usize> = Vec::new();
        for t in maxlag..rows_all.len() {
            if !sel_mask[t] || rows_all[t].is_none() {
                continue;
            }
            if lags.iter().all(|&l| rows_all[t - l].is_some()) {
                sample_t.push(t);
            }
        }
        let n_obs = sample_t.len();
        let p_cols = k_vars * lags.len() + usize::from(!noconstant);
        if n_obs <= p_cols {
            return Err("insufficient observations for var".to_string());
        }

        // Build regressor names and design matrix (Stata order: for each var, L1..Lp, then _cons)
        let mut reg_names: Vec<String> = Vec::with_capacity(p_cols);
        for vn in &var_names {
            for &l in &lags {
                reg_names.push(format!("L{l}.{vn}"));
            }
        }
        if !noconstant {
            reg_names.push("_cons".to_string());
        }
        let mut x_mat: Vec<Vec<f64>> = Vec::with_capacity(n_obs);
        for &t in &sample_t {
            let mut row = Vec::with_capacity(p_cols);
            for v_idx in 0..k_vars {
                for &l in &lags {
                    row.push(rows_all[t - l].as_ref().unwrap()[v_idx]);
                }
            }
            if !noconstant {
                row.push(1.0);
            }
            x_mat.push(row);
        }

        let mut betas: Vec<Vec<f64>> = Vec::with_capacity(k_vars);
        let mut resids = vec![vec![0.0; k_vars]; n_obs];
        let mut r_mat_shared: Vec<Vec<f64>> = Vec::new();
        let mut eq_r2 = vec![0.0; k_vars];
        for eq in 0..k_vars {
            let y_vec: Vec<f64> = sample_t
                .iter()
                .map(|&t| rows_all[t].as_ref().unwrap()[eq])
                .collect();
            let (beta, r_mat, _) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
            if eq == 0 {
                r_mat_shared = r_mat;
            }
            let ybar: f64 = y_vec.iter().sum::<f64>() / (n_obs as f64);
            let mut rss = 0.0;
            let mut tss = 0.0;
            for i in 0..n_obs {
                let yhat: f64 = (0..p_cols).map(|j| x_mat[i][j] * beta[j]).sum();
                let e = y_vec[i] - yhat;
                resids[i][eq] = e;
                rss += e * e;
                tss += (y_vec[i] - ybar).powi(2);
            }
            eq_r2[eq] = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
            betas.push(beta);
        }
        let t_f = n_obs as f64;
        let k_f = k_vars as f64;
        let denom_s = if dfk { (n_obs - p_cols) as f64 } else { t_f };
        let mut sigma_ml = vec![vec![0.0; k_vars]; k_vars];
        for row in &resids {
            for a in 0..k_vars {
                for b in 0..k_vars {
                    sigma_ml[a][b] += row[a] * row[b];
                }
            }
        }
        for row in &mut sigma_ml {
            for v in row.iter_mut() {
                *v /= t_f;
            }
        }
        let (evals, _) = crate::regression::jacobi_eigen_symmetric(&sigma_ml);
        let det_sig: f64 = evals.iter().copied().map(|v| v.max(1e-300)).product();
        let ln_det = det_sig.ln();
        let ll = -0.5 * t_f * (k_f * (2.0 * std::f64::consts::PI).ln() + ln_det + k_f);
        let fpe = det_sig * ((t_f + (p_cols as f64)) / (t_f - (p_cols as f64))).powf(k_f);
        let n_params = (k_vars * p_cols) as f64;
        let (aic, hqic, sbic) = if lutstats {
            let k2p = (k_vars * k_vars * lags.len()) as f64;
            (
                ln_det + 2.0 * k2p / t_f,
                ln_det + 2.0 * t_f.ln().ln() * k2p / t_f,
                ln_det + t_f.ln() * k2p / t_f,
            )
        } else {
            (
                -2.0 * ll / t_f + 2.0 * n_params / t_f,
                -2.0 * ll / t_f + 2.0 * t_f.ln().ln() * n_params / t_f,
                -2.0 * ll / t_f + t_f.ln() * n_params / t_f,
            )
        };

        let xtx_inv = crate::regression::compute_xtx_inv_pub(&r_mat_shared, p_cols);
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        let mut b_flat = Vec::with_capacity(k_vars * p_cols);
        let mut col_names = Vec::with_capacity(k_vars * p_cols);
        let mut col_eqs = Vec::with_capacity(k_vars * p_cols);
        for eq in 0..k_vars {
            let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
            for j in 0..p_cols {
                let key = format!("{}:{}", var_names[eq], reg_names[j]);
                let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                bmap.insert(key.clone(), betas[eq][j]);
                semap.insert(key, se);
                b_flat.push(betas[eq][j]);
                col_names.push(reg_names[j].clone());
                col_eqs.push(var_names[eq].clone());
            }
        }
        let dim = k_vars * p_cols;
        let mut v_flat = vec![0.0_f64; dim * dim];
        for eq1 in 0..k_vars {
            for eq2 in 0..k_vars {
                let s_ij = sigma_ml[eq1][eq2] * t_f / denom_s;
                for j1 in 0..p_cols {
                    for j2 in 0..p_cols {
                        v_flat[(eq1 * p_cols + j1) * dim + (eq2 * p_cols + j2)] =
                            s_ij * xtx_inv[j1][j2];
                    }
                }
            }
        }
        let mut b_mat = StataMatrix::new(1, dim, b_flat);
        b_mat.col_names = col_names.clone();
        b_mat.col_eqs = col_eqs.clone();
        let mut v_mat = StataMatrix::new(dim, dim, v_flat);
        v_mat.col_names = col_names.clone();
        v_mat.col_eqs = col_eqs.clone();
        v_mat.row_names = col_names;
        v_mat.row_eqs = col_eqs;

        // Per-equation Wald chi2 test of all non-constant lags = 0
        let n_noncons = p_cols - usize::from(!noconstant);
        let mut eq_chi2 = vec![0.0_f64; k_vars];
        let mut eq_p = vec![f64::NAN; k_vars];
        for eq in 0..k_vars {
            if n_noncons > 0 {
                let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
                let mut v_sub = vec![vec![0.0_f64; n_noncons]; n_noncons];
                for a in 0..n_noncons {
                    for b in 0..n_noncons {
                        v_sub[a][b] = s_ii * xtx_inv[a][b];
                    }
                }
                if let Ok(v_inv) = crate::regression::invert_matrix(&v_sub) {
                    let mut q = 0.0_f64;
                    for a in 0..n_noncons {
                        for b in 0..n_noncons {
                            q += betas[eq][a] * v_inv[a][b] * betas[eq][b];
                        }
                    }
                    if q.is_finite() && q >= 0.0 {
                        eq_chi2[eq] = q;
                        eq_p[eq] = crate::regression::chi2_sf(q, n_noncons as f64);
                    }
                }
            }
        }

        if !quiet {
            let fmt_tv = |v: f64| -> String {
                if !tfmt.is_empty() && tfmt.starts_with('%') {
                    crate::expression::format_with_stata_fmt_in_dir(v, &tfmt, Some(&self.cwd))
                } else {
                    super::coef_table::fmt_g(v, 10)
                }
            };
            let tmin_s = sample_t.first().map(|&t| fmt_tv(time_vals[t])).unwrap_or_default();
            let tmax_s = sample_t.last().map(|&t| fmt_tv(time_vals[t])).unwrap_or_default();
            let zcrit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
            println!();
            println!("Vector autoregression");
            println!();
            println!("Sample: {tmin_s} thru {tmax_s:<20}Number of obs     = {:>10}", n_obs);
            println!("Log likelihood = {:<27.4}AIC               = {:>10.6}", ll, aic);
            println!("FPE            = {:<27.6}HQIC              = {:>10.6}", fpe, hqic);
            println!("Det(Sigma_ml)  = {:<27.6}SBIC              = {:>10.6}", det_sig, sbic);
            println!();
            println!("Equation           Parms      RMSE     R-sq      chi2        P>chi2");
            println!("--------------------------------------------------------------------");
            for eq in 0..k_vars {
                let rmse = (sigma_ml[eq][eq] * t_f / ((n_obs - p_cols) as f64)).sqrt();
                println!(
                    "{:<18} {:>5}  {:>9.6} {:>7.4}  {:>10.4}     {:>6.4}",
                    var_names[eq], p_cols, rmse, eq_r2[eq], eq_chi2[eq], eq_p[eq]
                );
            }
            println!("--------------------------------------------------------------------");
            println!();
            let level_i = if (self.level - self.level.round()).abs() < 1e-6 {
                format!("{}", self.level.round() as i64)
            } else {
                format!("{}", self.level)
            };
            println!(
                "{:>12} | Coefficient  Std. err.      z    P>|z|     [{}% conf. interval]",
                "", level_i
            );
            println!("-------------+----------------------------------------------------------------");
            for eq in 0..k_vars {
                let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
                println!("{:<12} |", var_names[eq]);
                for (vi, vn) in var_names.iter().enumerate() {
                    println!("{:>12} |", vn);
                    for (li, &lag) in lags.iter().enumerate() {
                        let j = vi * lags.len() + li;
                        let coef = betas[eq][j];
                        let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                        let z = if se > 0.0 { coef / se } else { f64::NAN };
                        let p = if z.is_finite() { 2.0 * crate::regression::normal_cdf(-z.abs()) } else { f64::NAN };
                        let lo = coef - zcrit * se;
                        let hi = coef + zcrit * se;
                        println!(
                            "{:>12} |  {:>10.7}  {:>9.7} {:>6.2}   {:>5.3}    {:>10.7}  {:>10.7}",
                            format!("L{lag}."), coef, se, z, p, lo, hi
                        );
                    }
                }
                if !noconstant {
                    let j = p_cols - 1;
                    let coef = betas[eq][j];
                    let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                    let z = if se > 0.0 { coef / se } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * crate::regression::normal_cdf(-z.abs()) } else { f64::NAN };
                    let lo = coef - zcrit * se;
                    let hi = coef + zcrit * se;
                    println!(
                        "{:>12} |  {:>10.7}  {:>9.7} {:>6.2}   {:>5.3}    {:>10.7}  {:>10.7}",
                        "_cons", coef, se, z, p, lo, hi
                    );
                }
                println!("-------------+----------------------------------------------------------------");
            }
        }
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("var".to_string()));
        e_map.insert("depvar".to_string(), Cell::String(var_names.join(" ")));
        e_map.insert("eqnames".to_string(), Cell::String(var_names.join(" ")));
        e_map.insert("N".to_string(), Cell::Number(t_f));
        e_map.insert("ll".to_string(), Cell::Number(ll));
        e_map.insert("fpe".to_string(), Cell::Number(fpe));
        e_map.insert("detsig_ml".to_string(), Cell::Number(det_sig));
        e_map.insert("aic".to_string(), Cell::Number(aic));
        e_map.insert("hqic".to_string(), Cell::Number(hqic));
        e_map.insert("sbic".to_string(), Cell::Number(sbic));
        for eq in 0..k_vars {
            e_map.insert(format!("r2_{}", eq + 1), Cell::Number(eq_r2[eq]));
            e_map.insert(format!("chi2_{}", eq + 1), Cell::Number(eq_chi2[eq]));
            e_map.insert(format!("p_{}", eq + 1), Cell::Number(eq_p[eq]));
        }
        self.e_results = e_map;
        let mut sig_flat = Vec::with_capacity(k_vars * k_vars);
        for row in &sigma_ml {
            sig_flat.extend_from_slice(row);
        }
        self.e_matrices.clear();
        let mut sample_mask = vec![false; ds_nrows];
        for &t in &sample_t {
            sample_mask[orig_rows[t]] = true;
        }
        self.e_sample = Some(sample_mask);
        self.last_regression = None;
        self.last_capm = None;
        self.last_arima = None;
        self.last_arch = None;
        self.last_dsge = None;
        self.last_choice_model = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_erm = None;
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices
            .insert("Sigma".to_string(), StataMatrix::new(k_vars, k_vars, sig_flat));
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        Ok(())
    }
}

/// Compute exact Kaplan–Meier product-limit survival curve `(t, S(t), Greenwood SE)`
/// for observations `(t0, t, failed)`.
fn km_curve(obs: &[(f64, f64, bool)]) -> Vec<(f64, f64, f64)> {
    let mut fail_times: Vec<f64> = obs
        .iter()
        .filter(|&&(_, _, d)| d)
        .map(|&(_, t, _)| t)
        .collect();
    fail_times.sort_by(|a, b| a.total_cmp(b));
    fail_times.dedup_by(|a, b| (*a - *b).abs() < 1e-12);

    let mut out = Vec::with_capacity(fail_times.len());
    let mut surv = 1.0_f64;
    let mut greenwood_sum = 0.0_f64;
    for ti in fail_times {
        let mut n_i = 0.0_f64;
        let mut d_i = 0.0_f64;
        for &(t0, t, d) in obs {
            if t0 < ti && ti <= t {
                n_i += 1.0;
            }
            if d && (t - ti).abs() < 1e-12 {
                d_i += 1.0;
            }
        }
        if n_i <= 0.0 || d_i <= 0.0 {
            continue;
        }
        surv *= (n_i - d_i) / n_i;
        if n_i > d_i {
            greenwood_sum += d_i / (n_i * (n_i - d_i));
        }
        let se = if surv > 0.0 {
            surv * greenwood_sum.sqrt()
        } else {
            0.0
        };
        out.push((ti, surv, se));
    }
    out
}
