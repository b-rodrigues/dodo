use super::*;
use crate::output::println;

impl Interpreter {

    pub(super) fn exec_mi(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (raw_sub, after) = split_word(trimmed);
        let sub_clean = raw_sub.trim_end_matches([',', ':']);
        let rest_after_sub = &trimmed[sub_clean.len()..];
        match sub_clean.to_ascii_lowercase().as_str() {
            "set" => self.exec_mi_set(after.trim()),
            "register" | "reg" => self.exec_mi_register(after.trim()),
            "query" | "q" => {
                let style_str = match self.mi.style {
                    Some(MiStyle::Wide) => "wide",
                    Some(MiStyle::Mlong) => "mlong",
                    Some(MiStyle::Flong) => "flong",
                    None => "none",
                };
                self.r_results.clear();
                self.r_results
                    .insert("style".to_string(), Cell::String(style_str.to_string()));
                self.r_results
                    .insert("M".to_string(), Cell::Number(self.mi.m_count as f64));
                self.r_results.insert(
                    "ivars".to_string(),
                    Cell::String(self.mi.imputed_vars.join(" ")),
                );
                if !quiet {
                    println!(
                        "mi style: {style_str}; M = {}; imputed: {}",
                        self.mi.m_count,
                        self.mi.imputed_vars.join(" ")
                    );
                }
                Ok(())
            }
            "unset" => {
                self.mi.reset();
                Ok(())
            }
            "impute" | "imp" => self.exec_mi_impute(rest_after_sub.trim(), quiet),
            "estimate" | "est" => self.exec_mi_estimate(rest_after_sub.trim(), quiet),
            "convert" | "conv" => self.exec_mi_convert(rest_after_sub.trim()),
            "extract" | "ext" => self.exec_mi_extract(rest_after_sub.trim()),
            "test" => self.exec_mi_test(rest_after_sub.trim(), quiet),
            "passive" | "pas" => self.exec_mi_passive(rest_after_sub.trim(), quiet),
            "xeq" => self.exec_mi_xeq(rest_after_sub.trim(), quiet),
            "describe" | "des" | "d" => self.exec_mi_describe(quiet),
            other => Err(subcommand_err("mi", other)),
        }
    }

    pub(super) fn exec_mi_set(&mut self, rest: &str) -> Result<(), String> {
        let (style_word, _) = split_word(rest.trim());
        let style = match style_word.to_ascii_lowercase().as_str() {
            "wide" => MiStyle::Wide,
            "mlong" => MiStyle::Mlong,
            "flong" => MiStyle::Flong,
            other => return Err(format!("mi set style '{other}' is not supported (use wide, mlong, or flong)")),
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n = ds.row_count();
        if ds.variable_index("_mi_miss").is_none() {
            ds.add_variable("_mi_miss".to_string(), VariableType::Byte, vec![Cell::Number(0.0); n])?;
        }
        if matches!(style, MiStyle::Mlong | MiStyle::Flong) {
            if ds.variable_index("_mi_m").is_none() {
                ds.add_variable("_mi_m".to_string(), VariableType::Long, vec![Cell::Number(0.0); n])?;
            }
            if ds.variable_index("_mi_id").is_none() {
                let ids: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
                ds.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
            }
        }
        self.mi.style = Some(style);
        self.mi.m_count = 0;
        Ok(())
    }

    pub(super) fn exec_mi_register(&mut self, rest: &str) -> Result<(), String> {
        let (kind_word, vars_str) = split_word(rest.trim());
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, vars_str.trim())?;
        let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        match kind_word.to_ascii_lowercase().as_str() {
            "imputed" | "imp" => {
                for name in names {
                    if !self.mi.imputed_vars.contains(&name) {
                        self.mi.imputed_vars.push(name);
                    }
                }
                if let Some(miss_col) = ds.variable_index("_mi_miss") {
                    let imp_cols: Vec<usize> = self
                        .mi
                        .imputed_vars
                        .iter()
                        .filter_map(|v| ds.variable_index(v))
                        .collect();
                    for row in &mut ds.rows {
                        if imp_cols.iter().any(|&c| row[c].is_missing()) {
                            row[miss_col] = Cell::Number(1.0);
                        }
                    }
                }
                Ok(())
            }
            "regular" | "reg" => {
                for name in names {
                    if !self.mi.regular_vars.contains(&name) {
                        self.mi.regular_vars.push(name);
                    }
                }
                Ok(())
            }
            "passive" | "pas" => {
                for name in names {
                    if !self.mi.passive_vars.contains(&name) {
                        self.mi.passive_vars.push(name);
                    }
                }
                Ok(())
            }
            other => Err(format!("mi register '{other}' is not implemented")),
        }
    }

    pub(super) fn exec_mi_impute(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.mi.style.unwrap_or(MiStyle::Wide);
        let (method_word, after_method) = split_word(rest.trim());
        let method = method_word.to_ascii_lowercase();
        let (main, options) = split_comma(after_method.trim());

        let mut add_m: usize = 0;
        let mut knn: usize = 1;
        let mut burnin: usize = if method == "mvn" { 100 } else { 10 };
        let mut burnbetween: usize = 100;
        let mut seed_opt: Option<u64> = None;
        let mut by_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                add_m = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid add(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["knn"]) {
                knn = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid knn(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["burnin", "burn"]) {
                burnin = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid burnin(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["burnbetween", "burnb"]) {
                burnbetween = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid burnbetween(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let (by_main, _) = split_comma(&inner);
                by_vars = split_names(by_main);
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("mi impute invalid rseed(): {inner}"))?,
                );
            } else if opt.eq_ignore_ascii_case("force")
                || opt.eq_ignore_ascii_case("noisily")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("dryrun")
                || opt.eq_ignore_ascii_case("augment")
            {
                // accepted options
            } else {
                return Err(format!("mi impute option is not implemented: {opt}"));
            }
        }
        if add_m == 0 {
            return Err("mi impute requires add(#) with # >= 1".to_string());
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }

        // Base m=0 dataset
        let base_ds = self.extract_mi_m0_dataset()?;
        let rng = MiRng::new(&self.rng_state);

        // Build per-imputation completed maps: imp_idx -> (varname -> Vec<Cell>)
        let mut per_m_vals: Vec<HashMap<String, Vec<Cell>>> =
            (0..add_m).map(|_| HashMap::new()).collect();
        let mut imputed_var_list: Vec<String> = Vec::new();
        let n_base = base_ds.row_count();

        // Build row-index subgroups (single group if `by()` was not specified)
        let subgroups: Vec<Vec<usize>> = if by_vars.is_empty() {
            vec![(0..n_base).collect()]
        } else {
            let by_cols: Vec<usize> = by_vars
                .iter()
                .map(|v| base_ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let mut gmap: HashMap<String, Vec<usize>> = HashMap::new();
            for r in 0..n_base {
                let key = by_cols
                    .iter()
                    .map(|&c| format!("{:?}", base_ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                gmap.entry(key).or_default().push(r);
            }
            let mut gs: Vec<Vec<usize>> = gmap.into_values().collect();
            gs.sort_by_key(|g| g[0]);
            gs
        };

        let make_sub_ds = |rows_idx: &[usize]| -> Dataset {
            let mut sub = base_ds.clone();
            sub.rows = rows_idx.iter().map(|&r| base_ds.rows[r].clone()).collect();
            sub
        };

        match method.as_str() {
            "regress" | "reg" | "pmm" | "logit" | "poisson" | "ologit" | "mlogit" => {
                // Syntax: `ivar [=] indepvars`
                let cleaned = main.replace('=', " ");
                let toks = split_names(&cleaned);
                if toks.is_empty() {
                    return Err(format!("mi impute {method} requires an imputation variable"));
                }
                let ivar = toks[0].clone();
                let rhs: Vec<String> = toks[1..].to_vec();
                imputed_var_list.push(ivar.clone());
                let ivar_col = base_ds.column_index(&ivar)?;
                let mut combined: Vec<Vec<Cell>> = (0..add_m)
                    .map(|_| (0..n_base).map(|r| base_ds.rows[r][ivar_col].clone()).collect())
                    .collect();
                for grp in &subgroups {
                    let sub_ds = make_sub_ds(grp);
                    let draws = match method.as_str() {
                        "pmm" => impute_pmm_draws(&sub_ds, &ivar, &rhs, add_m, knn, &rng)?,
                        "logit" => impute_logit_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        "poisson" => impute_poisson_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        "ologit" => impute_ologit_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        "mlogit" => impute_mlogit_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        _ => impute_regress_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                    };
                    for (m_idx, col) in draws.into_iter().enumerate() {
                        for (sub_r, &orig_r) in grp.iter().enumerate() {
                            combined[m_idx][orig_r] = col[sub_r].clone();
                        }
                    }
                }
                for (m_idx, col) in combined.into_iter().enumerate() {
                    per_m_vals[m_idx].insert(ivar.clone(), col);
                }
            }
            "mvn" => {
                // Syntax: `ivarlist [= indepvars]`
                let (lhs_str, rhs_str) = if let Some(eq_pos) = main.find('=') {
                    (&main[..eq_pos], main[eq_pos + 1..].trim())
                } else {
                    (main.trim(), "")
                };
                let ivars = split_names(lhs_str);
                if ivars.is_empty() {
                    return Err("mi impute mvn requires at least one imputation variable".to_string());
                }
                let rhs = split_names(rhs_str);
                for v in &ivars {
                    imputed_var_list.push(v.clone());
                }
                let ivar_cols: Vec<usize> = ivars
                    .iter()
                    .map(|v| base_ds.column_index(v))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut combined: Vec<Vec<Vec<Cell>>> = (0..add_m)
                    .map(|_| {
                        ivar_cols
                            .iter()
                            .map(|&c| (0..n_base).map(|r| base_ds.rows[r][c].clone()).collect())
                            .collect()
                    })
                    .collect();
                for grp in &subgroups {
                    let sub_ds = make_sub_ds(grp);
                    let draws =
                        impute_mvn_draws(&sub_ds, &ivars, &rhs, add_m, burnin, burnbetween, &rng)?;
                    for (m_idx, m_cols) in draws.into_iter().enumerate() {
                        for (v_idx, col) in m_cols.into_iter().enumerate() {
                            for (sub_r, &orig_r) in grp.iter().enumerate() {
                                combined[m_idx][v_idx][orig_r] = col[sub_r].clone();
                            }
                        }
                    }
                }
                for (m_idx, m_cols) in combined.into_iter().enumerate() {
                    for (v_idx, col) in m_cols.into_iter().enumerate() {
                        per_m_vals[m_idx].insert(ivars[v_idx].clone(), col);
                    }
                }
            }
            "monotone" | "chained" => {
                // Parse `(submethod[, opts]) varlist ... [= common_rhs]`
                let (lhs_spec, common_rhs_str) = if let Some(eq_pos) = main.find('=') {
                    (&main[..eq_pos], main[eq_pos + 1..].trim())
                } else {
                    (main.trim(), "")
                };
                let common_rhs = split_names(common_rhs_str);
                // Parse groups of `(method) var1 var2 ...`
                let mut specs: Vec<(String, usize, String)> = Vec::new(); // (submethod, knn, varname)
                let mut cur_method = "regress".to_string();
                let mut cur_knn = knn;
                let mut i = 0usize;
                let bytes = lhs_spec.as_bytes();
                while i < bytes.len() {
                    while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                        i += 1;
                    }
                    if i >= bytes.len() {
                        break;
                    }
                    if bytes[i] == b'(' {
                        let start = i + 1;
                        let mut depth = 1usize;
                        i += 1;
                        while i < bytes.len() && depth > 0 {
                            if bytes[i] == b'(' {
                                depth += 1;
                            } else if bytes[i] == b')' {
                                depth -= 1;
                            }
                            i += 1;
                        }
                        let inner = &lhs_spec[start..i.saturating_sub(1)];
                        let (m_part, m_opts) = split_comma(inner);
                        cur_method = m_part.trim().to_ascii_lowercase();
                        cur_knn = knn;
                        for o in split_option_tokens(m_opts) {
                            if let Some(k_str) = parse_paren_option(&o, &["knn"]) {
                                if let Ok(kv) = k_str.trim().parse::<usize>() {
                                    cur_knn = kv;
                                }
                            }
                        }
                    } else {
                        let start = i;
                        while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'(' {
                            i += 1;
                        }
                        let vname = lhs_spec[start..i].trim().to_string();
                        if !vname.is_empty() {
                            specs.push((cur_method.clone(), cur_knn, vname.clone()));
                            if !imputed_var_list.contains(&vname) {
                                imputed_var_list.push(vname);
                            }
                        }
                    }
                }
                if specs.is_empty() {
                    return Err(format!("mi impute {method} requires at least one variable"));
                }

                if method == "monotone" {
                    // For each imputation m, sequentially impute each variable conditioning on common_rhs + previously imputed vars
                    for m_vals in &mut per_m_vals {
                        let mut work_ds = base_ds.clone();
                        let mut prev_vars: Vec<String> = Vec::new();
                        for (subm, sknn, vname) in &specs {
                            let mut rhs = common_rhs.clone();
                            rhs.extend(prev_vars.iter().cloned());
                            let draw = match subm.as_str() {
                                "pmm" => impute_pmm_draws(&work_ds, vname, &rhs, 1, *sknn, &rng)?,
                                "logit" => impute_logit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                "poisson" => impute_poisson_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                "ologit" => impute_ologit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                "mlogit" => impute_mlogit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                _ => impute_regress_draws(&work_ds, vname, &rhs, 1, &rng)?,
                            };
                            let col_vals = draw.into_iter().next().unwrap();
                            let vcol = work_ds.column_index(vname)?;
                            for (r, cell) in col_vals.iter().enumerate() {
                                work_ds.rows[r][vcol] = cell.clone();
                            }
                            m_vals.insert(vname.clone(), col_vals);
                            prev_vars.push(vname.clone());
                        }
                    }
                } else {
                    // Chained equations (FCS / MICE) with burn-in sweeps
                    let n_rows = base_ds.row_count();
                    let miss_masks: Vec<Vec<bool>> = specs
                        .iter()
                        .map(|(_, _, v)| {
                            let c = base_ds.column_index(v).unwrap();
                            (0..n_rows).map(|r| base_ds.rows[r][c].is_missing()).collect()
                        })
                        .collect();
                    let obs_pools: Vec<Vec<Cell>> = specs
                        .iter()
                        .map(|(_, _, v)| {
                            let c = base_ds.column_index(v).unwrap();
                            base_ds
                                .rows
                                .iter()
                                .filter(|row| !row[c].is_missing())
                                .map(|row| row[c].clone())
                                .collect()
                        })
                        .collect();

                    for m_vals in &mut per_m_vals {
                        let mut work_ds = base_ds.clone();
                        // Random initialization from observed marginal distributions
                        for (s_idx, (_, _, vname)) in specs.iter().enumerate() {
                            let vcol = work_ds.column_index(vname)?;
                            let pool = &obs_pools[s_idx];
                            if pool.is_empty() {
                                return Err(format!("mi impute chained: variable '{vname}' has no observed values"));
                            }
                            for (r, &is_miss) in miss_masks[s_idx].iter().enumerate() {
                                if is_miss {
                                    work_ds.rows[r][vcol] = pool[rng.pick_index(pool.len())].clone();
                                }
                            }
                        }
                        // Burn-in Gibbs sweeps
                        for _ in 0..burnin.max(1) {
                            for (s_idx, (subm, sknn, vname)) in specs.iter().enumerate() {
                                let vcol = work_ds.column_index(vname)?;
                                // Restore missingness in target variable before regressing on current others
                                for (r, &is_miss) in miss_masks[s_idx].iter().enumerate() {
                                    if is_miss {
                                        work_ds.rows[r][vcol] = Cell::Missing;
                                    }
                                }
                                let mut rhs = common_rhs.clone();
                                for (o_idx, (_, _, ov)) in specs.iter().enumerate() {
                                    if o_idx != s_idx {
                                        rhs.push(ov.clone());
                                    }
                                }
                                let draw = match subm.as_str() {
                                    "pmm" => impute_pmm_draws(&work_ds, vname, &rhs, 1, *sknn, &rng)?,
                                    "logit" => impute_logit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    "poisson" => impute_poisson_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    "ologit" => impute_ologit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    "mlogit" => impute_mlogit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    _ => impute_regress_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                };
                                let col_vals = draw.into_iter().next().unwrap();
                                for (r, cell) in col_vals.iter().enumerate() {
                                    work_ds.rows[r][vcol] = cell.clone();
                                }
                            }
                        }
                        for (_, _, vname) in &specs {
                            let vcol = work_ds.column_index(vname)?;
                            let vals: Vec<Cell> = work_ds.rows.iter().map(|r| r[vcol].clone()).collect();
                            m_vals.insert(vname.clone(), vals);
                        }
                    }
                }
            }
            other => return Err(format!("mi impute method '{other}' is not implemented")),
        }

        // Write imputations into dataset according to MI style
        let start_m = self.mi.m_count + 1;
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for v in &imputed_var_list {
            if !self.mi.imputed_vars.contains(v) {
                self.mi.imputed_vars.push(v.clone());
            }
        }
        match style {
            MiStyle::Wide => {
                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = start_m + offset;
                    for vname in &imputed_var_list {
                        if let Some(vals) = m_map.get(vname) {
                            let vcol = ds.column_index(vname)?;
                            let stype = ds.variables[vcol].storage_type;
                            let wide_name = format!("_{m_num}_{vname}");
                            ds.add_variable(wide_name, stype, vals.clone())?;
                        }
                    }
                }
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let miss_col = ds.variable_index("_mi_miss");
                let base_rows = base_ds.rows.clone();
                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = start_m + offset;
                    for (r_idx, base_row) in base_rows.iter().enumerate() {
                        if style == MiStyle::Mlong {
                            if let Some(mc) = miss_col {
                                if base_row[mc].as_number().unwrap_or(0.0) == 0.0 {
                                    continue;
                                }
                            }
                        }
                        let mut new_row = base_row.clone();
                        new_row[m_col] = Cell::Number(m_num as f64);
                        new_row[id_col] = Cell::Number((r_idx + 1) as f64);
                        for (vname, vals) in &m_map {
                            if let Some(vc) = ds.variable_index(vname) {
                                new_row[vc] = vals[r_idx].clone();
                            }
                        }
                        ds.rows.push(new_row);
                    }
                }
            }
        }
        self.mi.m_count += add_m;
        if !quiet {
            println!(
                "mi impute {method}: added {add_m} imputations (total M = {}) for {}",
                self.mi.m_count,
                imputed_var_list.join(" ")
            );
        }
        Ok(())
    }

    pub(super) fn extract_mi_m0_dataset(&self) -> Result<Dataset, String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if let Some(m_col) = ds.variable_index("_mi_m") {
            let mut m0 = ds.clone();
            m0.rows.retain(|r| r[m_col].as_number().unwrap_or(0.0) == 0.0);
            Ok(m0)
        } else {
            Ok(ds.clone())
        }
    }

    pub(super) fn detect_mi_m_count(&self) -> usize {
        if self.mi.m_count > 0 {
            return self.mi.m_count;
        }
        if let Some(ds) = &self.dataset {
            if let Some(m_col) = ds.variable_index("_mi_m") {
                let max_m = ds
                    .rows
                    .iter()
                    .filter_map(|r| r[m_col].as_number())
                    .fold(0.0_f64, f64::max) as usize;
                return max_m;
            }
        }
        0
    }

    pub(super) fn build_completed_dataset(&self, m_num: usize) -> Result<Dataset, String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if let Some(m_col) = ds.variable_index("_mi_m") {
            // flong or mlong
            let mut m_rows: Vec<Vec<Cell>> = ds
                .rows
                .iter()
                .filter(|r| (r[m_col].as_number().unwrap_or(-1.0) - (m_num as f64)).abs() < 1e-9)
                .cloned()
                .collect();
            if self.mi.style == Some(MiStyle::Mlong) {
                if let Some(miss_col) = ds.variable_index("_mi_miss") {
                    for r in &ds.rows {
                        if r[m_col].as_number().unwrap_or(-1.0) == 0.0
                            && r[miss_col].as_number().unwrap_or(0.0) == 0.0
                        {
                            m_rows.push(r.clone());
                        }
                    }
                }
                if let Some(id_col) = ds.variable_index("_mi_id") {
                    m_rows.sort_by(|a, b| {
                        let ka = a[id_col].as_number().unwrap_or(f64::INFINITY);
                        let kb = b[id_col].as_number().unwrap_or(f64::INFINITY);
                        ka.total_cmp(&kb)
                    });
                }
            }
            let mut out = ds.clone();
            out.rows = m_rows;
            return Ok(out);
        }
        // wide style: overlay `_{m_num}_{vname}` onto `vname`
        let mut out = ds.clone();
        let prefix = format!("_{m_num}_");
        let overlays: Vec<(usize, usize)> = ds
            .variables
            .iter()
            .enumerate()
            .filter_map(|(src_col, v)| {
                let base_name = v.name.strip_prefix(&prefix)?;
                let dst_col = ds.variable_index(base_name)?;
                Some((src_col, dst_col))
            })
            .collect();
        for row in &mut out.rows {
            for &(src_col, dst_col) in &overlays {
                row[dst_col] = row[src_col].clone();
            }
        }
        Ok(out)
    }

    pub(super) fn exec_mi_estimate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("mi estimate requires ': estimation_command'".to_string());
        };
        let mi_opts_str = rest[..colon_pos].trim();
        let est_cmd = rest[colon_pos + 1..].trim();
        let (_, options) = split_comma(mi_opts_str);

        let mut post = false;
        let mut nosmall = false;
        let mut nimp_opt: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("post") {
                post = true;
            } else if opt.eq_ignore_ascii_case("nosmall") {
                nosmall = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["nimputations", "nimp"]) {
                nimp_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("mi estimate invalid nimp(): {inner}"))?,
                );
            } else if opt.eq_ignore_ascii_case("vartable")
                || opt.eq_ignore_ascii_case("dftable")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("noisily")
                || opt.eq_ignore_ascii_case("cmdok")
                || opt.eq_ignore_ascii_case("esampvaryok")
            {
                // accepted display/compatibility options
            } else {
                return Err(format!("mi estimate option is not implemented: {opt}"));
            }
        }

        let total_m = self.detect_mi_m_count();
        if total_m < 2 {
            return Err("mi estimate requires at least 2 imputations".to_string());
        }
        let use_m = nimp_opt.unwrap_or(total_m).min(total_m);
        if use_m < 2 {
            return Err("mi estimate requires at least 2 imputations".to_string());
        }

        let saved_dataset = self.dataset.clone();
        let mut q_list: Vec<Vec<f64>> = Vec::with_capacity(use_m);
        let mut u_list: Vec<Vec<Vec<f64>>> = Vec::with_capacity(use_m);
        let mut n_list: Vec<usize> = Vec::with_capacity(use_m);
        let mut df_c_min: Option<f64> = None;
        let mut param_names: Vec<String> = Vec::new();
        let mut last_fit_template: Option<FittedRegression> = None;

        for m_num in 1..=use_m {
            self.dataset = saved_dataset.clone();
            let comp_ds = self.build_completed_dataset(m_num)?;
            self.dataset = Some(comp_ds);
            let run_res = self.exec_command(est_cmd, true);
            if let Err(err) = run_res {
                self.dataset = saved_dataset;
                return Err(err);
            }
            let reg = match self.active_regression_or_eclass() {
                Ok(r) => r,
                Err(_) => {
                    self.dataset = saved_dataset;
                    return Err("mi estimate: command did not produce estimation results".to_string());
                }
            };
            if param_names.is_empty() {
                param_names = reg.param_names();
            }
            q_list.push(reg.coefs.clone());
            u_list.push(reg.vcov.clone());
            n_list.push(reg.n_obs);
            if reg.df_r > 0 {
                let df_f = reg.df_r as f64;
                df_c_min = Some(match df_c_min {
                    Some(prev) => prev.min(df_f),
                    None => df_f,
                });
            }
            last_fit_template = Some(reg);
        }
        self.dataset = saved_dataset;

        let rubin = rubin_combine(param_names, &q_list, &u_list, &n_list, df_c_min, nosmall)?;

        // Populate e() scalars and matrices matching Stata `[MI] mi estimate`
        self.e_results.clear();
        self.e_results
            .insert("mi".to_string(), Cell::String("mi".to_string()));
        self.e_results
            .insert("prefix_mi".to_string(), Cell::String("mi estimate".to_string()));
        self.e_results
            .insert("M_mi".to_string(), Cell::Number(rubin.m as f64));
        self.e_results
            .insert("N_mi".to_string(), Cell::Number(rubin.n_min as f64));
        self.e_results
            .insert("N_min_mi".to_string(), Cell::Number(rubin.n_min as f64));
        self.e_results
            .insert("N_max_mi".to_string(), Cell::Number(rubin.n_max as f64));
        if let Some(dfc) = rubin.df_c {
            self.e_results.insert("df_c_mi".to_string(), Cell::Number(dfc));
        }
        let rvi_avg = if !rubin.rvi_mi.is_empty() {
            rubin.rvi_mi.iter().sum::<f64>() / (rubin.rvi_mi.len() as f64)
        } else {
            0.0
        };
        let fmi_max = rubin.fmi_mi.iter().copied().fold(0.0_f64, f64::max);
        self.e_results
            .insert("rvi_avg_mi".to_string(), Cell::Number(rvi_avg));
        self.e_results
            .insert("fmi_max_mi".to_string(), Cell::Number(fmi_max));

        let b_mat = vec_to_row_matrix(&rubin.b_mi, &rubin.param_names);
        let v_mat = sq_to_matrix(&rubin.v_mi, &rubin.param_names);
        let w_mat = sq_to_matrix(&rubin.w_mi, &rubin.param_names);
        let bvar_mat = sq_to_matrix(&rubin.b_var_mi, &rubin.param_names);
        let df_mat = vec_to_row_matrix(&rubin.df_mi, &rubin.param_names);
        let rvi_mat = vec_to_row_matrix(&rubin.rvi_mi, &rubin.param_names);
        let fmi_mat = vec_to_row_matrix(&rubin.fmi_mi, &rubin.param_names);
        let re_mat = vec_to_row_matrix(&rubin.re_mi, &rubin.param_names);

        self.e_matrices.clear();
        self.e_sample = None;
        self.e_matrices.insert("b_mi".to_string(), b_mat.clone());
        self.e_matrices.insert("V_mi".to_string(), v_mat.clone());
        self.e_matrices.insert("W_mi".to_string(), w_mat);
        self.e_matrices.insert("B_mi".to_string(), bvar_mat);
        self.e_matrices.insert("df_mi".to_string(), df_mat);
        self.e_matrices.insert("rvi_mi".to_string(), rvi_mat);
        self.e_matrices.insert("fmi_mi".to_string(), fmi_mat);
        self.e_matrices.insert("re_mi".to_string(), re_mat);

        if post {
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
        }
        // Always update _b[] / _se[] and last_regression with pooled estimates
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (i, name) in rubin.param_names.iter().enumerate() {
            b_map.insert(name.clone(), rubin.b_mi[i]);
            se_map.insert(name.clone(), rubin.se_mi[i]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        if let Some(mut tmpl) = last_fit_template {
            tmpl.coefs = rubin.b_mi.clone();
            tmpl.ses = rubin.se_mi.clone();
            tmpl.vcov = rubin.v_mi.clone();
            self.last_regression = Some(tmpl);
        }

        if !quiet {
            println!(
                "Multiple-imputation estimates   Imputations = {}   Number of obs = {}",
                rubin.m, rubin.n_min
            );
            println!("{:>14} | {:>11} {:>10} {:>8} {:>8} {:>8}", "Parameter", "Coef.", "Std. Err.", "df", "RVI", "FMI");
            for (i, name) in rubin.param_names.iter().enumerate() {
                println!(
                    "{name:>14} | {:>11.6} {:>10.6} {:>8.1} {:>8.4} {:>8.4}",
                    rubin.b_mi[i], rubin.se_mi[i], rubin.df_mi[i], rubin.rvi_mi[i], rubin.fmi_mi[i]
                );
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_passive(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmd = rest.trim().strip_prefix(':').unwrap_or(rest.trim()).trim();
        let total_m = self.detect_mi_m_count();
        if self.mi.style == Some(MiStyle::Wide) && total_m > 0 {
            let before_vars: Vec<String> = self
                .dataset
                .as_ref()
                .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                .unwrap_or_default();
            // Run on m=0 first
            self.exec_command(cmd, quiet)?;
            let after_vars: Vec<String> = self
                .dataset
                .as_ref()
                .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                .unwrap_or_default();
            let new_vars: Vec<String> = after_vars
                .iter()
                .filter(|v| !before_vars.contains(v))
                .cloned()
                .collect();
            for v in &new_vars {
                if !self.mi.passive_vars.contains(v) {
                    self.mi.passive_vars.push(v.clone());
                }
            }
            // Determine target variable(s): newly created var(s) or var named after replace
            let targets: Vec<String> = if !new_vars.is_empty() {
                new_vars
            } else {
                let (_, after_cmd) = split_word(cmd);
                let (vname, _) = split_word(after_cmd.trim());
                let vclean = vname.split('=').next().unwrap_or("").trim().to_string();
                if vclean.is_empty() {
                    Vec::new()
                } else {
                    vec![vclean]
                }
            };
            // Re-evaluate cmd on each completed dataset m=1..M and store `_{m}_{v}`
            let saved_ds = self.dataset.clone();
            let mut per_m_cols: Vec<(usize, String, VariableType, Vec<Cell>)> = Vec::new();
            for m_num in 1..=total_m {
                self.dataset = saved_ds.clone();
                let mut comp = self.build_completed_dataset(m_num)?;
                for t in &targets {
                    let _ = comp.drop_variable(t);
                }
                self.dataset = Some(comp);
                self.exec_command(cmd, true)?;
                if let Some(ds_m) = &self.dataset {
                    for t in &targets {
                        if let Some(col) = ds_m.variable_index(t) {
                            let stype = ds_m.variables[col].storage_type;
                            let vals: Vec<Cell> = ds_m.rows.iter().map(|r| r[col].clone()).collect();
                            per_m_cols.push((m_num, t.clone(), stype, vals));
                        }
                    }
                }
            }
            self.dataset = saved_ds;
            if let Some(ds) = self.dataset.as_mut() {
                for (m_num, t, stype, vals) in per_m_cols {
                    let wide_name = format!("_{m_num}_{t}");
                    let _ = ds.drop_variable(&wide_name);
                    ds.add_variable(wide_name, stype, vals)?;
                }
            }
            Ok(())
        } else {
            self.exec_command(cmd, quiet)?;
            Ok(())
        }
    }

    pub(super) fn exec_mi_extract(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let m_num: usize = main
            .trim()
            .parse()
            .map_err(|_| format!("mi extract requires an integer imputation number: {rest}"))?;
        let mut extracted = if m_num == 0 {
            self.extract_mi_m0_dataset()?
        } else {
            self.build_completed_dataset(m_num)?
        };
        // Drop MI system columns and wide `_{m}_*` columns
        let drop_names: Vec<String> = extracted
            .variables
            .iter()
            .filter(|v| {
                matches!(v.name.as_str(), "_mi_m" | "_mi_id" | "_mi_miss")
                    || (v.name.starts_with('_')
                        && v.name[1..]
                            .split_once('_')
                            .is_some_and(|(num, _)| !num.is_empty() && num.chars().all(|c| c.is_ascii_digit())))
            })
            .map(|v| v.name.clone())
            .collect();
        for name in drop_names {
            let _ = extracted.drop_variable(&name);
        }
        self.dataset = Some(extracted);
        self.mi.reset();
        Ok(())
    }

    pub(super) fn exec_mi_convert(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let target_style = match main.trim().to_ascii_lowercase().as_str() {
            "wide" => MiStyle::Wide,
            "mlong" => MiStyle::Mlong,
            "flong" => MiStyle::Flong,
            other => return Err(format!("mi convert style '{other}' is not supported")),
        };
        let total_m = self.detect_mi_m_count();
        let m0 = self.extract_mi_m0_dataset()?;
        let mut completed: Vec<Dataset> = Vec::with_capacity(total_m);
        for m_num in 1..=total_m {
            completed.push(self.build_completed_dataset(m_num)?);
        }

        // Clean m0 of existing MI helper columns
        let mut base = m0;
        let strip_names: Vec<String> = base
            .variables
            .iter()
            .filter(|v| {
                matches!(v.name.as_str(), "_mi_m" | "_mi_id" | "_mi_miss")
                    || (v.name.starts_with('_')
                        && v.name[1..]
                            .split_once('_')
                            .is_some_and(|(num, _)| !num.is_empty() && num.chars().all(|c| c.is_ascii_digit())))
            })
            .map(|v| v.name.clone())
            .collect();
        for name in strip_names {
            let _ = base.drop_variable(&name);
        }
        let n_base = base.row_count();
        let mut imp_and_pas = self.mi.imputed_vars.clone();
        for v in &self.mi.passive_vars {
            if !imp_and_pas.contains(v) {
                imp_and_pas.push(v.clone());
            }
        }
        let imp_cols: Vec<usize> = imp_and_pas
            .iter()
            .filter_map(|v| base.variable_index(v))
            .collect();
        let miss_flags: Vec<Cell> = base
            .rows
            .iter()
            .map(|r| {
                let is_m = imp_cols.iter().any(|&c| r[c].is_missing());
                Cell::Number(if is_m { 1.0 } else { 0.0 })
            })
            .collect();

        match target_style {
            MiStyle::Wide => {
                base.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for vname in &imp_and_pas {
                        if let Some(c) = comp.variable_index(vname) {
                            let stype = comp.variables[c].storage_type;
                            let vals: Vec<Cell> = comp.rows.iter().map(|r| r[c].clone()).collect();
                            base.add_variable(format!("_{m_num}_{vname}"), stype, vals)?;
                        }
                    }
                }
            }
            MiStyle::Flong | MiStyle::Mlong => {
                base.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags.clone())?;
                base.add_variable("_mi_m".to_string(), VariableType::Long, vec![Cell::Number(0.0); n_base])?;
                let ids: Vec<Cell> = (1..=n_base).map(|i| Cell::Number(i as f64)).collect();
                base.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                let m_col = base.column_index("_mi_m")?;
                let id_col = base.column_index("_mi_id")?;
                let miss_col = base.column_index("_mi_miss")?;
                let base_var_names: Vec<String> = base.variables.iter().map(|v| v.name.clone()).collect();
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for (r_idx, miss_flag) in miss_flags.iter().enumerate().take(n_base) {
                        if target_style == MiStyle::Mlong && miss_flag.as_number().unwrap_or(0.0) == 0.0 {
                            continue;
                        }
                        let mut new_row = vec![Cell::Missing; base_var_names.len()];
                        for (dst_c, vname) in base_var_names.iter().enumerate() {
                            if let Some(src_c) = comp.variable_index(vname) {
                                new_row[dst_c] = comp.rows[r_idx][src_c].clone();
                            }
                        }
                        new_row[m_col] = Cell::Number(m_num as f64);
                        new_row[id_col] = Cell::Number((r_idx + 1) as f64);
                        new_row[miss_col] = miss_flag.clone();
                        base.rows.push(new_row);
                    }
                }
            }
        }
        self.dataset = Some(base);
        self.mi.style = Some(target_style);
        self.mi.m_count = total_m;
        Ok(())
    }

    pub(super) fn exec_mi_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let test_vars = split_names(main.trim());
        if test_vars.is_empty() {
            return Err("mi test requires at least one variable name".to_string());
        }
        let b_mat = self
            .e_matrices
            .get("b_mi")
            .cloned()
            .ok_or_else(|| "mi test requires previous mi estimate results".to_string())?;
        let w_mat = self
            .e_matrices
            .get("W_mi")
            .cloned()
            .ok_or_else(|| "mi test requires e(W_mi)".to_string())?;
        let bvar_mat = self
            .e_matrices
            .get("B_mi")
            .cloned()
            .ok_or_else(|| "mi test requires e(B_mi)".to_string())?;
        let m_f = self
            .e_results
            .get("M_mi")
            .and_then(Cell::as_number)
            .ok_or_else(|| "mi test requires e(M_mi)".to_string())?;

        let mut idxs = Vec::with_capacity(test_vars.len());
        for tv in &test_vars {
            let pos = b_mat
                .col_names
                .iter()
                .position(|n| n == tv)
                .ok_or_else(|| format!("mi test: parameter '{tv}' not found in e(b_mi)"))?;
            idxs.push(pos);
        }
        let k = idxs.len();
        let p_all = b_mat.cols;
        let q_sub: Vec<f64> = idxs.iter().map(|&i| b_mat.data[i]).collect();
        let mut w_sub = vec![vec![0.0; k]; k];
        let mut b_sub = vec![vec![0.0; k]; k];
        for (ii, &ri) in idxs.iter().enumerate() {
            for (jj, &cj) in idxs.iter().enumerate() {
                w_sub[ii][jj] = w_mat.data[ri * p_all + cj];
                b_sub[ii][jj] = bvar_mat.data[ri * p_all + cj];
            }
        }
        let w_inv = invert_matrix(&w_sub)?;
        // Equal-FMI multivariate Wald F-test (Li et al. 1991 / [MI] mi estimate eq. 6):
        // r_avg = (1 + 1/M) * tr(B * W^-1) / k
        let mut tr_bw = 0.0;
        for i in 0..k {
            for j in 0..k {
                tr_bw += b_sub[i][j] * w_inv[j][i];
            }
        }
        let r_avg = ((1.0 + 1.0 / m_f) * tr_bw / (k as f64)).max(0.0);
        // W_stat = q' W^-1 q
        let mut quad = 0.0;
        for i in 0..k {
            for j in 0..k {
                quad += q_sub[i] * w_inv[i][j] * q_sub[j];
            }
        }
        let f_stat = (quad / ((k as f64) * (1.0 + r_avg))).max(0.0);
        // Denominator df (Li et al. 1991)
        let t_df = (k as f64) * (m_f - 1.0);
        let df_r = if r_avg < 1e-12 {
            1e9
        } else if t_df > 4.0 {
            4.0 + (t_df - 4.0) * (1.0 + (1.0 - 2.0 / t_df) / r_avg).powi(2)
        } else {
            0.5 * t_df * (1.0 + 1.0 / (k as f64)) * (1.0 + 1.0 / r_avg).powi(2)
        };
        let p_val = f_sf(f_stat, k as f64, df_r);

        self.r_results.clear();
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        self.r_results.insert("df".to_string(), Cell::Number(k as f64));
        self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_results.insert("rvi".to_string(), Cell::Number(r_avg));
        if !quiet {
            println!("mi test ({}): F({k}, {df_r:.2}) = {f_stat:.4}, Prob > F = {p_val:.4}", test_vars.join(" "));
        }
        Ok(())
    }

    pub(super) fn exec_mi_describe(&mut self, quiet: bool) -> Result<(), String> {
        let style_str = match self.mi.style {
            Some(MiStyle::Wide) => "wide",
            Some(MiStyle::Mlong) => "mlong",
            Some(MiStyle::Flong) => "flong",
            None => "none",
        };
        let m_count = self.detect_mi_m_count();
        let (n_total, n_incomplete) = if let Some(ds) = self.dataset.as_ref() {
            let m0_rows: Vec<&Vec<Cell>> = if let Some(mc) = ds.variable_index("_mi_m") {
                ds.rows
                    .iter()
                    .filter(|r| r[mc].as_number().unwrap_or(-1.0) == 0.0)
                    .collect()
            } else {
                ds.rows.iter().collect()
            };
            let n_tot = m0_rows.len();
            let imp_cols: Vec<usize> = self
                .mi
                .imputed_vars
                .iter()
                .filter_map(|v| ds.variable_index(v))
                .collect();
            let n_inc = m0_rows
                .iter()
                .filter(|r| imp_cols.iter().any(|&c| r[c].is_missing()))
                .count();
            (n_tot, n_inc)
        } else {
            (0, 0)
        };
        let n_complete = n_total.saturating_sub(n_incomplete);
        self.r_results.clear();
        self.r_results
            .insert("style".to_string(), Cell::String(style_str.to_string()));
        self.r_results
            .insert("M".to_string(), Cell::Number(m_count as f64));
        self.r_results
            .insert("N".to_string(), Cell::Number(n_total as f64));
        self.r_results
            .insert("N_complete".to_string(), Cell::Number(n_complete as f64));
        self.r_results
            .insert("N_incomplete".to_string(), Cell::Number(n_incomplete as f64));
        if !quiet {
            println!(
                "Style: {style_str}, M = {m_count}, Obs: {n_complete} complete + {n_incomplete} incomplete = {n_total} total"
            );
            println!("  Imputed: {}", self.mi.imputed_vars.join(" "));
            if !self.mi.passive_vars.is_empty() {
                println!("  Passive: {}", self.mi.passive_vars.join(" "));
            }
            if !self.mi.regular_vars.is_empty() {
                println!("  Regular: {}", self.mi.regular_vars.join(" "));
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_xeq(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("mi xeq requires ': command'".to_string());
        };
        let numlist_str = rest[..colon_pos].trim();
        let cmds_str = rest[colon_pos + 1..].trim();
        if cmds_str.is_empty() {
            return Err("mi xeq requires a command after ':'".to_string());
        }
        let total_m = self.detect_mi_m_count();
        let m_list: Vec<usize> = if numlist_str.is_empty() {
            (0..=total_m).collect()
        } else {
            let mut list = Vec::new();
            for tok in numlist_str.split_whitespace() {
                if let Some((a, b)) = tok.split_once('/') {
                    let lo: usize = a.parse().map_err(|_| format!("invalid mi xeq numlist: {tok}"))?;
                    let hi: usize = b.parse().map_err(|_| format!("invalid mi xeq numlist: {tok}"))?;
                    for v in lo..=hi {
                        list.push(v);
                    }
                } else {
                    let v: usize = tok.parse().map_err(|_| format!("invalid mi xeq numlist: {tok}"))?;
                    list.push(v);
                }
            }
            list
        };
        let saved_ds = self.dataset.clone();
        for m_num in m_list {
            if m_num > total_m {
                self.dataset = saved_ds;
                return Err(format!("mi xeq: m={m_num} exceeds M={total_m}"));
            }
            self.dataset = saved_ds.clone();
            let ds_m = if m_num == 0 {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                if let Some(m_col) = ds.variable_index("_mi_m") {
                    let mut out = ds.clone();
                    out.rows = ds
                        .rows
                        .iter()
                        .filter(|r| r[m_col].as_number().unwrap_or(-1.0) == 0.0)
                        .cloned()
                        .collect();
                    out
                } else {
                    ds.clone()
                }
            } else {
                self.build_completed_dataset(m_num)?
            };
            self.dataset = Some(ds_m);
            if !quiet {
                println!("m={m_num} data:");
            }
            for subcmd in cmds_str.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                if let Err(err) = self.exec_command(subcmd, quiet) {
                    self.dataset = saved_ds;
                    return Err(err);
                }
            }
        }
        self.dataset = saved_ds;
        Ok(())
    }
}
