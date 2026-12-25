use super::*;

impl Interpreter {

    pub(super) fn exec_bootstrap(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("bootstrap requires ': command'".to_string());
        };
        let bs_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("bootstrap requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(bs_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        let mut cluster_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("invalid seed({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_var = Some(inner);
            } else if opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("nowarn")
                || opt.eq_ignore_ascii_case("noheader")
                || opt.eq_ignore_ascii_case("nolegend")
                || parse_paren_option(&opt, &["level", "idcluster", "size", "saving"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("bootstrap option is not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n_orig = orig_ds.row_count();
        if n_orig < 2 {
            return Err("bootstrap requires at least 2 observations".to_string());
        }

        // Run command once on original data to get observed statistics
        self.exec_command(cmd, true)?;
        let orig_reg = self.last_regression.clone();
        let exp_specs = parse_exp_list(exp_str.trim())?;
        let (names, obs_vals, exprs_opt): (Vec<String>, Vec<f64>, Option<Vec<String>>) =
            if exp_specs.is_empty() {
                let reg = orig_reg
                    .as_ref()
                    .ok_or_else(|| "bootstrap: no estimation results found and no exp_list specified".to_string())?;
                (reg.param_names(), reg.coefs.clone(), None)
            } else {
                let mut ns = Vec::with_capacity(exp_specs.len());
                let mut vs = Vec::with_capacity(exp_specs.len());
                let mut es = Vec::with_capacity(exp_specs.len());
                for (n, e) in exp_specs {
                    let env = self.scalar_env();
                    let v = evaluate(&e, &env)?.as_number().unwrap_or(f64::NAN);
                    ns.push(n);
                    vs.push(v);
                    es.push(e);
                }
                (ns, vs, Some(es))
            };
        let k = names.len();

        // Precompute cluster/strata index groups if requested
        let cluster_groups: Option<Vec<Vec<usize>>> = if let Some(ref cvar) = cluster_var {
            let ccol = orig_ds.column_index(cvar)?;
            let mut map: HashMap<String, Vec<usize>> = HashMap::new();
            for (r, row) in orig_ds.rows.iter().enumerate() {
                let key = format!("{:?}", row[ccol]);
                map.entry(key).or_default().push(r);
            }
            let mut groups: Vec<Vec<usize>> = map.into_values().collect();
            groups.sort_by_key(|g| g[0]);
            Some(groups)
        } else {
            None
        };
        let strata_groups: Option<Vec<Vec<usize>>> = if cluster_groups.is_none() {
            if let Some(ref svar) = strata_var {
                let scol = orig_ds.column_index(svar)?;
                let mut map: HashMap<String, Vec<usize>> = HashMap::new();
                for (r, row) in orig_ds.rows.iter().enumerate() {
                    let key = format!("{:?}", row[scol]);
                    map.entry(key).or_default().push(r);
                }
                let mut groups: Vec<Vec<usize>> = map.into_values().collect();
                groups.sort_by_key(|g| g[0]);
                Some(groups)
            } else {
                None
            }
        } else {
            None
        };

        let draw_idx = |rng: &RefCell<crate::rng::Mt64>, upper: usize| -> usize {
            let u = (rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
            ((u * (upper as f64)).floor() as usize).min(upper - 1)
        };

        let mut samples: Vec<Vec<f64>> = Vec::with_capacity(reps);
        for _ in 0..reps {
            let mut boot_rows = Vec::with_capacity(n_orig);
            if let Some(ref groups) = cluster_groups {
                let g_cnt = groups.len();
                for _ in 0..g_cnt {
                    let g_idx = draw_idx(&self.rng_state, g_cnt);
                    for &r in &groups[g_idx] {
                        boot_rows.push(orig_ds.rows[r].clone());
                    }
                }
            } else if let Some(ref groups) = strata_groups {
                for grp in groups {
                    let ng = grp.len();
                    for _ in 0..ng {
                        let pick = grp[draw_idx(&self.rng_state, ng)];
                        boot_rows.push(orig_ds.rows[pick].clone());
                    }
                }
            } else {
                for _ in 0..n_orig {
                    let pick = draw_idx(&self.rng_state, n_orig);
                    boot_rows.push(orig_ds.rows[pick].clone());
                }
            }
            let mut boot_ds = orig_ds.clone();
            boot_ds.rows = boot_rows;
            self.dataset = Some(boot_ds);
            if self.exec_command(cmd, true).is_err() {
                continue;
            }
            let rep_vals: Option<Vec<f64>> = if let Some(ref exprs) = exprs_opt {
                let env = self.scalar_env();
                let mut rv = Vec::with_capacity(k);
                let mut ok = true;
                for e in exprs {
                    if let Ok(cell) = evaluate(e, &env) {
                        if let Some(v) = cell.as_number() {
                            rv.push(v);
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok { Some(rv) } else { None }
            } else if let Some(ref reg) = self.last_regression {
                if reg.coefs.len() == k {
                    Some(reg.coefs.clone())
                } else {
                    None
                }
            } else {
                None
            };
            if let Some(rv) = rep_vals {
                samples.push(rv);
            }
        }

        // Restore original dataset
        self.dataset = Some(orig_ds);
        let n_reps = samples.len();
        if n_reps < 2 {
            return Err(format!("bootstrap failed: only {n_reps} successful replications"));
        }

        // Compute mean, bias, and sample covariance across replications
        let mut mean_bs = vec![0.0; k];
        for s in &samples {
            for j in 0..k {
                mean_bs[j] += s[j];
            }
        }
        for v in &mut mean_bs {
            *v /= n_reps as f64;
        }
        let mut v_bs = vec![vec![0.0; k]; k];
        for s in &samples {
            for j in 0..k {
                let dj = s[j] - mean_bs[j];
                for l in 0..k {
                    v_bs[j][l] += dj * (s[l] - mean_bs[l]);
                }
            }
        }
        let denom = (n_reps - 1) as f64;
        for row in &mut v_bs {
            for val in row.iter_mut() {
                *val /= denom;
            }
        }
        let se_bs: Vec<f64> = (0..k).map(|j| v_bs[j][j].max(0.0).sqrt()).collect();
        let bias_bs: Vec<f64> = (0..k).map(|j| mean_bs[j] - obs_vals[j]).collect();

        // Populate e() results, b_coefs, se_coefs, and last_regression
        self.e_results.insert("N".to_string(), Cell::Number(n_orig as f64));
        self.e_results.insert("N_reps".to_string(), Cell::Number(n_reps as f64));
        self.e_results.insert("reps".to_string(), Cell::Number(reps as f64));
        self.e_results.insert("vce".to_string(), Cell::String("bootstrap".to_string()));
        self.e_results.insert("vcetype".to_string(), Cell::String("Bootstrap".to_string()));
        self.e_results.insert("prefix".to_string(), Cell::String("bootstrap".to_string()));
        if let Some(ref g) = cluster_groups {
            self.e_results.insert("N_clust".to_string(), Cell::Number(g.len() as f64));
        }

        self.e_matrices.clear();
        self.e_sample = None;
        self.e_matrices
            .insert("b".to_string(), vec_to_row_matrix(&obs_vals, &names));
        self.e_matrices
            .insert("V".to_string(), sq_to_matrix(&v_bs, &names));
        self.e_matrices
            .insert("b_bs".to_string(), vec_to_row_matrix(&mean_bs, &names));
        self.e_matrices
            .insert("bias".to_string(), vec_to_row_matrix(&bias_bs, &names));
        self.e_matrices
            .insert("se".to_string(), vec_to_row_matrix(&se_bs, &names));

        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, name) in names.iter().enumerate() {
            b_map.insert(name.clone(), obs_vals[j]);
            se_map.insert(name.clone(), se_bs[j]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        if let Some(mut reg) = orig_reg {
            if reg.coefs.len() == k && exprs_opt.is_none() {
                reg.coefs = obs_vals.clone();
                reg.ses = se_bs.clone();
                reg.vcov = v_bs;
                self.last_regression = Some(reg);
            }
        }

        if !quiet {
            println!("Bootstrap results (N = {n_orig}, Replications = {n_reps})");
            for (j, name) in names.iter().enumerate() {
                println!(
                    "{name:>14} | {:>11.6} {:>10.6} {:>10.6}",
                    obs_vals[j], se_bs[j], bias_bs[j]
                );
            }
        }
        Ok(())
    }

    pub(super) fn exec_simulate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("simulate requires ': command'".to_string());
        };
        let sim_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("simulate requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(sim_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("invalid seed({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("noisily")
                || parse_paren_option(&opt, &["saving"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("simulate option is not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        let exp_specs = parse_exp_list(exp_str.trim())?;
        if exp_specs.is_empty() {
            return Err("simulate requires at least one expression in exp_list".to_string());
        }

        let vars: Vec<VariableMeta> = exp_specs
            .iter()
            .map(|(name, _)| VariableMeta {
                name: name.clone(),
                storage_type: VariableType::Double,
                format: default_format(VariableType::Double).to_string(),
                value_label: String::new(),
                label: String::new(),
            })
            .collect();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(reps);
        let mut ok_reps = 0usize;
        for _ in 0..reps {
            if self.exec_command(cmd, true).is_err() {
                rows.push(vec![Cell::Missing; vars.len()]);
                continue;
            }
            ok_reps += 1;
            let env = self.scalar_env();
            let mut row = Vec::with_capacity(vars.len());
            for (_, expr) in &exp_specs {
                let cell = evaluate(expr, &env).unwrap_or(Cell::Missing);
                row.push(cell);
            }
            rows.push(row);
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vars,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        self.r_results.clear();
        self.r_results
            .insert("N_reps".to_string(), Cell::Number(ok_reps as f64));
        self.r_results
            .insert("reps".to_string(), Cell::Number(reps as f64));
        if !quiet {
            println!("Simulate completed ({ok_reps} / {reps} replications)");
        }
        Ok(())
    }

    pub(super) fn exec_bsample(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut cluster_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        let mut idcluster_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["idcluster", "idcl"]) {
                idcluster_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("bsample option is not implemented: {opt}"));
            }
        }
        let n_req_opt: Option<usize> = if !main.trim().is_empty() {
            let env = self.scalar_env();
            let v = evaluate(main.trim(), &env)?
                .as_number()
                .ok_or_else(|| "bsample sample size must be numeric".to_string())?;
            Some(v.round().max(0.0) as usize)
        } else {
            None
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n_orig = ds.row_count();
        if n_orig == 0 {
            return Err("no observations".to_string());
        }
        let draw_idx = |rng: &RefCell<crate::rng::Mt64>, upper: usize| -> usize {
            let u = (rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
            ((u * (upper as f64)).floor() as usize).min(upper - 1)
        };
        let mut new_rows = Vec::with_capacity(n_orig);
        let mut new_idcluster: Vec<Cell> = Vec::new();
        if let Some(ref cvar) = cluster_var {
            let ccol = ds.column_index(cvar)?;
            let mut map: HashMap<String, Vec<usize>> = HashMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                map.entry(format!("{:?}", row[ccol])).or_default().push(r);
            }
            let mut groups: Vec<Vec<usize>> = map.into_values().collect();
            groups.sort_by_key(|g| g[0]);
            let g_cnt = groups.len();
            let draw_g = n_req_opt.unwrap_or(g_cnt);
            if draw_g > g_cnt {
                return Err(crate::errors::rc_err(
                    498,
                    format!("sample size {draw_g} exceeds number of clusters {g_cnt}"),
                ));
            }
            for draw_num in 1..=draw_g {
                let g_idx = draw_idx(&self.rng_state, g_cnt);
                for &r in &groups[g_idx] {
                    new_rows.push(ds.rows[r].clone());
                    if idcluster_var.is_some() {
                        new_idcluster.push(Cell::Number(draw_num as f64));
                    }
                }
            }
        } else if let Some(ref svar) = strata_var {
            let scol = ds.column_index(svar)?;
            let mut map: HashMap<String, Vec<usize>> = HashMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                map.entry(format!("{:?}", row[scol])).or_default().push(r);
            }
            let mut groups: Vec<Vec<usize>> = map.into_values().collect();
            groups.sort_by_key(|g| g[0]);
            for grp in &groups {
                let ng = grp.len();
                let draw_n = n_req_opt.unwrap_or(ng);
                for _ in 0..draw_n {
                    let pick = grp[draw_idx(&self.rng_state, ng)];
                    new_rows.push(ds.rows[pick].clone());
                }
            }
        } else {
            let draw_n = n_req_opt.unwrap_or(n_orig);
            for _ in 0..draw_n {
                let pick = draw_idx(&self.rng_state, n_orig);
                new_rows.push(ds.rows[pick].clone());
            }
        }
        ds.rows = new_rows;
        if let Some(id_name) = idcluster_var {
            if ds.variable_index(&id_name).is_some() {
                let _ = ds.drop_variable(&id_name);
            }
            ds.add_variable(id_name, VariableType::Long, new_idcluster)?;
        }
        Ok(())
    }

    pub(super) fn collect_prefix_specs(&self, exp_str: &str) -> Result<Vec<(String, String)>, String> {
        let trimmed = exp_str.trim();
        let mut specs: Vec<(String, String)> = Vec::new();
        if trimmed.is_empty() {
            if let Some(ref reg) = self.last_regression {
                for name in reg.param_names() {
                    let vname = sanitize_stat_varname("_b", &name);
                    specs.push((vname, format!("_b[{name}]")));
                }
            } else if !self.r_results.is_empty() {
                let mut keys: Vec<String> = self
                    .r_results
                    .iter()
                    .filter(|(_, v)| v.as_number().is_some())
                    .map(|(k, _)| k.clone())
                    .collect();
                keys.sort();
                for k in keys {
                    specs.push((k.clone(), format!("r({k})")));
                }
            }
            return Ok(specs);
        }

        // Tokenize top-level items: `_b`, `_se`, `name=expr`, `(expr)`
        let mut tokens: Vec<String> = Vec::new();
        let mut cur = String::new();
        let mut depth = 0usize;
        let mut in_quotes = false;
        for ch in trimmed.chars() {
            match ch {
                '"' => {
                    in_quotes = !in_quotes;
                    cur.push(ch);
                }
                '(' | '[' if !in_quotes => {
                    depth += 1;
                    cur.push(ch);
                }
                ')' | ']' if !in_quotes => {
                    depth = depth.saturating_sub(1);
                    cur.push(ch);
                }
                c if c.is_whitespace() && depth == 0 && !in_quotes => {
                    if !cur.trim().is_empty() {
                        tokens.push(cur.trim().to_string());
                        cur.clear();
                    }
                }
                _ => cur.push(ch),
            }
        }
        if !cur.trim().is_empty() {
            tokens.push(cur.trim().to_string());
        }

        // Merge `name = expr` if spaces appeared around `=`
        let mut merged: Vec<String> = Vec::new();
        let mut idx = 0usize;
        while idx < tokens.len() {
            if idx + 2 < tokens.len() && tokens[idx + 1] == "=" {
                merged.push(format!("{}={}", tokens[idx], tokens[idx + 2]));
                idx += 3;
            } else if idx + 1 < tokens.len()
                && (tokens[idx].ends_with('=') || tokens[idx + 1].starts_with('='))
            {
                merged.push(format!("{}{}", tokens[idx], tokens[idx + 1]));
                idx += 2;
            } else {
                merged.push(tokens[idx].clone());
                idx += 1;
            }
        }

        let mut auto_idx = 0usize;
        for tok in merged {
            if tok == "_b" {
                if let Some(ref reg) = self.last_regression {
                    for name in reg.param_names() {
                        let vname = sanitize_stat_varname("_b", &name);
                        specs.push((vname, format!("_b[{name}]")));
                    }
                }
            } else if tok == "_se" {
                if let Some(ref reg) = self.last_regression {
                    for name in reg.param_names() {
                        let vname = sanitize_stat_varname("_se", &name);
                        specs.push((vname, format!("_se[{name}]")));
                    }
                }
            } else if let Some(eq_pos) = find_top_level_char(&tok, '=') {
                let lhs = tok[..eq_pos].trim().to_string();
                let rhs = tok[eq_pos + 1..].trim().to_string();
                specs.push((lhs, rhs));
            } else {
                auto_idx += 1;
                specs.push((format!("_stat_{auto_idx}"), tok));
            }
        }
        Ok(specs)
    }

    pub(super) fn exec_statsby(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("statsby requires ': command'".to_string());
        };
        let prefix_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("statsby requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(prefix_part);
        let mut by_vars: Vec<String> = Vec::new();
        let mut include_missing = false;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut include_total = false;
        let mut noisily = false;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let (vars_part, by_opts) = split_comma(&inner);
                by_vars = split_names(vars_part);
                if by_opts.to_ascii_lowercase().contains("missing") {
                    include_missing = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if opt.eq_ignore_ascii_case("total") {
                include_total = true;
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else if opt.eq_ignore_ascii_case("clear")
                || opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("verbose")
                || opt.eq_ignore_ascii_case("nolegend")
                || opt.eq_ignore_ascii_case("forcedrop")
                || opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["dots", "basepop"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("statsby option is not implemented: {opt}"));
            }
        }

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|v| orig_ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        // Group row indices by unique combinations of by_vars in sorted order
        let mut row_order: Vec<usize> = (0..orig_ds.rows.len())
            .filter(|&r| {
                include_missing || by_cols.iter().all(|&c| !orig_ds.rows[r][c].is_missing())
            })
            .collect();
        row_order.sort_by(|&a, &b| {
            for &c in &by_cols {
                let ord = compare_cells(&orig_ds.rows[a][c], &orig_ds.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            a.cmp(&b)
        });

        let mut groups: Vec<(Vec<Cell>, Vec<usize>)> = Vec::new();
        if by_cols.is_empty() {
            groups.push((Vec::new(), row_order));
        } else {
            let mut idx = 0usize;
            while idx < row_order.len() {
                let first_r = row_order[idx];
                let key: Vec<Cell> = by_cols.iter().map(|&c| orig_ds.rows[first_r][c].clone()).collect();
                let mut g_rows = vec![first_r];
                idx += 1;
                while idx < row_order.len() {
                    let r = row_order[idx];
                    let same = by_cols.iter().enumerate().all(|(k, &c)| {
                        compare_cells(&orig_ds.rows[r][c], &key[k]) == std::cmp::Ordering::Equal
                    });
                    if !same {
                        break;
                    }
                    g_rows.push(r);
                    idx += 1;
                }
                groups.push((key, g_rows));
            }
        }
        if include_total && !by_cols.is_empty() {
            let total_key: Vec<Cell> = by_cols
                .iter()
                .map(|&c| {
                    if is_string_type(orig_ds.variables[c].storage_type) {
                        Cell::String(String::new())
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            groups.push((total_key, (0..orig_ds.rows.len()).collect()));
        }

        // Run command once on full dataset (or first group) to discover _b/_se/r() schema
        let mut specs: Option<Vec<(String, String)>> = None;
        if self.exec_command(cmd, true).is_ok() {
            let discovered = self.collect_prefix_specs(exp_str)?;
            if !discovered.is_empty() {
                specs = Some(discovered);
            }
        }

        let mut out_rows: Vec<Vec<Cell>> = Vec::with_capacity(groups.len());
        for (key_cells, g_rows) in &groups {
            let mut sub_ds = orig_ds.clone();
            sub_ds.rows = g_rows.iter().map(|&r| orig_ds.rows[r].clone()).collect();
            self.dataset = Some(sub_ds);
            let ok = self.exec_command(cmd, !noisily).is_ok();
            if specs.is_none() && ok {
                let discovered = self.collect_prefix_specs(exp_str)?;
                if !discovered.is_empty() {
                    specs = Some(discovered);
                }
            }
            let mut out_row = key_cells.clone();
            if let Some(ref sp) = specs {
                if ok {
                    let env = self.scalar_env();
                    for (_, expr) in sp {
                        out_row.push(evaluate(expr, &env).unwrap_or(Cell::Missing));
                    }
                } else {
                    for _ in sp {
                        out_row.push(Cell::Missing);
                    }
                }
            }
            out_rows.push(out_row);
        }

        let specs = specs.ok_or_else(|| "statsby could not determine statistics to collect".to_string())?;
        // Pad any early rows created before specs were discovered
        let target_cols = by_cols.len() + specs.len();
        for row in &mut out_rows {
            while row.len() < target_cols {
                row.push(Cell::Missing);
            }
        }

        let mut out_vars: Vec<VariableMeta> = by_cols
            .iter()
            .map(|&c| orig_ds.variables[c].clone())
            .collect();
        for (vname, _) in &specs {
            out_vars.push(VariableMeta {
                name: vname.clone(),
                storage_type: VariableType::Double,
                format: default_format(VariableType::Double).to_string(),
                value_label: String::new(),
                label: String::new(),
            });
        }

        let result_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: format!("statsby: {cmd}"),
            timestamp: None,
            variables: out_vars,
            rows: out_rows,
            value_labels: orig_ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };

        if let Some(ref spath) = saving_path {
            let mut full_path = self.resolve_path(spath)?;
            if full_path.extension().is_none() {
                full_path.set_extension("dta");
            }
            if full_path.exists() && !saving_replace {
                self.dataset = Some(orig_ds);
                return Err(format!("file {} already exists", full_path.display()));
            }
            result_ds.to_dta(&full_path)?;
            self.dataset = Some(orig_ds);
        } else {
            self.dataset = Some(result_ds);
        }

        if !quiet {
            println!("statsby completed ({} groups)", groups.len());
        }
        Ok(())
    }

    pub(super) fn exec_rolling(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("rolling requires ': command'".to_string());
        };
        let prefix_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("rolling requires a command after ':'".to_string());
        }
        let (exp_and_qual, options) = split_comma(prefix_part);
        let (exp_str, qualifiers) = split_qualifiers(exp_and_qual)?;

        let mut window_opt: Option<i64> = None;
        let mut recursive = false;
        let mut rrecursive = false;
        let mut stepsize: i64 = 1;
        let mut start_opt: Option<i64> = None;
        let mut end_opt: Option<i64> = None;
        let mut keep_var: Option<(String, bool)> = None;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut reject_expr: Option<String> = None;
        let mut noisily = false;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["window", "w"]) {
                window_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid window({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("recursive") {
                recursive = true;
            } else if opt.eq_ignore_ascii_case("rrecursive") {
                rrecursive = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stepsize", "step"]) {
                stepsize = inner
                    .trim()
                    .parse::<i64>()
                    .map_err(|_| format!("invalid stepsize({inner})"))?
                    .max(1);
            } else if let Some(inner) = parse_paren_option(&opt, &["start"]) {
                start_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid start({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["end"]) {
                end_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid end({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["keep"]) {
                let (kvar, kopts) = split_comma(&inner);
                let use_start = kopts.to_ascii_lowercase().contains("start");
                keep_var = Some((kvar.trim().to_string(), use_start));
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["reject"]) {
                reject_expr = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else if opt.eq_ignore_ascii_case("clear")
                || opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("trace")
                || parse_paren_option(&opt, &["dots"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("rolling option is not implemented: {opt}"));
            }
        }

        let window = window_opt.ok_or_else(|| "rolling requires window(#)".to_string())?;
        if window < 1 {
            return Err("rolling window(#) must be positive".to_string());
        }
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before rolling)".to_string())?;
        let pname = self.panel_var.clone();

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(&orig_ds, &qualifiers)?;
        let tcol = orig_ds.column_index(&tname)?;
        let pcol = match pname {
            Some(ref pv) => Some(orig_ds.column_index(pv)?),
            None => None,
        };
        let keep_col = match keep_var {
            Some((ref kv, _)) => Some(orig_ds.column_index(kv)?),
            None => None,
        };

        // Partition rows by panel (or single group if no panel_var)
        type PanelSeries = (Option<Cell>, Vec<(i64, usize)>);
        let mut panels: Vec<PanelSeries> = Vec::new();
        if let Some(pc) = pcol {
            let mut order: Vec<usize> = (0..orig_ds.rows.len()).filter(|&r| mask[r]).collect();
            order.sort_by(|&a, &b| compare_cells(&orig_ds.rows[a][pc], &orig_ds.rows[b][pc]));
            let mut idx = 0usize;
            while idx < order.len() {
                let first_r = order[idx];
                let pcell = orig_ds.rows[first_r][pc].clone();
                let mut rows_t = Vec::new();
                while idx < order.len()
                    && compare_cells(&orig_ds.rows[order[idx]][pc], &pcell)
                        == std::cmp::Ordering::Equal
                {
                    let r = order[idx];
                    if let Some(tv) = orig_ds.rows[r][tcol].as_number() {
                        rows_t.push((tv.round() as i64, r));
                    }
                    idx += 1;
                }
                rows_t.sort_by_key(|&(t, _)| t);
                if !rows_t.is_empty() {
                    panels.push((Some(pcell), rows_t));
                }
            }
        } else {
            let mut rows_t: Vec<(i64, usize)> = (0..orig_ds.rows.len())
                .filter(|&r| mask[r])
                .filter_map(|r| {
                    orig_ds.rows[r][tcol]
                        .as_number()
                        .map(|tv| (tv.round() as i64, r))
                })
                .collect();
            rows_t.sort_by_key(|&(t, _)| t);
            if !rows_t.is_empty() {
                panels.push((None, rows_t));
            }
        }

        // Discover schema on full dataset first
        let mut specs: Option<Vec<(String, String)>> = None;
        if self.exec_command(cmd, true).is_ok() {
            let discovered = self.collect_prefix_specs(&exp_str)?;
            if !discovered.is_empty() {
                specs = Some(discovered);
            }
        }

        let mut out_rows: Vec<Vec<Cell>> = Vec::new();
        for (pcell_opt, rows_t) in &panels {
            let t_min = start_opt.unwrap_or(rows_t[0].0);
            let t_max = end_opt.unwrap_or(rows_t[rows_t.len() - 1].0);
            let mut windows: Vec<(i64, i64)> = Vec::new();
            if recursive {
                let mut w_end = t_min + window - 1;
                while w_end <= t_max {
                    windows.push((t_min, w_end));
                    w_end += stepsize;
                }
            } else if rrecursive {
                let mut w_start = t_min;
                while w_start + window - 1 <= t_max {
                    windows.push((w_start, t_max));
                    w_start += stepsize;
                }
            } else {
                let mut w_start = t_min;
                while w_start + window - 1 <= t_max {
                    windows.push((w_start, w_start + window - 1));
                    w_start += stepsize;
                }
            }

            for (w_start, w_end) in windows {
                let win_rows: Vec<usize> = rows_t
                    .iter()
                    .filter(|&&(t, _)| t >= w_start && t <= w_end)
                    .map(|&(_, r)| r)
                    .collect();
                let mut sub_ds = orig_ds.clone();
                sub_ds.rows = win_rows.iter().map(|&r| orig_ds.rows[r].clone()).collect();
                self.dataset = Some(sub_ds);

                let mut ok = !win_rows.is_empty() && self.exec_command(cmd, !noisily).is_ok();
                if ok {
                    if let Some(ref rej) = reject_expr {
                        let env = self.scalar_env();
                        if let Ok(Cell::Number(v)) = evaluate(rej, &env) {
                            if v != 0.0 {
                                ok = false;
                            }
                        }
                    }
                }
                if specs.is_none() && ok {
                    let discovered = self.collect_prefix_specs(&exp_str)?;
                    if !discovered.is_empty() {
                        specs = Some(discovered);
                    }
                }

                let mut out_row: Vec<Cell> = Vec::new();
                if let Some(ref pc) = pcell_opt {
                    out_row.push(pc.clone());
                }
                out_row.push(Cell::Number(w_start as f64));
                out_row.push(Cell::Number(w_end as f64));
                if let Some(kc) = keep_col {
                    let use_start = keep_var.as_ref().map(|&(_, s)| s).unwrap_or(false);
                    let edge_t = if use_start { w_start } else { w_end };
                    let kcell = rows_t
                        .iter()
                        .find(|&&(t, _)| t == edge_t)
                        .map(|&(_, r)| orig_ds.rows[r][kc].clone())
                        .unwrap_or(Cell::Missing);
                    out_row.push(kcell);
                }
                if let Some(ref sp) = specs {
                    if ok {
                        let env = self.scalar_env();
                        for (_, expr) in sp {
                            out_row.push(evaluate(expr, &env).unwrap_or(Cell::Missing));
                        }
                    } else {
                        for _ in sp {
                            out_row.push(Cell::Missing);
                        }
                    }
                }
                out_rows.push(out_row);
            }
        }

        let specs = specs.ok_or_else(|| "rolling could not determine statistics to collect".to_string())?;
        let mut out_vars: Vec<VariableMeta> = Vec::new();
        if let Some(pc) = pcol {
            out_vars.push(orig_ds.variables[pc].clone());
        }
        out_vars.push(VariableMeta {
            name: "start".to_string(),
            storage_type: VariableType::Double,
            format: orig_ds.variables[tcol].format.clone(),
            value_label: String::new(),
            label: "start of window".to_string(),
        });
        out_vars.push(VariableMeta {
            name: "end".to_string(),
            storage_type: VariableType::Double,
            format: orig_ds.variables[tcol].format.clone(),
            value_label: String::new(),
            label: "end of window".to_string(),
        });
        if let Some(kc) = keep_col {
            out_vars.push(orig_ds.variables[kc].clone());
        }
        for (vname, _) in &specs {
            out_vars.push(VariableMeta {
                name: vname.clone(),
                storage_type: VariableType::Double,
                format: default_format(VariableType::Double).to_string(),
                value_label: String::new(),
                label: String::new(),
            });
        }
        let target_cols = out_vars.len();
        for row in &mut out_rows {
            while row.len() < target_cols {
                row.push(Cell::Missing);
            }
        }

        let n_wins = out_rows.len();
        let result_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: format!("rolling: {cmd}"),
            timestamp: None,
            variables: out_vars,
            rows: out_rows,
            value_labels: orig_ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };

        if let Some(ref spath) = saving_path {
            let mut full_path = self.resolve_path(spath)?;
            if full_path.extension().is_none() {
                full_path.set_extension("dta");
            }
            if full_path.exists() && !saving_replace {
                self.dataset = Some(orig_ds);
                return Err(format!("file {} already exists", full_path.display()));
            }
            result_ds.to_dta(&full_path)?;
            self.dataset = Some(orig_ds);
        } else {
            self.dataset = Some(result_ds);
        }

        if !quiet {
            println!("Rolling replications ({n_wins}) completed");
        }
        Ok(())
    }
}
