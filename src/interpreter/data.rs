use super::*;
use crate::output::{print, println};

pub(super) struct ByVarMeta {
    pub(super) name: String,
    pub(super) label: String,
    pub(super) value_labels: HashMap<String, String>,
}

pub(super) fn underlying_command_word(cmd: &str) -> String {
    let mut s = cmd.trim();
    loop {
        let (first, rest) = split_word(s);
        let first_clean = first.trim_end_matches(':');
        let low = first_clean.to_ascii_lowercase();
        let is_prefix = matches!(
            low.as_str(),
            "qui" | "quie" | "quiet" | "quietl" | "quietly" | "noi" | "nois" | "noisi" | "noisil"
                | "noisily" | "cap" | "capt" | "captu" | "captur" | "capture"
        );
        if is_prefix && !rest.trim().is_empty() {
            s = rest.trim().strip_prefix(':').map(str::trim).unwrap_or(rest.trim());
            continue;
        }
        return first_clean.trim_end_matches(',').to_ascii_lowercase();
    }
}

pub(super) fn abbrev_name(name: &str, max_w: usize) -> String {
    let char_count = name.chars().count();
    if char_count <= max_w {
        name.to_string()
    } else if max_w >= 5 {
        let prefix: String = name.chars().take(max_w - 2).collect();
        let suffix = name.chars().last().unwrap_or_default();
        format!("{prefix}~{suffix}")
    } else {
        name.chars().take(max_w).collect()
    }
}

impl Interpreter {

    pub(super) fn exec_generate(&mut self, rest: &str) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest);
        let mut after_var: Option<String> = None;
        let mut before_var: Option<String> = None;
        for opt in split_option_tokens(opts_part) {
            let low = opt.trim().to_ascii_lowercase();
            if let Some(v) = parse_paren_option(&opt, &["after", "a"]) {
                after_var = Some(v.trim().to_string());
            } else if let Some(v) = parse_paren_option(&opt, &["before", "b"]) {
                before_var = Some(v.trim().to_string());
            } else if low == "nopromote" {
                // accepted
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (type_name, name, expression, qualifiers) = parse_assignment(main_part)?;
        if !is_valid_stata_varname(&name) {
            return Err(rc_err(198, format!("{name} invalid name")));
        }
        let mut storage_type = match type_name.as_deref() {
            None => self.default_type,
            Some(t) => storage_type_from_name(Some(t))?,
        };
        if self.dataset.is_none() {
            // Stata `[D] generate` allows creating variables in a 0-observation dataset after `clear`.
            self.dataset = Some(Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: String::new(),
                timestamp: None,
                variables: Vec::new(),
                rows: Vec::new(),
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
            });
        }
        let dataset = self.dataset.as_ref().unwrap();
        let mask = self.selected_mask(dataset, &qualifiers)?;
        let row_count = dataset.row_count();
        let mut values = Vec::with_capacity(row_count);

        let mut temp_sum_vars: Vec<String> = Vec::new();
        let eval_expr = {
            let mut cur = expression.clone();
            while let Some((start, end, inner_expr)) = find_running_sum_call(&cur) {
                let ds_ref = self.dataset.as_ref().unwrap();
                let mut col_vals = vec![Cell::Number(0.0); row_count];
                let partitions: Vec<Vec<usize>> = self
                    .active_groups
                    .as_ref()
                    .map(|g| g.groups.clone())
                    .unwrap_or_else(|| vec![(0..row_count).collect()]);
                for grp in &partitions {
                    let mut acc = 0.0_f64;
                    for &row in grp {
                        if mask[row] {
                            let env = self.row_env(ds_ref, row);
                            if let Some(v) = evaluate(&inner_expr, &env)?.as_number() {
                                acc += v;
                            }
                        }
                        col_vals[row] = Cell::Number(acc);
                    }
                }
                let tmp_name = format!("__dodo_rsum_{}", temp_sum_vars.len());
                self.dataset
                    .as_mut()
                    .unwrap()
                    .add_variable(tmp_name.clone(), VariableType::Double, col_vals)?;
                temp_sum_vars.push(tmp_name.clone());
                cur = format!("{}{}{}", &cur[..start], tmp_name, &cur[end..]);
            }
            cur
        };

        let sync_regex_cond = if eval_expr.to_ascii_lowercase().contains("regexs") {
            qualifiers
                .condition
                .as_deref()
                .filter(|c| c.to_ascii_lowercase().contains("regexm"))
        } else {
            None
        };
        let eval_res: Result<(), String> = (|| {
            let dataset = self.dataset.as_ref().unwrap();
            for (row, &assign) in mask.iter().enumerate() {
                if assign {
                    let env = self.row_env(dataset, row);
                    if let Some(cond) = sync_regex_cond {
                        let _ = evaluate(cond, &env);
                    }
                    values.push(evaluate(&eval_expr, &env)?);
                } else {
                    values.push(Cell::Missing);
                }
            }
            Ok(())
        })();
        if let Some(ds_mut) = self.dataset.as_mut() {
            for tv in &temp_sum_vars {
                let _ = ds_mut.drop_variable(tv);
            }
        }
        eval_res?;
        if (type_name.is_none()
            || type_name
                .as_deref()
                .is_some_and(|t| t.eq_ignore_ascii_case("str")))
            && values.iter().any(|c| matches!(c, Cell::String(_)))
        {
            let max_len = values
                .iter()
                .filter_map(|c| match c {
                    Cell::String(s) => Some(s.len()),
                    _ => None,
                })
                .max()
                .unwrap_or(1)
                .max(1);
            storage_type = if max_len <= 2045 {
                VariableType::FixedString(max_len as u16)
            } else {
                VariableType::LongString
            };
        }

        let n_miss = values.iter().filter(|c| c.is_missing()).count();
        if matches!(
            storage_type,
            VariableType::FixedString(_) | VariableType::LongString
        ) {
            for cell in &mut values {
                if cell.is_missing() {
                    *cell = Cell::String(String::new());
                }
            }
        }
        self.dataset
            .as_mut()
            .unwrap()
            .add_variable(name.clone(), storage_type, values)?;
        if !self.options.quiet && n_miss > 0 {
            if n_miss == 1 {
                println!("(1 missing value generated)");
            } else {
                println!("({n_miss} missing values generated)");
            }
        }
        if let Some(ref target) = after_var {
            self.exec_order(&format!("{name}, after({target})"))?;
        } else if let Some(ref target) = before_var {
            self.exec_order(&format!("{name}, before({target})"))?;
        }
        Ok(())
    }

    pub(super) fn exec_replace(&mut self, rest: &str) -> Result<(), String> {
        let (variable, expression, qualifiers) = parse_replace(rest)?;
        // Support left-side subscript assignment: replace var[expr] = rhs
        if let Some(open) = variable.find('[') {
            if !variable.ends_with(']') {
                return Err(format!("unclosed '[' in replace target: {variable}"));
            }
            let var_name = variable[..open].trim();
            let idx_expr = variable[open + 1..variable.len() - 1].trim();
            let (col, storage_type, target_row, val) = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let col = dataset.column_index(var_name)?;
                let storage_type = dataset.variables[col].storage_type;
                let env_scalar = self.row_env(dataset, 0);
                let idx_val = evaluate(idx_expr, &env_scalar)?
                    .as_number()
                    .ok_or_else(|| format!("replace subscript '{idx_expr}' must be a number"))?;
                let row_1based = idx_val.trunc() as i64;
                if row_1based < 1 || (row_1based as usize) > dataset.row_count() {
                    return Err(format!(
                        "replace subscript {row_1based} out of range (1..{})",
                        dataset.row_count()
                    ));
                }
                let target_row = (row_1based - 1) as usize;
                let env = self.row_env(dataset, target_row);
                let val = evaluate(&expression, &env)?;
                (col, storage_type, target_row, val)
            };
            let dataset = self.dataset.as_mut().unwrap();
            let mut eff_type = storage_type;
            if let (VariableType::FixedString(w), Cell::String(s)) = (eff_type, &val) {
                if s.len() > usize::from(w) {
                    eff_type = if s.len() <= 2045 {
                        VariableType::FixedString(s.len() as u16)
                    } else {
                        VariableType::LongString
                    };
                    dataset.variables[col].storage_type = eff_type;
                }
            }
            dataset.rows[target_row][col] = crate::dataset::coerce_cell(val, eff_type);
            return Ok(());
        }

        let mut dataset = self
            .dataset
            .take()
            .ok_or_else(|| "no data in memory".to_string())?;
        let res = (|| -> Result<(), String> {
            let column = dataset.column_index(&variable)?;
            let mut storage_type = dataset.variables[column].storage_type;
            let mask = self.selected_mask(&dataset, &qualifiers)?;
            // Stata evaluates `replace` sequentially observation-by-observation
            // so recursive lag/carry-forward expressions like `replace x = x[_n-1] if year > 1`
            // observe the updated values from earlier rows.
            let sync_regex_cond = if expression.to_ascii_lowercase().contains("regexs") {
                qualifiers
                    .condition
                    .as_deref()
                    .filter(|c| c.to_ascii_lowercase().contains("regexm"))
            } else {
                None
            };
            let trimmed_expr = expression.trim();
            let running_sum_inner = if let Some(rest_s) = trimmed_expr
                .strip_prefix("sum(")
                .or_else(|| trimmed_expr.strip_prefix("SUM("))
            {
                rest_s.strip_suffix(')').map(str::trim)
            } else {
                None
            };
            if let Some(inner_expr) = running_sum_inner {
                let mut acc = 0.0_f64;
                for (row, &should_replace) in mask.iter().enumerate() {
                    if should_replace {
                        let env = self.row_env(&dataset, row);
                        if let Some(v) = evaluate(inner_expr, &env)?.as_number() {
                            acc += v;
                        }
                        dataset.rows[row][column] =
                            crate::dataset::coerce_cell(Cell::Number(acc), storage_type);
                    }
                }
                return Ok(());
            }
            let mut n_changes = 0usize;
            let mut n_to_missing = 0usize;
            for (row, &should_replace) in mask.iter().enumerate() {
                if should_replace {
                    let env = self.row_env(&dataset, row);
                    if let Some(cond) = sync_regex_cond {
                        let _ = evaluate(cond, &env);
                    }
                    let value = evaluate(&expression, &env)?;
                    if let (VariableType::FixedString(w), Cell::String(s)) = (storage_type, &value) {
                        if s.len() > usize::from(w) {
                            storage_type = if s.len() <= 2045 {
                                VariableType::FixedString(s.len() as u16)
                            } else {
                                VariableType::LongString
                            };
                            dataset.variables[column].storage_type = storage_type;
                        }
                    } else if let Cell::Number(v) = value {
                        if v.is_finite() {
                            let need_promote = match storage_type {
                                VariableType::Byte => v.fract() != 0.0 || !(-128.0..=100.0).contains(&v),
                                VariableType::Int => v.fract() != 0.0 || !(-32768.0..=32740.0).contains(&v),
                                VariableType::Long => v.fract() != 0.0 || !(-2_147_483_648.0..=2_147_483_620.0).contains(&v),
                                _ => false,
                            };
                            if need_promote {
                                storage_type = VariableType::Double;
                                dataset.variables[column].storage_type = storage_type;
                            }
                        }
                    }
                    let coerced = crate::dataset::coerce_cell(value, storage_type);
                    if dataset.rows[row][column] != coerced {
                        n_changes += 1;
                        if coerced.is_missing() && !dataset.rows[row][column].is_missing() {
                            n_to_missing += 1;
                        }
                    }
                    dataset.rows[row][column] = coerced;
                }
            }
            if n_changes > 0 && dataset.sort_order.contains(&(column as u32)) {
                dataset.sort_order.clear();
            }
            if !self.options.quiet {
                if n_to_missing > 0 {
                    let word = if n_changes == 1 { "change" } else { "changes" };
                    println!(
                        "({} real {word} made, {} to missing)",
                        coef_table::fmt_int_commas(n_changes),
                        coef_table::fmt_int_commas(n_to_missing)
                    );
                } else if n_changes == 1 {
                    println!("(1 real change made)");
                } else {
                    println!("({} real changes made)", coef_table::fmt_int_commas(n_changes));
                }
            }
            Ok(())
        })();
        self.dataset = Some(dataset);
        res
    }

    pub(super) fn exec_by(&mut self, rest: &str, sort: bool, quiet: bool) -> Result<(), String> {
        self.exec_by_with_hook(rest, sort, quiet, false, |interp, cmd, q, _, _| {
            interp.exec_command_line(cmd, q).map(|_| ())
        })
        .map(|_| ())
    }

    pub(super) fn exec_by_with_hook<F>(
        &mut self,
        rest: &str,
        sort: bool,
        quiet: bool,
        force_per_group: bool,
        mut run_step: F,
    ) -> Result<Vec<ByVarMeta>, String>
    where
        F: FnMut(&mut Interpreter, &str, bool, &[(String, String)], usize) -> Result<(), String>,
    {
        let colon = find_top_level_char(rest, ':')
            .ok_or_else(|| "by/bysort requires ':' before the command".to_string())?;
        let prefix_raw = rest[..colon].trim();
        let command = rest[colon + 1..].trim();
        if prefix_raw.is_empty() || command.is_empty() {
            return Err("by/bysort requires variables and a command".to_string());
        }
        let (prefix, by_opts) = split_comma(prefix_raw);
        let prefix = prefix.trim();
        let mut sort = sort;
        for opt in split_option_tokens(by_opts) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "s" | "so" | "sor" | "sort") {
                sort = true;
            }
        }
        let (group_part, within_part) = if let Some(open) = find_top_level_char(prefix, '(') {
            let close = prefix
                .rfind(')')
                .ok_or_else(|| format!("unclosed '(' in by prefix: {prefix}"))?;
            if !prefix[close + 1..].trim().is_empty() {
                return Err(format!("unexpected text after by sort list: {prefix}"));
            }
            (&prefix[..open], &prefix[open + 1..close])
        } else {
            (prefix, "")
        };
        let group_names = split_names(group_part);
        if group_names.is_empty() {
            return Err("by/bysort requires at least one grouping variable".to_string());
        }
        let mut group_columns = Vec::new();
        let mut sort_columns = Vec::new();
        let mut group_meta = Vec::new();
        {
            let dataset = self
                .dataset
                .as_mut()
                .ok_or_else(|| crate::errors::rc_err(2000, "no data in memory"))?;
            for name in group_names {
                let column = dataset.column_index(&name)?;
                group_columns.push(column);
                sort_columns.push(column);
                let var = &dataset.variables[column];
                let label = if var.label.is_empty() {
                    var.name.clone()
                } else {
                    var.label.clone()
                };
                let mut value_labels = HashMap::new();
                if !var.value_label.is_empty() {
                    if let Some(set) = dataset
                        .value_labels
                        .iter()
                        .find(|s| s.name() == var.value_label)
                    {
                        for entry in set.entries() {
                            value_labels.insert(
                                entry.value().to_string(),
                                table_collect::normalize_dashes(entry.label()),
                            );
                        }
                    }
                }
                group_meta.push(ByVarMeta {
                    name: var.name.clone(),
                    label,
                    value_labels,
                });
            }
            for name in split_names(within_part) {
                let column = dataset.column_index(&name)?;
                sort_columns.push(column);
            }
            if sort {
                let keys: Vec<(usize, bool)> = sort_columns.iter().map(|&c| (c, true)).collect();
                dataset.sort_rows(&keys);
            } else {
                for pair in dataset.rows.windows(2) {
                    for &column in &group_columns {
                        match crate::dataset::compare_cells(&pair[0][column], &pair[1][column]) {
                            std::cmp::Ordering::Greater => {
                                return Err(crate::errors::rc_err(5, "not sorted"));
                            }
                            std::cmp::Ordering::Equal => {}
                            std::cmp::Ordering::Less => break,
                        }
                    }
                }
            }
        }
        let grouping = {
            let dataset = self.dataset.as_ref().unwrap();
            compute_grouping(dataset, &group_columns, false)
        };
        let command_name = underlying_command_word(command);
        let direct_mutating = matches!(
            command_name.as_str(),
            "g" | "ge"
                | "gen"
                | "gene"
                | "gener"
                | "genera"
                | "generat"
                | "generate"
                | "rep"
                | "repl"
                | "repla"
                | "replac"
                | "replace"
                | "egen"
                | "drop"
                | "keep"
                | "assert"
                | "ipolate"
                | "dyngen"
        );
        let direct_reporting = matches!(
            command_name.as_str(),
            "su" | "sum"
                | "summ"
                | "summa"
                | "summar"
                | "summari"
                | "summariz"
                | "summarize"
                | "ta"
                | "tab"
                | "tabu"
                | "tabul"
                | "tabula"
                | "tabulat"
                | "tabulate"
        );
        let iter_group_aware = matches!(
            command_name.as_str(),
            "count"
                | "cou"
                | "list"
                | "li"
                | "l"
                | "correlate"
                | "cor"
                | "corr"
                | "pwcorr"
                | "regress"
                | "reg"
                | "tabstat"
                | "ttest"
                | "esize"
                | "ci"
                | "esiz"
                | "ameans"
                | "assertnested"
                | "bitest"
                | "brier"
                | "centile"
                | "icc"
                | "mean"
                | "proportion"
                | "ranksum"
                | "logit"
                | "probit"
                | "logistic"
                | "poisson"
                | "nbreg"
                | "glm"
                | "ologit"
                | "oprobit"
                | "mlogit"
                | "tobit"
                | "anova"
                | "oneway"
                | "prtest"
                | "sdtest"
                | "signrank"
                | "signtest"
                | "kwallis"
                | "spearman"
                | "ktau"
                | "ratio"
                | "total"
                | "fmm"
        );
        if !direct_mutating && !direct_reporting && !iter_group_aware {
            return Err(crate::errors::rc_err(
                190,
                format!("command '{command_name}' may not be combined with by"),
            ));
        }
        let previous = self.active_groups.replace(grouping.clone());
        let result = if direct_mutating || (direct_reporting && !force_per_group) {
            run_step(self, command, quiet, &[], 0)
        } else {
            let row_count = self.dataset.as_ref().unwrap().row_count();
            let mut outcome = Ok(());
            for (g_idx, group) in grouping.groups.iter().enumerate() {
                let mut group_tags: Vec<(String, String)> = Vec::with_capacity(group_columns.len());
                if !group.is_empty() {
                    let ds = self.dataset.as_ref().unwrap();
                    let row0 = group[0];
                    for (j, &c) in group_columns.iter().enumerate() {
                        group_tags.push((
                            group_meta[j].name.clone(),
                            table_collect::cell_key_string(&ds.rows[row0][c]),
                        ));
                    }
                    if !quiet {
                        let parts: Vec<String> = group_columns
                            .iter()
                            .map(|&c| {
                                let vname = &ds.variables[c].name;
                                let val_str = match &ds.rows[row0][c] {
                                    Cell::String(s) => s.clone(),
                                    Cell::Number(v) => {
                                        let lname = ds.variables[c].value_label.as_str();
                                        if !lname.is_empty() && v.is_finite() && v.fract() == 0.0 {
                                            let code = *v as i32;
                                            ds.value_labels
                                                .iter()
                                                .find(|s| s.name() == lname)
                                                .and_then(|s| {
                                                    s.entries().iter().find(|e| e.value() == code)
                                                })
                                                .map(|e| e.label().to_string())
                                                .unwrap_or_else(|| coef_table::fmt_g(*v, 10))
                                        } else {
                                            coef_table::fmt_g(*v, 10)
                                        }
                                    }
                                    Cell::Missing => ".".to_string(),
                                    Cell::ExtendedMissing(c) => c.to_string(),
                                };
                                format!("{vname} = {val_str}")
                            })
                            .collect();
                        println!("\n-> {}", parts.join(", "));
                    }
                }
                let mut mask = vec![false; row_count];
                for &r in group {
                    mask[r] = true;
                }
                let single_group = Grouping {
                    key_columns: Vec::new(),
                    group_of_row: vec![0; row_count],
                    groups: vec![group.clone()],
                    position: grouping.position.clone(),
                };
                let prev_grp = self.active_groups.replace(single_group);
                let prev_by = self.active_by_rows.replace(mask);
                let step = run_step(self, command, quiet, &group_tags, g_idx);
                self.active_by_rows = prev_by;
                self.active_groups = prev_grp;
                if let Err(err) = step {
                    outcome = Err(err);
                    break;
                }
            }
            outcome
        };
        self.active_groups = previous;
        result?;
        Ok(group_meta)
    }

    pub(super) fn exec_egen(&mut self, rest: &str) -> Result<(), String> {
        let (main, options_text) = split_comma(rest);
        let trimmed = main.trim();
        let (first, after_first) = split_word(trimmed);
        let (type_name, after_type) = if is_type_name(first) {
            (Some(first.to_string()), after_first.trim_start())
        } else {
            (None, trimmed)
        };
        let (name_raw, expression_text) = after_type
            .split_once('=')
            .ok_or_else(|| format!("egen '{after_type}' requires '='"))?;
        let name = name_raw.trim();
        if name.is_empty() {
            return Err("egen requires a variable name".to_string());
        }
        let expression_text = expression_text.trim();
        let open = expression_text
            .find('(')
            .ok_or_else(|| format!("egen requires a function: {expression_text}"))?;
        // Find matching closing ')' for the function call so trailing if/in qualifiers parse cleanly.
        let mut depth = 0usize;
        let mut close_opt = None;
        for (byte_idx, ch) in expression_text[open..].char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        close_opt = Some(open + byte_idx);
                        break;
                    }
                }
                _ => {}
            }
        }
        let close = close_opt
            .ok_or_else(|| format!("egen function is missing ')': {expression_text}"))?;
        let trailing = expression_text[close + 1..].trim();
        let function = expression_text[..open].trim().to_ascii_lowercase();
        let args = expression_text[open + 1..close].trim();

        let is_builtin = matches!(
            function.as_str(),
            "mean"
                | "median"
                | "sd"
                | "min"
                | "max"
                | "sum"
                | "total"
                | "count"
                | "group"
                | "tag"
                | "rank"
                | "rowmean"
                | "rowtotal"
                | "rowsum"
                | "rowmin"
                | "rowmax"
                | "rowmiss"
                | "rownonmiss"
                | "rowsd"
                | "rowfirst"
                | "rowlast"
                | "rowmedian"
                | "concat"
                | "cut"
                | "pc"
                | "std"
                | "pctile"
                | "iqr"
                | "mad"
                | "mdev"
                | "mode"
                | "seq"
                | "fill"
                | "anycount"
                | "anymatch"
                | "anyvalue"
                | "diff"
                | "ends"
                | "kurt"
                | "skew"
        );
        if !is_builtin {
            let gprog = format!("_g{function}");
            if self.programs.contains_key(&gprog) || self.try_load_ado(&gprog)? {
                let ty = type_name.as_deref().unwrap_or("float");
                let mut cmd = format!("{gprog} {ty} {name} = ({args})");
                if !trailing.is_empty() {
                    cmd.push(' ');
                    cmd.push_str(trailing);
                }
                // Merge active `by` group variables into `by(...)` option if not already provided
                let mut extra_opts = options_text.trim().to_string();
                if let Some(ref grouping) = self.active_groups {
                    if !grouping.key_columns.is_empty()
                        && !extra_opts.to_ascii_lowercase().contains("by(")
                    {
                        if let Some(ds) = self.dataset.as_ref() {
                            let by_names: Vec<String> = grouping
                                .key_columns
                                .iter()
                                .map(|&c| ds.variables[c].name.clone())
                                .collect();
                            if !extra_opts.is_empty() {
                                extra_opts.push(' ');
                            }
                            extra_opts.push_str(&format!("by({})", by_names.join(" ")));
                        }
                    }
                }
                if !extra_opts.is_empty() {
                    cmd.push_str(", ");
                    cmd.push_str(&extra_opts);
                }
                // User-written `_g*` programs handle `by(...)` themselves; clear active_groups during call.
                let saved_groups = self.active_groups.take();
                let res = self.exec_command_line(&cmd, self.options.quiet);
                self.active_groups = saved_groups;
                res?;
                return Ok(());
            }
        }

        if function == "ends" {
            if self.active_groups.is_some() {
                return Err(rc_err(190, "egen ends() may not be combined with by"));
            }
            let mut mode = "head";
            let mut punct = " ".to_string();
            let mut do_trim = false;
            for tok in split_option_tokens(options_text) {
                let low = tok.to_ascii_lowercase();
                if low == "head" || low == "h" {
                    mode = "head";
                } else if low == "tail" || low == "ta" || low == "tai" {
                    mode = "tail";
                } else if low == "last" || low == "l" || low == "la" || low == "las" {
                    mode = "last";
                } else if low == "trim" || low == "tr" || low == "tri" {
                    do_trim = true;
                } else if let Some(inner) = parse_paren_option(&tok, &["punct", "punc", "pun", "pu", "p"]) {
                    punct = strip_quotes(&inner).to_string();
                } else {
                    return Err(format!("egen option is not implemented: {tok}"));
                }
            }
            let (trailing_rem, qualifiers) = if trailing.is_empty() {
                (String::new(), Qualifiers::default())
            } else {
                split_qualifiers(trailing)?
            };
            if !trailing_rem.trim().is_empty() {
                return Err(format!("unexpected text after egen function: {expression_text}"));
            }
            let (values, max_len) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let col = ds.column_index(args.trim())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let mut out = Vec::with_capacity(ds.row_count());
                let mut mlen = 1usize;
                let delim_chars: Vec<char> = punct.chars().collect();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        out.push(Cell::String(String::new()));
                        continue;
                    }
                    let s = match &ds.rows[r][col] {
                        Cell::String(v) => v.as_str(),
                        _ => "",
                    };
                    let mut res = if delim_chars.is_empty() {
                        match mode {
                            "tail" => "",
                            _ => s,
                        }
                    } else {
                        match mode {
                            "head" => match s.find(|c| delim_chars.contains(&c)) {
                                Some(pos) => &s[..pos],
                                None => s,
                            },
                            "tail" => match s.find(|c| delim_chars.contains(&c)) {
                                Some(pos) => {
                                    let ch_len = s[pos..].chars().next().map_or(1, char::len_utf8);
                                    &s[pos + ch_len..]
                                }
                                None => "",
                            },
                            "last" => match s.rfind(|c| delim_chars.contains(&c)) {
                                Some(pos) => {
                                    let ch_len = s[pos..].chars().next().map_or(1, char::len_utf8);
                                    &s[pos + ch_len..]
                                }
                                None => s,
                            },
                            _ => s,
                        }
                    };
                    if do_trim {
                        res = res.trim();
                    }
                    mlen = mlen.max(res.len());
                    out.push(Cell::String(res.to_string()));
                }
                (out, mlen.clamp(1, 2045))
            };
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            ds.add_variable(name.to_string(), VariableType::FixedString(max_len as u16), values)?;
            self.data_changed = true;
            return Ok(());
        }

        if function == "concat" {
            if self.active_groups.is_some() {
                return Err(rc_err(190, "egen concat() may not be combined with by"));
            }
            let mut punct = String::new();
            let mut fmt_opt: Option<String> = None;
            let mut decode = false;
            let mut maxlength: Option<usize> = None;
            for tok in split_option_tokens(options_text) {
                let low = tok.to_ascii_lowercase();
                if let Some(inner) =
                    parse_paren_option(&tok, &["punct", "punc", "pun", "pu", "p"])
                {
                    punct = strip_quotes(&inner).to_string();
                } else if let Some(inner) = parse_paren_option(&tok, &["format", "f"]) {
                    fmt_opt = Some(strip_quotes(&inner).trim().to_string());
                } else if low == "decode" || low == "d" {
                    decode = true;
                } else if let Some(inner) = parse_paren_option(&tok, &["maxlength", "maxl"]) {
                    maxlength = Some(
                        inner
                            .trim()
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid maxlength({inner})")))?,
                    );
                } else {
                    return Err(rc_err(
                        198,
                        format!("egen option is not implemented: {tok}"),
                    ));
                }
            }
            let (trailing_rem, qualifiers) = if trailing.is_empty() {
                (String::new(), Qualifiers::default())
            } else {
                split_qualifiers(trailing)?
            };
            if !trailing_rem.trim().is_empty() {
                return Err(format!(
                    "unexpected text after egen function: {expression_text}"
                ));
            }
            let (values, max_len) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let cols = expand_varlist_columns(ds, args)?;
                if cols.is_empty() {
                    return Err(rc_err(100, "egen concat() requires a varlist"));
                }
                let mask = self.selected_mask(ds, &qualifiers)?;
                let mut out = Vec::with_capacity(ds.row_count());
                let mut mlen = 1usize;
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        out.push(Cell::String(String::new()));
                        continue;
                    }
                    let mut parts = Vec::with_capacity(cols.len());
                    for &c in &cols {
                        let part = match &ds.rows[r][c] {
                            Cell::String(s) => s.clone(),
                            Cell::Number(v) => {
                                if decode && !ds.variables[c].value_label.is_empty() {
                                    let lbl_name = &ds.variables[c].value_label;
                                    let decoded = ds
                                        .value_labels
                                        .iter()
                                        .find(|s| s.name() == lbl_name)
                                        .and_then(|vl| {
                                            vl.entries()
                                                .iter()
                                                .find(|e| e.value() as f64 == *v)
                                                .map(|e| e.label().to_string())
                                        });
                                    match decoded {
                                        Some(lbl) => match maxlength {
                                            Some(ml) => lbl.chars().take(ml).collect(),
                                            None => lbl,
                                        },
                                        None => format_cell_for_display(&ds.rows[r][c]),
                                    }
                                } else if let Some(ref f) = fmt_opt {
                                    crate::expression::format_with_stata_fmt_in_dir(
                                        *v,
                                        f,
                                        Some(&self.cwd),
                                    )
                                } else {
                                    format_cell_for_display(&ds.rows[r][c])
                                }
                            }
                            Cell::Missing => ".".to_string(),
                            Cell::ExtendedMissing(m) => m.to_string(),
                        };
                        parts.push(part);
                    }
                    let joined = parts.join(&punct);
                    mlen = mlen.max(joined.len());
                    out.push(Cell::String(joined));
                }
                (out, mlen)
            };
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            let stype = if max_len > 2045 {
                VariableType::LongString
            } else {
                VariableType::FixedString(max_len.max(1) as u16)
            };
            ds.add_variable(name.to_string(), stype, values)?;
            self.data_changed = true;
            return Ok(());
        }

        let opts = parse_egen_options(options_text)?;
        let (trailing_rem, qualifiers) = if trailing.is_empty() {
            (String::new(), Qualifiers::default())
        } else {
            split_qualifiers(trailing)?
        };
        if !trailing_rem.trim().is_empty() {
            return Err(format!("unexpected text after egen function: {expression_text}"));
        }
        let storage_type = storage_type_from_name(type_name.as_deref())?;

        let key_columns = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mut keys = self
                .active_groups
                .as_ref()
                .map(|grouping| grouping.key_columns.clone())
                .unwrap_or_default();
            if let Some(by) = &opts.by {
                for variable in split_names(by) {
                    let column = dataset.column_index(&variable)?;
                    if !keys.contains(&column) {
                        keys.push(column);
                    }
                }
            }
            keys
        };
        let previous_groups = self.active_groups.take();
        let grouping = {
            let dataset = self.dataset.as_ref().unwrap();
            compute_grouping(dataset, &key_columns, false)
        };
        self.active_groups = Some(grouping);
        let mut group_labels: Option<Vec<(i32, String)>> = None;
        let values_result = (|| -> Result<Vec<Cell>, String> {
            let dataset = self.dataset.as_ref().unwrap();
            let row_count = dataset.row_count();
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let grouping = self.active_groups.as_ref().unwrap();
            let mut values = vec![Cell::Missing; row_count];
            match function.as_str() {
                "rowmiss" | "rownonmiss" | "rowmean" | "rowtotal" | "rowmin" | "rowmax" => {
                    let columns = expand_varlist_columns(dataset, args)?;
                    for (row, slot) in values.iter_mut().enumerate() {
                        if !mask[row] {
                            continue;
                        }
                        let mut missing_cnt = 0usize;
                        let mut total = 0.0f64;
                        let mut count = 0usize;
                        let mut min_v: Option<f64> = None;
                        let mut max_v: Option<f64> = None;
                        for &column in &columns {
                            match &dataset.rows[row][column] {
                                Cell::Number(value) => {
                                    total += *value;
                                    count += 1;
                                    min_v = Some(min_v.map_or(*value, |m| m.min(*value)));
                                    max_v = Some(max_v.map_or(*value, |m| m.max(*value)));
                                }
                                Cell::Missing | Cell::ExtendedMissing(_) => missing_cnt += 1,
                                Cell::String(value) => {
                                    if opts.strok && !value.is_empty() {
                                        count += 1;
                                    } else {
                                        missing_cnt += 1;
                                    }
                                }
                            }
                        }
                        *slot = match function.as_str() {
                            "rowmiss" => Cell::Number(missing_cnt as f64),
                            "rownonmiss" => Cell::Number(count as f64),
                            "rowmean" => {
                                if count == 0 {
                                    Cell::Missing
                                } else {
                                    Cell::Number(total / count as f64)
                                }
                            }
                            "rowmin" => min_v.map(Cell::Number).unwrap_or(Cell::Missing),
                            "rowmax" => max_v.map(Cell::Number).unwrap_or(Cell::Missing),
                            _ => {
                                if count == 0 && opts.missing {
                                    Cell::Missing
                                } else {
                                    Cell::Number(total)
                                }
                            }
                        };
                    }
                }
                "tag" => {
                    let arg_columns = expand_varlist_columns(dataset, args)?;
                    if arg_columns.is_empty() {
                        return Err("egen tag() requires a variable list".to_string());
                    }
                    let mut keys = key_columns.clone();
                    for column in arg_columns {
                        if !keys.contains(&column) {
                            keys.push(column);
                        }
                    }
                    let combined = compute_grouping(dataset, &keys, false);
                    values.fill(Cell::Number(0.0));
                    for group in &combined.groups {
                        for &row in group {
                            if !mask[row] {
                                continue;
                            }
                            let has_missing = keys.iter().any(|&c| {
                                matches!(
                                    &dataset.rows[row][c],
                                    Cell::Missing | Cell::ExtendedMissing(_)
                                ) || matches!(&dataset.rows[row][c], Cell::String(s) if s.is_empty())
                            });
                            if has_missing && !opts.missing {
                                continue;
                            }
                            values[row] = Cell::Number(1.0);
                            break;
                        }
                    }
                }
                "group" => {
                    let arg_columns = expand_varlist_columns(dataset, args)?;
                    if arg_columns.is_empty() {
                        return Err("egen group() requires a variable list".to_string());
                    }
                    let mut keys = key_columns.clone();
                    for column in arg_columns {
                        if !keys.contains(&column) {
                            keys.push(column);
                        }
                    }
                    // Eligible rows: selected by if/in, and non-missing unless , missing.
                    let mut eligible_rows: Vec<usize> = (0..row_count)
                        .filter(|&row| {
                            if !mask[row] {
                                return false;
                            }
                            if opts.missing {
                                return true;
                            }
                            !keys.iter().any(|&c| {
                                matches!(
                                    &dataset.rows[row][c],
                                    Cell::Missing | Cell::ExtendedMissing(_)
                                ) || matches!(&dataset.rows[row][c], Cell::String(s) if s.is_empty())
                            })
                        })
                        .collect();
                    eligible_rows.sort_by(|&a, &b| {
                        for &c in &keys {
                            let ord = compare_cells(&dataset.rows[a][c], &dataset.rows[b][c]);
                            if ord != std::cmp::Ordering::Equal {
                                return ord;
                            }
                        }
                        a.cmp(&b)
                    });
                    let mut group_num = 0usize;
                    let mut prev_row: Option<usize> = None;
                    let mut labels_vec: Vec<(i32, String)> = Vec::new();
                    for row in eligible_rows {
                        let same = prev_row.is_some_and(|p| {
                            keys.iter().all(|&c| {
                                compare_cells(&dataset.rows[p][c], &dataset.rows[row][c])
                                    == std::cmp::Ordering::Equal
                            })
                        });
                        if !same {
                            group_num += 1;
                            if opts.label {
                                let mut parts = Vec::with_capacity(keys.len());
                                for &c in &keys {
                                    let cell = &dataset.rows[row][c];
                                    let mut piece = match cell {
                                        Cell::String(s) => s.clone(),
                                        Cell::Number(v) => {
                                            let lname = &dataset.variables[c].value_label;
                                            if !lname.is_empty() {
                                                if let Some(lbl) = dataset
                                                    .value_labels
                                                    .iter()
                                                    .find(|s| s.name() == lname)
                                                    .and_then(|s| {
                                                        s.entries()
                                                            .iter()
                                                            .find(|e| e.value() == *v as i32)
                                                            .map(|e| e.label().to_string())
                                                    })
                                                {
                                                    lbl
                                                } else {
                                                    format_stata_number(*v)
                                                }
                                            } else {
                                                format_stata_number(*v)
                                            }
                                        }
                                        Cell::Missing => ".".to_string(),
                                        Cell::ExtendedMissing(m) => m.to_string(),
                                    };
                                    if let Some(t) = opts.truncate {
                                        if piece.chars().count() > t {
                                            piece = piece.chars().take(t).collect();
                                        }
                                    }
                                    parts.push(piece);
                                }
                                labels_vec.push((group_num as i32, parts.join(" ")));
                            }
                        }
                        values[row] = Cell::Number(group_num as f64);
                        prev_row = Some(row);
                    }
                    if opts.label {
                        group_labels = Some(labels_vec);
                    }
                }
                "pc" => {
                    if args.is_empty() {
                        return Err("egen pc() requires an argument".to_string());
                    }
                    let mut row_vals: Vec<Option<f64>> = vec![None; row_count];
                    let mut group_totals = vec![0.0f64; grouping.groups.len()];
                    let mut group_counts = vec![0usize; grouping.groups.len()];
                    for row in 0..row_count {
                        if !mask[row] {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        match evaluate(args, &env)? {
                            Cell::Number(v) => {
                                row_vals[row] = Some(v);
                                let gid = grouping.group_of_row[row];
                                group_totals[gid] += v;
                                group_counts[gid] += 1;
                            }
                            Cell::Missing | Cell::ExtendedMissing(_) => {}
                            Cell::String(_) => {
                                return Err("egen pc() requires a numeric expression".to_string())
                            }
                        }
                    }
                    let scale = if opts.prop { 1.0 } else { 100.0 };
                    for row in 0..row_count {
                        if let Some(v) = row_vals[row] {
                            let gid = grouping.group_of_row[row];
                            let tot = group_totals[gid];
                            if group_counts[gid] > 0 && tot != 0.0 {
                                values[row] = Cell::Number(scale * v / tot);
                            }
                        }
                    }
                }
                "rank" => {
                    if args.is_empty() {
                        return Err("egen rank() requires an argument".to_string());
                    }
                    let mut per_group: Vec<Vec<(usize, f64)>> =
                        vec![Vec::new(); grouping.groups.len()];
                    for (row, &selected) in mask.iter().enumerate() {
                        if !selected {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        match evaluate(args, &env)? {
                            Cell::Number(v) => {
                                let gid = grouping.group_of_row[row];
                                per_group[gid].push((row, v));
                            }
                            Cell::Missing | Cell::ExtendedMissing(_) => {}
                            Cell::String(_) => {
                                return Err("egen rank() requires a numeric expression".to_string())
                            }
                        }
                    }
                    for entries in &mut per_group {
                        if opts.field {
                            entries.sort_by(|a, b| {
                                b.1.partial_cmp(&a.1)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                                    .then_with(|| a.0.cmp(&b.0))
                            });
                            let mut i = 0;
                            while i < entries.len() {
                                let mut j = i + 1;
                                while j < entries.len() && entries[j].1 == entries[i].1 {
                                    j += 1;
                                }
                                let rank_val = (i + 1) as f64;
                                for &(row, _) in &entries[i..j] {
                                    values[row] = Cell::Number(rank_val);
                                }
                                i = j;
                            }
                        } else {
                            entries.sort_by(|a, b| {
                                a.1.partial_cmp(&b.1)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                                    .then_with(|| a.0.cmp(&b.0))
                            });
                            if opts.unique {
                                for (idx, &(row, _)) in entries.iter().enumerate() {
                                    values[row] = Cell::Number((idx + 1) as f64);
                                }
                            } else {
                                let mut i = 0;
                                while i < entries.len() {
                                    let mut j = i + 1;
                                    while j < entries.len() && entries[j].1 == entries[i].1 {
                                        j += 1;
                                    }
                                    let rank_val = if opts.track {
                                        (i + 1) as f64
                                    } else {
                                        // Average rank for ties: mean of (i+1)..=j
                                        ((i + 1) + j) as f64 / 2.0
                                    };
                                    for &(row, _) in &entries[i..j] {
                                        values[row] = Cell::Number(rank_val);
                                    }
                                    i = j;
                                }
                            }
                        }
                    }
                }
                "cut" => {
                    let col = dataset.column_index(args.trim())?;
                    let mut cuts: Vec<f64> = if let Some(ref at_str) = opts.at {
                        let normalized = at_str.replace(',', " ");
                        let nums = parse_numlist(&normalized)?;
                        let mut v: Vec<f64> = nums
                            .into_iter()
                            .map(|s| {
                                s.parse::<f64>().map_err(|_| {
                                    rc_err(121, format!("invalid egen cut at() value '{s}'"))
                                })
                            })
                            .collect::<Result<Vec<_>, _>>()?;
                        v.sort_by(|a, b| a.total_cmp(b));
                        v.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                        v
                    } else if let Some(g) = opts.group {
                        if g == 0 {
                            return Err(rc_err(198, "egen cut group() must be positive"));
                        }
                        let mut vals_nm: Vec<f64> = (0..row_count)
                            .filter(|&r| mask[r])
                            .filter_map(|r| dataset.rows[r][col].as_number())
                            .collect();
                        vals_nm.sort_by(|a, b| a.total_cmp(b));
                        let mut v = Vec::new();
                        if !vals_nm.is_empty() {
                            for k in 0..g {
                                let idx = (k * vals_nm.len()) / g;
                                v.push(vals_nm[idx]);
                            }
                            v.push(*vals_nm.last().unwrap() + 1.0);
                        }
                        v
                    } else {
                        return Err(rc_err(198, "egen cut() requires at() or group()"));
                    };
                    if cuts.len() < 2 {
                        return Err(rc_err(198, "egen cut() requires at least two cutpoints"));
                    }
                    let _ = &mut cuts;
                    let use_icodes = opts.icodes || opts.group.is_some();
                    for r in 0..row_count {
                        if !mask[r] {
                            continue;
                        }
                        let Some(x) = dataset.rows[r][col].as_number() else {
                            continue;
                        };
                        if x < cuts[0] || x >= *cuts.last().unwrap() {
                            continue;
                        }
                        for (i, win) in cuts.windows(2).enumerate() {
                            if x >= win[0] && x < win[1] {
                                values[r] = Cell::Number(if use_icodes {
                                    i as f64
                                } else {
                                    win[0]
                                });
                                break;
                            }
                        }
                    }
                    if opts.label {
                        let mut lbls = Vec::new();
                        for (i, &c_lo) in cuts.iter().enumerate().take(cuts.len() - 1) {
                            let code = if use_icodes {
                                i as i32
                            } else {
                                c_lo.round() as i32
                            };
                            lbls.push((code, format!("{}-", format_stata_number(c_lo))));
                        }
                        group_labels = Some(lbls);
                    }
                }
                "std" => {
                    if args.is_empty() {
                        return Err("egen std() requires an argument".to_string());
                    }
                    let target_mean = opts.mean.unwrap_or(0.0);
                    let target_sd = opts.std.unwrap_or(1.0);
                    let mut per_group: Vec<Vec<(usize, f64)>> = vec![Vec::new(); grouping.groups.len()];
                    for (row, &selected) in mask.iter().enumerate() {
                        if !selected {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        match evaluate(args, &env)? {
                            Cell::Number(v) => per_group[grouping.group_of_row[row]].push((row, v)),
                            Cell::Missing | Cell::ExtendedMissing(_) => {}
                            Cell::String(_) => {
                                return Err("egen std() requires a numeric expression".to_string())
                            }
                        }
                    }
                    for group_pairs in &per_group {
                        if group_pairs.len() < 2 {
                            continue;
                        }
                        let n = group_pairs.len() as f64;
                        let mean = group_pairs.iter().map(|(_, x)| x).sum::<f64>() / n;
                        let var = group_pairs
                            .iter()
                            .map(|(_, x)| (x - mean).powi(2))
                            .sum::<f64>()
                            / (n - 1.0);
                        let sd = var.sqrt();
                        if sd == 0.0 || !sd.is_finite() {
                            continue;
                        }
                        for &(row, x) in group_pairs {
                            values[row] = Cell::Number(((x - mean) / sd) * target_sd + target_mean);
                        }
                    }
                }
                "mean" | "median" | "sd" | "min" | "max" | "sum" | "total" | "count" => {
                    if args.is_empty() {
                        return Err(format!("egen {function}() requires an argument"));
                    }
                    let mut per_group: Vec<Vec<f64>> = vec![Vec::new(); grouping.groups.len()];
                    for (row, &selected) in mask.iter().enumerate() {
                        if !selected {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        let cell = evaluate(args, &env)?;
                        let value = match cell {
                            Cell::Number(value) => value,
                            Cell::Missing | Cell::ExtendedMissing(_) => continue,
                            Cell::String(_) => {
                                return Err(format!("egen {function}() requires a numeric expression"))
                            }
                        };
                        let group_id = grouping.group_of_row[row];
                        per_group[group_id].push(value);
                    }
                    let results: Vec<Cell> = per_group
                        .iter()
                        .map(|group_values| match function.as_str() {
                            "mean" => {
                                if group_values.is_empty() {
                                    Cell::Missing
                                } else {
                                    Cell::Number(
                                        group_values.iter().sum::<f64>() / group_values.len() as f64,
                                    )
                                }
                            }
                            "sd" => {
                                if group_values.len() < 2 {
                                    Cell::Missing
                                } else {
                                    let mean = group_values.iter().sum::<f64>()
                                        / group_values.len() as f64;
                                    let var = group_values
                                        .iter()
                                        .map(|x| (x - mean).powi(2))
                                        .sum::<f64>()
                                        / (group_values.len() - 1) as f64;
                                    Cell::Number(var.sqrt())
                                }
                            }
                            "median" => {
                                if group_values.is_empty() {
                                    Cell::Missing
                                } else {
                                    let mut sorted = group_values.clone();
                                    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                                    let middle = sorted.len() / 2;
                                    let median = if sorted.len() % 2 == 0 {
                                        (sorted[middle - 1] + sorted[middle]) / 2.0
                                    } else {
                                        sorted[middle]
                                    };
                                    Cell::Number(median)
                                }
                            }
                            "min" => group_values
                                .iter()
                                .copied()
                                .reduce(f64::min)
                                .map(Cell::Number)
                                .unwrap_or(Cell::Missing),
                            "max" => group_values
                                .iter()
                                .copied()
                                .reduce(f64::max)
                                .map(Cell::Number)
                                .unwrap_or(Cell::Missing),
                            "count" => Cell::Number(group_values.len() as f64),
                            "sum" | "total" => {
                                if group_values.is_empty() && opts.missing {
                                    Cell::Missing
                                } else {
                                    Cell::Number(group_values.iter().sum())
                                }
                            }
                            _ => Cell::Missing,
                        })
                        .collect();
                    for (group_id, group) in grouping.groups.iter().enumerate() {
                        for &row in group {
                            if mask[row] {
                                values[row] = results[group_id].clone();
                            }
                        }
                    }
                }
                other => return Err(format!("egen function '{other}()' is not implemented")),
            }
            Ok(values)
        })();
        self.active_groups = previous_groups;
        let values = values_result?;
        let ds = self.dataset.as_mut().unwrap();
        ds.add_variable(name.to_string(), storage_type, values)?;
        if let Some(labels) = group_labels {
            let lbl_name = opts.lname.unwrap_or_else(|| name.to_string());
            ds.define_value_label(&lbl_name, &labels, false);
            ds.set_value_label_name(name, &lbl_name)?;
        }
        Ok(())
    }

    pub(super) fn exec_drawnorm(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let var_names = split_names(main.trim());
        if var_names.is_empty() {
            return Err("drawnorm requires at least one new variable name".to_string());
        }
        let mut means: Vec<f64> = Vec::new();
        let mut sds: Vec<f64> = Vec::new();
        let mut cov_mat_name: Option<String> = None;
        let mut corr_mat_name: Option<String> = None;
        let mut n_obs: Option<usize> = None;
        let mut clear = false;
        let mut double_storage = false;
        let mut seed_val: Option<u64> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if opt.eq_ignore_ascii_case("double") {
                double_storage = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["means", "mean", "m"]) {
                let trimmed = inner.trim();
                if let Some(m) = resolve_matrix(
                    trimmed,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) {
                    means.extend(m.data.iter().copied());
                } else {
                    for tok in trimmed.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()) {
                        let v = tok.parse::<f64>().map_err(|_| format!("drawnorm invalid means(): {inner}"))?;
                        means.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sds", "sd", "s"]) {
                let trimmed = inner.trim();
                if let Some(m) = resolve_matrix(
                    trimmed,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) {
                    sds.extend(m.data.iter().copied());
                } else {
                    for tok in trimmed.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()) {
                        let v = tok.parse::<f64>().map_err(|_| format!("drawnorm invalid sds(): {inner}"))?;
                        sds.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cov", "cova", "covar", "covaria", "covarianc", "covariance"]) {
                cov_mat_name = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["corr", "corre", "correl", "correlation"]) {
                corr_mat_name = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                let n = inner.trim().parse::<usize>().map_err(|_| format!("drawnorm invalid n(): {inner}"))?;
                if n == 0 {
                    return Err(crate::errors::rc_err(198, "drawnorm n() must be positive"));
                }
                n_obs = Some(n);
            } else if let Some(inner) = parse_paren_option(&opt, &["seed"]) {
                let s = inner.trim().parse::<u64>().map_err(|_| format!("drawnorm invalid seed(): {inner}"))?;
                seed_val = Some(s);
            } else {
                return Err(format!("drawnorm option is not implemented: {opt}"));
            }
        }
        // Resolve and validate covariance / correlation matrix BEFORE mutating dataset.
        let p = var_names.len();
        let chol_lower: Option<Vec<f64>> = if let Some(ref mname) = cov_mat_name.clone().or(corr_mat_name.clone()) {
            let is_corr = cov_mat_name.is_none();
            let m = resolve_matrix(
                mname,
                &self.matrices,
                &self.r_matrices,
                &self.e_matrices,
                self.last_regression.as_ref(),
            )
            .ok_or_else(|| crate::errors::rc_err(111, format!("matrix {mname} not found")))?;
            if m.rows != m.cols {
                return Err(crate::errors::rc_err(505, format!("matrix {mname} is not square")));
            }
            if m.rows != p {
                return Err(crate::errors::rc_err(503, format!("matrix {mname} is not conformable with varlist")));
            }
            let mut sigma = m.data.clone();
            if is_corr && !sds.is_empty() {
                for r in 0..p {
                    let sr = sds.get(r).or_else(|| sds.first()).copied().unwrap_or(1.0);
                    for c in 0..p {
                        let sc = sds.get(c).or_else(|| sds.first()).copied().unwrap_or(1.0);
                        sigma[r * p + c] *= sr * sc;
                    }
                }
            }
            // Check symmetry and compute Cholesky factor L (L * L' = Sigma).
            let mut l = vec![0.0_f64; p * p];
            for i in 0..p {
                for j in 0..=i {
                    let sym_diff = (sigma[i * p + j] - sigma[j * p + i]).abs();
                    let scale = sigma[i * p + j].abs().max(sigma[j * p + i].abs()).max(1.0);
                    if !sigma[i * p + j].is_finite() || sym_diff > 1e-6 * scale {
                        return Err(crate::errors::rc_err(505, format!("matrix {mname} is not symmetric")));
                    }
                    let mut sum = sigma[i * p + j];
                    for k in 0..j {
                        sum -= l[i * p + k] * l[j * p + k];
                    }
                    if i == j {
                        if sum <= 0.0 {
                            return Err(crate::errors::rc_err(506, format!("matrix {mname} is not positive definite")));
                        }
                        l[i * p + j] = sum.sqrt();
                    } else {
                        l[i * p + j] = sum / l[j * p + j];
                    }
                }
            }
            Some(l)
        } else {
            None
        };
        if let Some(s) = seed_val {
            self.rng_state.borrow_mut().reseed(s);
        }
        if clear {
            self.dataset = None;
        }
        if let Some(n) = n_obs {
            if self.dataset.is_none() || self.dataset.as_ref().is_some_and(|d| d.row_count() == 0) {
                self.exec_set(&format!("obs {n}"))?;
                if !self.options.quiet {
                    println!("(obs {})", coef_table::fmt_int_commas(n));
                }
            }
        }
        let target_n = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory; specify n(#) or set obs".to_string())?
            .row_count();
        let stype = if double_storage || self.default_type == VariableType::Double {
            VariableType::Double
        } else {
            VariableType::Float
        };
        let env = self.scalar_env();
        let mut new_cols: Vec<(String, Vec<Cell>)> = Vec::with_capacity(p);
        if let Some(l) = chol_lower {
            let mut cols_data: Vec<Vec<Cell>> = (0..p).map(|_| Vec::with_capacity(target_n)).collect();
            let mut z = vec![0.0_f64; p];
            for _ in 0..target_n {
                for slot in &mut z {
                    *slot = match evaluate("rnormal()", &env)? {
                        Cell::Number(v) => v,
                        _ => 0.0,
                    };
                }
                for i in 0..p {
                    let mu = means.get(i).or_else(|| means.first()).copied().unwrap_or(0.0);
                    let mut acc = mu;
                    for j in 0..=i {
                        acc += l[i * p + j] * z[j];
                    }
                    cols_data[i].push(Cell::Number(acc));
                }
            }
            for (name, vals) in var_names.into_iter().zip(cols_data) {
                new_cols.push((name, vals));
            }
        } else {
            for (idx, name) in var_names.iter().enumerate() {
                let mu = means.get(idx).or_else(|| means.first()).copied().unwrap_or(0.0);
                let sd = sds.get(idx).or_else(|| sds.first()).copied().unwrap_or(1.0);
                let expr = format!("rnormal({mu}, {sd})");
                let mut vals = Vec::with_capacity(target_n);
                for _ in 0..target_n {
                    vals.push(evaluate(&expr, &env)?);
                }
                new_cols.push((name.clone(), vals));
            }
        }
        let dataset = self.dataset.as_mut().unwrap();
        for (name, vals) in new_cols {
            dataset.add_variable(name, stype, vals)?;
        }
        Ok(())
    }

    pub(super) fn exec_expand(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else {
                return Err(format!("expand option is not implemented: {opt}"));
            }
        }
        let main = main.trim().strip_prefix('=').unwrap_or(main.trim()).trim();
        let (expr_str, qualifiers) = split_qualifiers(main)?;
        let expr_str = expr_str.trim();
        if expr_str.is_empty() {
            return Err("expand requires an expression".to_string());
        }
        let (extra_rows, orig_count) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if let Some(ref g) = gen_var {
                if dataset.variable_index(g).is_some() {
                    return Err(format!("variable '{g}' already defined"));
                }
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let orig_count = dataset.row_count();
            let mut extra_rows: Vec<Vec<Cell>> = Vec::new();
            for (row_idx, &selected) in mask.iter().enumerate() {
                if !selected {
                    continue;
                }
                let env = self.row_env(dataset, row_idx);
                let cell = evaluate(expr_str, &env)?;
                let n = match cell {
                    Cell::Number(v) => v.round() as i64,
                    Cell::Missing | Cell::ExtendedMissing(_) => 1,
                    Cell::String(_) => return Err("expand expression must be numeric".to_string()),
                };
                if n > 1 {
                    for _ in 1..n {
                        extra_rows.push(dataset.rows[row_idx].clone());
                    }
                }
            }
            (extra_rows, orig_count)
        };
        let created = extra_rows.len();
        if orig_count + created > self.options.max_obs {
            return Err(format!(
                "expand would exceed observation limit ({})",
                self.options.max_obs
            ));
        }
        let dataset = self.dataset.as_mut().unwrap();
        if created > 0 {
            dataset.rows.extend(extra_rows);
            dataset.sort_order.clear();
        }
        if let Some(g) = gen_var {
            let mut flags = Vec::with_capacity(orig_count + created);
            flags.resize(orig_count, Cell::Number(0.0));
            flags.resize(orig_count + created, Cell::Number(1.0));
            dataset.add_variable(g, VariableType::Byte, flags)?;
        }
        if !quiet {
            println!("({created} observations created)");
        }
        Ok(())
    }

    pub(super) fn exec_recast(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut force = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else {
                return Err(format!("recast option is not implemented: {opt}"));
            }
        }
        let (type_word, vars_str) = split_word(main.trim());
        if type_word.is_empty() || vars_str.trim().is_empty() {
            return Err("recast requires a type and varlist".to_string());
        }
        let target_type = storage_type_from_name(Some(type_word))?;
        let target_is_str = is_string_type(target_type);
        let quiet_opt = self.options.quiet;
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let col_indices = expand_varlist_columns(dataset, vars_str.trim())?;
        for col in col_indices {
            let src_type = dataset.variables[col].storage_type;
            let src_is_str = is_string_type(src_type);
            if src_is_str != target_is_str {
                return Err(format!(
                    "{}: cannot recast between string and numeric types",
                    dataset.variables[col].name
                ));
            }
            let mut changed_count = 0usize;
            let mut new_vals: Vec<Cell> = Vec::with_capacity(dataset.row_count());
            for row in &dataset.rows {
                match &row[col] {
                    Cell::Missing => new_vals.push(Cell::Missing),
                    Cell::ExtendedMissing(ext) => new_vals.push(Cell::ExtendedMissing(*ext)),
                    Cell::Number(v) => {
                        let coerced = coerce_number_to_type(*v, target_type);
                        let changed = match coerced {
                            Cell::Number(nv) => nv != *v,
                            _ => true,
                        };
                        if changed {
                            changed_count += 1;
                        }
                        new_vals.push(coerced);
                    }
                    Cell::String(s) => {
                        let max_len = match target_type {
                            VariableType::FixedString(w) => w as usize,
                            _ => s.len(),
                        };
                        if s.len() > max_len {
                            changed_count += 1;
                            let mut end = max_len;
                            while end > 0 && !s.is_char_boundary(end) {
                                end -= 1;
                            }
                            new_vals.push(Cell::String(s[..end].to_string()));
                        } else {
                            new_vals.push(Cell::String(s.clone()));
                        }
                    }
                }
            }
            if changed_count > 0 && !force {
                if !quiet_opt {
                    println!(
                        "{}: {changed_count} values would be changed; not changed",
                        dataset.variables[col].name
                    );
                }
                continue;
            }
            for (row, val) in dataset.rows.iter_mut().zip(new_vals) {
                row[col] = val;
            }
            dataset.variables[col].storage_type = target_type;
            if let VariableType::FixedString(w) = target_type {
                let left = dataset.variables[col].format.starts_with("%-");
                dataset.variables[col].format = if left {
                    format!("%-{w}s")
                } else {
                    format!("%{w}s")
                };
            }
        }
        self.data_changed = true;
        Ok(())
    }

    pub(super) fn exec_drop(&mut self, rest: &str) -> Result<(), String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
            if !main.trim().is_empty() {
                return Err("drop cannot combine variable names with if/in qualifiers".to_string());
            }
            let mask = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                self.selected_mask(dataset, &qualifiers)?
            };
            let dataset = self.dataset.as_mut().unwrap();
            let before = dataset.rows.len();
            let mut index = 0usize;
            dataset.rows.retain(|_| {
                let keep = !mask[index];
                index += 1;
                keep
            });
            let deleted = before - dataset.rows.len();
            if deleted > 0 {
                dataset.sort_preserve_tags.clear();
                self.data_changed = true;
            }
            if !self.options.quiet {
                let noun = if deleted == 1 {
                    "observation"
                } else {
                    "observations"
                };
                println!("({deleted} {noun} deleted)");
            }
            return Ok(());
        }
        if main.trim() == "_all" || main.trim() == "*" {
            if let Some(dataset) = self.dataset.as_mut() {
                dataset.variables.clear();
                dataset.rows.clear();
                dataset.sort_order.clear();
            }
            self.data_changed = false;
            return Ok(());
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(dataset, &main)?;
        if cols.is_empty() {
            return Err("drop requires variable names or an if/in condition".to_string());
        }
        let names: Vec<String> = cols
            .into_iter()
            .map(|c| dataset.variables[c].name.clone())
            .collect();
        for name in names {
            dataset.drop_variable(&name)?;
        }
        Ok(())
    }

    pub(super) fn exec_keep(&mut self, rest: &str) -> Result<(), String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
            if !main.trim().is_empty() {
                return Err("keep cannot combine variable names with if/in qualifiers".to_string());
            }
            let mask = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                self.selected_mask(dataset, &qualifiers)?
            };
            let dataset = self.dataset.as_mut().unwrap();
            let mut index = 0usize;
            dataset.rows.retain(|_| {
                let keep = mask[index];
                index += 1;
                keep
            });
            return Ok(());
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let keep_indices = expand_varlist_columns(dataset, &main)?;
        if keep_indices.is_empty() {
            return Err(rc_err(111, "no variables found"));
        }
        dataset.retain_variables(&keep_indices)
    }

    pub(super) fn count_rows(&mut self, rest: &str) -> Result<usize, String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        if !main.trim().is_empty() {
            return Err("count does not accept a variable list".to_string());
        }
        let Some(dataset) = self.dataset.as_ref() else {
            return Ok(0);
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;
        Ok(mask.into_iter().filter(|selected| *selected).count())
    }

    pub(super) fn exec_append(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (kw, files_part) = split_word(main.trim());
        if !kw.eq_ignore_ascii_case("using") {
            return Err("append requires 'using filename'".to_string());
        }
        let file_tokens = split_quoted_tokens(files_part.trim());
        if file_tokens.is_empty() {
            return Err("append using requires at least one filename".to_string());
        }

        let mut gen_var: Option<String> = None;
        let mut keep_vars: Option<Vec<String>> = None;
        let mut nolabel = false;
        let mut force = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if opt.eq_ignore_ascii_case("nonotes") {
                // notes are not copied
            } else if let Some(inner) = parse_paren_option(&opt, &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"]) {
                gen_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["keep"]) {
                keep_vars = Some(split_names(&inner));
            } else {
                return Err(format!("append option is not implemented: {opt}"));
            }
        }

        let mut using_paths: Vec<PathBuf> = Vec::with_capacity(file_tokens.len());
        for raw in &file_tokens {
            let mut p = self.resolve_path(raw)?;
            if p.extension().is_none() {
                p.set_extension("dta");
            }
            using_paths.push(p);
        }

        let mut start_file_idx = 0usize;
        let mut source_ids: Vec<i32>;
        if let Some(existing) = self.dataset.as_ref() {
            source_ids = vec![0; existing.row_count()];
        } else {
            let mut first_ds = Dataset::from_dta(&using_paths[0])?;
            if let Some(ref keep) = keep_vars {
                let mut keep_indices = Vec::new();
                for name in keep {
                    if let Some(idx) = first_ds.variable_index(name) {
                        if !keep_indices.contains(&idx) {
                            keep_indices.push(idx);
                        }
                    }
                }
                first_ds.retain_variables(&keep_indices)?;
            }
            if nolabel {
                first_ds.value_labels.clear();
                for v in &mut first_ds.variables {
                    v.value_label.clear();
                }
            }
            source_ids = vec![1; first_ds.row_count()];
            self.dataset = Some(first_ds);
            start_file_idx = 1;
        }

        let master = self.dataset.as_mut().unwrap();

        if let Some(ref gname) = gen_var {
            if master.variable_index(gname).is_some() {
                return Err(format!("variable '{gname}' already defined"));
            }
        }

        for (file_idx, path) in using_paths.iter().enumerate().skip(start_file_idx) {
            let mut using_ds = Dataset::from_dta(path)?;
            if let Some(ref keep) = keep_vars {
                let mut keep_indices = Vec::new();
                for name in keep {
                    if let Some(idx) = using_ds.variable_index(name) {
                        if !keep_indices.contains(&idx) {
                            keep_indices.push(idx);
                        }
                    }
                }
                using_ds.retain_variables(&keep_indices)?;
            }

            // Map each using column to a master column (adding new columns as needed).
            let mut using_to_master: Vec<usize> = Vec::with_capacity(using_ds.variables.len());
            for uvar in &using_ds.variables {
                if let Some(midx) = master.variable_index(&uvar.name) {
                    let promoted = promote_storage_type(
                        master.variables[midx].storage_type,
                        uvar.storage_type,
                        force,
                    )?;
                    master.variables[midx].storage_type = promoted;
                    using_to_master.push(midx);
                } else {
                    let fill = default_missing_cell(uvar.storage_type);
                    let new_idx = master.variables.len();
                    master.variables.push(uvar.clone());
                    for row in &mut master.rows {
                        row.push(fill.clone());
                    }
                    using_to_master.push(new_idx);
                }
            }

            // Append rows from using_ds.
            let num_cols = master.variables.len();
            for urow in &using_ds.rows {
                let mut new_row: Vec<Cell> = master
                    .variables
                    .iter()
                    .map(|v| default_missing_cell(v.storage_type))
                    .collect();
                for (uidx, cell) in urow.iter().enumerate() {
                    let midx = using_to_master[uidx];
                    let target_type = master.variables[midx].storage_type;
                    let is_target_str = is_string_type(target_type);
                    let is_cell_str = matches!(cell, Cell::String(_));
                    if force && is_target_str != is_cell_str {
                        new_row[midx] = default_missing_cell(target_type);
                    } else {
                        new_row[midx] = cell.clone();
                    }
                }
                debug_assert_eq!(new_row.len(), num_cols);
                master.rows.push(new_row);
                source_ids.push((file_idx + 1) as i32);
            }

            if !nolabel {
                for set in using_ds.value_labels {
                    if !master.value_labels.iter().any(|s| s.name() == set.name()) {
                        master.value_labels.push(set);
                    }
                }
            }
        }

        if let Some(gname) = gen_var {
            let values: Vec<Cell> = source_ids
                .into_iter()
                .map(|id| Cell::Number(f64::from(id)))
                .collect();
            master.add_variable(gname, VariableType::Byte, values)?;
        }

        master.sort_order.clear();
        Ok(())
    }

    pub(super) fn exec_collapse(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        let mut casewise = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("fast") {
                // no-op optimization hint
            } else if opt.eq_ignore_ascii_case("cw") {
                casewise = true;
            } else {
                return Err(format!("collapse option is not implemented: {opt}"));
            }
        }

        let (main_no_weight, weight_clause) = split_weight_clause(main)?;
        let (clist_str, qualifiers) = split_qualifiers(&main_no_weight)?;
        let specs = parse_collapse_clist(&clist_str)?;
        if specs.is_empty() {
            return Err("collapse requires at least one variable specification".to_string());
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut mask = self.selected_mask(dataset, &qualifiers)?;

        let mut by_indices: Vec<usize> = Vec::with_capacity(by_vars.len());
        for name in &by_vars {
            by_indices.push(dataset.column_index(name)?);
        }

        let mut resolved_specs: Vec<(String, String, usize)> = Vec::with_capacity(specs.len());
        let mut seen_targets: std::collections::HashSet<String> =
            by_vars.iter().map(|s| s.to_ascii_lowercase()).collect();
        for (stat, target, source) in specs {
            if target == source && (source.contains('*') || source.contains('?') || source.contains('-')) {
                for src_idx in expand_varlist_columns(dataset, &source)? {
                    let vname = dataset.variables[src_idx].name.clone();
                    let target_lower = vname.to_ascii_lowercase();
                    if !seen_targets.insert(target_lower) {
                        return Err(format!("variable '{vname}' already defined in collapse"));
                    }
                    resolved_specs.push((stat.clone(), vname, src_idx));
                }
            } else {
                let src_idx = dataset.column_index(&source)?;
                let target_lower = target.to_ascii_lowercase();
                if !seen_targets.insert(target_lower) {
                    return Err(format!("variable '{target}' already defined in collapse"));
                }
                resolved_specs.push((stat, target, src_idx));
            }
        }

        let row_weights: Option<(Vec<f64>, WeightKind)> = if let Some((wkind, wexpr)) = weight_clause {
            let mut vals = vec![f64::NAN; dataset.row_count()];
            for (r, slot) in vals.iter_mut().enumerate() {
                if !mask[r] {
                    continue;
                }
                let env = self.row_env(dataset, r);
                match evaluate(&wexpr, &env)? {
                    Cell::Number(w) if w.is_finite() => {
                        if w < 0.0 && wkind != WeightKind::IWeight {
                            return Err(crate::errors::rc_err(402, "negative weights encountered"));
                        }
                        if wkind == WeightKind::FWeight && (w - w.round()).abs() > 1e-9 {
                            return Err(crate::errors::rc_err(
                                401,
                                "may not use noninteger frequency weights",
                            ));
                        }
                        if w <= 0.0 {
                            mask[r] = false;
                        } else {
                            *slot = w;
                        }
                    }
                    Cell::Missing | Cell::ExtendedMissing(_) => {
                        mask[r] = false;
                    }
                    Cell::String(_) => {
                        return Err(crate::errors::rc_err(109, "type mismatch"));
                    }
                    _ => {
                        mask[r] = false;
                    }
                }
            }
            Some((vals, wkind))
        } else {
            None
        };

        if casewise {
            for (r, included) in mask.iter_mut().enumerate() {
                if *included
                    && resolved_specs
                        .iter()
                        .any(|(_, _, src_idx)| dataset.rows[r][*src_idx].is_missing())
                {
                    *included = false;
                }
            }
        }

        // Group selected rows by `by` keys.
        let mut group_order: Vec<Vec<usize>> = Vec::new();
        if by_indices.is_empty() {
            let rows: Vec<usize> = (0..dataset.row_count()).filter(|&r| mask[r]).collect();
            if !rows.is_empty() {
                group_order.push(rows);
            }
        } else {
            let mut selected_rows: Vec<usize> =
                (0..dataset.row_count()).filter(|&r| mask[r]).collect();
            selected_rows.sort_by(|&a, &b| {
                for &col in &by_indices {
                    let ord = compare_cells(&dataset.rows[a][col], &dataset.rows[b][col]);
                    if ord != std::cmp::Ordering::Equal {
                        return ord;
                    }
                }
                std::cmp::Ordering::Equal
            });
            let mut key_map: HashMap<Vec<KeyVal>, usize> = HashMap::new();
            for row_idx in selected_rows {
                let key: Vec<KeyVal> = by_indices
                    .iter()
                    .map(|&col| KeyVal::from_cell(&dataset.rows[row_idx][col]))
                    .collect();
                if let Some(&gidx) = key_map.get(&key) {
                    group_order[gidx].push(row_idx);
                } else {
                    let gidx = group_order.len();
                    key_map.insert(key, gidx);
                    group_order.push(vec![row_idx]);
                }
            }
        }

        let mut new_variables: Vec<VariableMeta> = Vec::new();
        for &col in &by_indices {
            new_variables.push(dataset.variables[col].clone());
        }
        for (stat, target, src_idx) in &resolved_specs {
            let src_stype = dataset.variables[*src_idx].storage_type;
            let stype = if matches!(stat.as_str(), "first" | "last" | "firstnm" | "lastnm") {
                src_stype
            } else if stat == "mean"
                && matches!(
                    src_stype,
                    VariableType::Byte | VariableType::Int | VariableType::Float
                )
            {
                VariableType::Float
            } else {
                VariableType::Double
            };
            new_variables.push(VariableMeta {
                name: target.clone(),
                storage_type: stype,
                format: if dataset.variables[*src_idx].format.is_empty() {
                    default_format(stype).to_string()
                } else {
                    dataset.variables[*src_idx].format.clone()
                },
                label: format!("({stat}) {}", dataset.variables[*src_idx].name),
                value_label: String::new(),
            });
        }

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(group_order.len());
        for group in &group_order {
            let mut row = Vec::with_capacity(new_variables.len());
            let first_row = group[0];
            for &col in &by_indices {
                row.push(dataset.rows[first_row][col].clone());
            }
            let group_w: Option<(Vec<f64>, WeightKind)> = row_weights
                .as_ref()
                .map(|(wvals, wkind)| (group.iter().map(|&r| wvals[r]).collect(), *wkind));
            for (stat, _, src_idx) in &resolved_specs {
                let cells: Vec<&Cell> = group.iter().map(|&r| &dataset.rows[r][*src_idx]).collect();
                let w_arg = group_w.as_ref().map(|(v, k)| (v.as_slice(), *k));
                let cell = compute_collapse_stat(stat, &cells, w_arg)?;
                let cell = match (stat.as_str(), cell, dataset.variables[*src_idx].storage_type) {
                    (
                        "mean",
                        Cell::Number(v),
                        VariableType::Byte | VariableType::Int | VariableType::Float,
                    ) if v.is_finite() => Cell::Number((v as f32) as f64),
                    (_, other, _) => other,
                };
                row.push(cell);
            }
            new_rows.push(row);
        }

        let sort_order: Vec<u32> = (0..by_indices.len()).map(|i| i as u32).collect();
        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: dataset.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order,
            sort_preserve_tags: Vec::new(),
        });
        Ok(())
    }

    pub(super) fn exec_merge(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (merge_type_raw, after_type) = split_word(main.trim());
        let (mut merge_type, is_legacy_merge, keys_and_using) =
            match merge_type_raw.to_ascii_lowercase().as_str() {
                "1:1" | "m:1" | "1:m" | "m:m" => {
                    (merge_type_raw.to_ascii_lowercase(), false, after_type.trim())
                }
                _ => ("1:1".to_string(), true, main.trim()),
            };

        let (keys_str, using_file_raw) = split_using_clause(keys_and_using)?;
        let key_names = split_names(&keys_str);
        if key_names.is_empty() {
            return Err("merge requires key variable(s) before 'using'".to_string());
        }
        let is_seq_merge = key_names.len() == 1 && key_names[0] == "_n";
        if key_names.iter().any(|k| k == "_n")
            && (is_legacy_merge || merge_type != "1:1" || key_names.len() != 1)
        {
            return Err(crate::errors::rc_err(
                198,
                "_n only allowed with merge 1:1 _n",
            ));
        }
        let raw_path = strip_quotes(using_file_raw.trim());
        if raw_path.is_empty() {
            return Err("merge requires a filename after 'using'".to_string());
        }

        let mut merge_var_name = Some("_merge".to_string());
        let mut noreport = false;
        let mut nolabel = false;
        let mut update = false;
        let mut replace_opt = false;
        let mut keepusing: Option<Vec<String>> = None;
        let mut assert_codes: Option<Vec<u8>> = None;
        let mut keep_codes: Option<Vec<u8>> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nogenerate") || opt.eq_ignore_ascii_case("nogen") {
                merge_var_name = None;
            } else if opt.eq_ignore_ascii_case("noreport") {
                noreport = true;
            } else if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if matches!(
                opt.to_ascii_lowercase().as_str(),
                "uniqus" | "uniqusi" | "uniqusin" | "uniqusing"
            ) {
                if is_legacy_merge {
                    merge_type = "m:1".to_string();
                }
            } else if matches!(
                opt.to_ascii_lowercase().as_str(),
                "uniqm" | "uniqma" | "uniqmas" | "uniqmast" | "uniqmaste" | "uniqmaster"
            ) {
                if is_legacy_merge {
                    merge_type = "1:m".to_string();
                }
            } else if opt.eq_ignore_ascii_case("nonotes")
                || opt.eq_ignore_ascii_case("sorted")
                || opt.eq_ignore_ascii_case("sort")
                || opt.eq_ignore_ascii_case("unique")
                || opt.eq_ignore_ascii_case("uniq")
                || opt.eq_ignore_ascii_case("uniqu")
                || opt.eq_ignore_ascii_case("force")
            {
                // accepted compatibility options
            } else if opt.eq_ignore_ascii_case("update") {
                update = true;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace_opt = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &[
                    "g", "ge", "gen", "gene", "gener", "genera", "generat", "generate", "_merge",
                    "_merg", "_mer", "_me", "_m",
                ],
            ) {
                merge_var_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["keepusing", "keepus", "keepu"]) {
                keepusing = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["assert", "asse", "ass"]) {
                assert_codes = Some(parse_merge_result_codes(&inner)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["keep", "kee"]) {
                if is_legacy_merge {
                    // Legacy Stata 10 `merge keys using file, keep(varlist)` is equivalent to `keepusing(varlist)`.
                    keepusing = Some(split_names(&inner));
                } else {
                    keep_codes = Some(parse_merge_result_codes(&inner)?);
                }
            } else {
                return Err(format!("merge option is not implemented: {opt}"));
            }
        }
        if replace_opt && !update {
            return Err("merge option replace requires update".to_string());
        }

        let mut using_path = self.resolve_path(raw_path)?;
        if using_path.extension().is_none() {
            using_path.set_extension("dta");
        }
        let using_ds = Dataset::from_dta(&using_path)?;

        let master = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        if let Some(ref mname) = merge_var_name {
            if master.variable_index(mname).is_some() || using_ds.variable_index(mname).is_some() {
                return Err(format!("variable '{mname}' already defined"));
            }
        }

        let mut master_key_cols = Vec::new();
        let mut using_key_cols = Vec::new();
        if !is_seq_merge {
            master_key_cols.reserve(key_names.len());
            using_key_cols.reserve(key_names.len());
            for k in &key_names {
                master_key_cols.push(master.column_index(k)?);
                using_key_cols.push(using_ds.column_index(k)?);
            }
        }

        let keepusing_set: Option<std::collections::HashSet<usize>> = if let Some(ref ku) = keepusing {
            let mut set = std::collections::HashSet::new();
            for v in ku {
                set.insert(using_ds.column_index(v)?);
            }
            Some(set)
        } else {
            None
        };

        // Check master key uniqueness for 1:1 and 1:m (skipped for 1:1 _n sequential merge).
        if !is_seq_merge && (merge_type == "1:1" || merge_type == "1:m") {
            let mut seen_master: std::collections::HashSet<Vec<KeyVal>> =
                std::collections::HashSet::new();
            for row in &master.rows {
                let key: Vec<KeyVal> = master_key_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&row[c]))
                    .collect();
                if !seen_master.insert(key) {
                    return Err(crate::errors::rc_err(
                        459,
                        format!(
                            "variables {} do not uniquely identify observations in the master data",
                            key_names.join(" ")
                        ),
                    ));
                }
            }
        }

        // Index using rows by key and check using uniqueness for 1:1 and m:1.
        let mut using_index: HashMap<Vec<KeyVal>, Vec<usize>> = HashMap::new();
        if !is_seq_merge {
            for (row_idx, row) in using_ds.rows.iter().enumerate() {
                let key: Vec<KeyVal> = using_key_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&row[c]))
                    .collect();
                let entry = using_index.entry(key).or_default();
                if (merge_type == "1:1" || merge_type == "m:1") && !entry.is_empty() {
                    return Err(crate::errors::rc_err(
                        459,
                        format!(
                            "variables {} do not uniquely identify observations in the using data",
                            key_names.join(" ")
                        ),
                    ));
                }
                entry.push(row_idx);
            }
        }

        // Build output schema: master vars + selected using-only vars + optional _merge.
        // Widen storage types for shared key and overlap columns (e.g., str1 + str5 -> str5)
        // matching Stata [D] merge semantics.
        let widen_var_type = |a: VariableType, b: VariableType| -> VariableType {
            match (a, b) {
                (VariableType::LongString, _) | (_, VariableType::LongString) => {
                    VariableType::LongString
                }
                (VariableType::FixedString(la), VariableType::FixedString(lb)) => {
                    VariableType::FixedString(la.max(lb))
                }
                (VariableType::Double, _) | (_, VariableType::Double) => VariableType::Double,
                (VariableType::Float, _) | (_, VariableType::Float) => VariableType::Float,
                (VariableType::Long, _) | (_, VariableType::Long) => VariableType::Long,
                (VariableType::Int, _) | (_, VariableType::Int) => VariableType::Int,
                _ => a,
            }
        };
        let mut new_variables = master.variables.clone();
        for (&mcol, &ucol) in master_key_cols.iter().zip(using_key_cols.iter()) {
            let widened = widen_var_type(
                new_variables[mcol].storage_type,
                using_ds.variables[ucol].storage_type,
            );
            if widened != new_variables[mcol].storage_type {
                new_variables[mcol].storage_type = widened;
                new_variables[mcol].format = default_format(widened).to_string();
            }
        }
        let mut using_only_cols: Vec<usize> = Vec::new();
        let mut overlap_cols: Vec<(usize, usize)> = Vec::new();
        for (uidx, uvar) in using_ds.variables.iter().enumerate() {
            if using_key_cols.contains(&uidx) {
                continue;
            }
            if let Some(ref allowed) = keepusing_set {
                if !allowed.contains(&uidx) {
                    continue;
                }
            }
            if let Some(mcol) = master.variable_index(&uvar.name) {
                let widened = widen_var_type(new_variables[mcol].storage_type, uvar.storage_type);
                if widened != new_variables[mcol].storage_type {
                    new_variables[mcol].storage_type = widened;
                    new_variables[mcol].format = default_format(widened).to_string();
                }
                overlap_cols.push((mcol, uidx));
            } else {
                using_only_cols.push(uidx);
                new_variables.push(uvar.clone());
            }
        }
        let has_merge_col = merge_var_name.is_some();
        if let Some(ref mname) = merge_var_name {
            new_variables.push(VariableMeta {
                name: mname.clone(),
                storage_type: VariableType::Byte,
                format: default_format(VariableType::Byte).to_string(),
                label: "Matching result from merge".to_string(),
                value_label: "_merge".to_string(),
            });
        }

        let mut using_matched = vec![false; using_ds.row_count()];
        let mut new_rows: Vec<Vec<Cell>> = Vec::new();
        let mut row_codes: Vec<u8> = Vec::new();
        let mut extra_rows: Vec<Vec<Cell>> = Vec::new();
        let mut extra_codes: Vec<u8> = Vec::new();
        let mut counts = [0usize; 6];

        let build_matched_row = |mrow: &[Cell], urow: &[Cell]| -> (Vec<Cell>, u8) {
            let mut out_row = mrow.to_vec();
            let mut code: u8 = 3;
            if update {
                let mut had_update = false;
                let mut had_conflict = false;
                for &(mcol, ucol) in &overlap_cols {
                    let mval = &out_row[mcol];
                    let uval = &urow[ucol];
                    match (mval, uval) {
                        (Cell::Missing, Cell::Missing) => continue,
                        (Cell::Missing, _) => {
                            out_row[mcol] = uval.clone();
                            had_update = true;
                        }
                        (Cell::ExtendedMissing(ma), Cell::ExtendedMissing(ua))
                            if ma == ua =>
                        {
                            continue
                        }
                        (Cell::ExtendedMissing(_), _) => {
                            out_row[mcol] = uval.clone();
                            had_update = true;
                        }
                        (_, Cell::Missing) | (_, Cell::ExtendedMissing(_)) => continue,
                        _ if compare_cells(mval, uval) != std::cmp::Ordering::Equal => {
                            had_conflict = true;
                            if replace_opt {
                                out_row[mcol] = uval.clone();
                            }
                        }
                        _ => {}
                    }
                }
                if had_conflict {
                    code = 5;
                } else if had_update {
                    code = 4;
                }
            }
            for &ucol in &using_only_cols {
                out_row.push(urow[ucol].clone());
            }
            if has_merge_col {
                out_row.push(Cell::Number(code as f64));
            }
            (out_row, code)
        };
        let build_master_only_row = |mrow: &[Cell]| -> Vec<Cell> {
            let mut out_row = mrow.to_vec();
            for &ucol in &using_only_cols {
                out_row.push(default_missing_cell(using_ds.variables[ucol].storage_type));
            }
            if has_merge_col {
                out_row.push(Cell::Number(1.0));
            }
            out_row
        };

        if is_seq_merge {
            for (i, mrow) in master.rows.iter().enumerate() {
                if i < using_ds.rows.len() {
                    using_matched[i] = true;
                    let (out_row, code) = build_matched_row(mrow, &using_ds.rows[i]);
                    new_rows.push(out_row);
                    row_codes.push(code);
                    counts[code as usize] += 1;
                } else {
                    new_rows.push(build_master_only_row(mrow));
                    row_codes.push(1);
                    counts[1] += 1;
                }
            }
        } else if merge_type == "m:m" {
            let mut master_key_counts: HashMap<Vec<KeyVal>, usize> = HashMap::new();
            for mrow in &master.rows {
                let key: Vec<KeyVal> = master_key_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&mrow[c]))
                    .collect();
                *master_key_counts.entry(key).or_insert(0) += 1;
            }
            let mut master_key_seen: HashMap<Vec<KeyVal>, usize> = HashMap::new();
            for mrow in &master.rows {
                let key: Vec<KeyVal> = master_key_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&mrow[c]))
                    .collect();
                if let Some(uro_indices) = using_index.get(&key) {
                    let b = uro_indices.len();
                    let seen = master_key_seen.entry(key.clone()).or_insert(0);
                    let t = *seen;
                    *seen += 1;
                    let total_m = master_key_counts[&key];
                    let uidx = uro_indices[t.min(b - 1)];
                    using_matched[uidx] = true;
                    let (out_row, code) = build_matched_row(mrow, &using_ds.rows[uidx]);
                    new_rows.push(out_row);
                    row_codes.push(code);
                    counts[code as usize] += 1;
                    if t + 1 == total_m && b > total_m {
                        for &extra_uidx in &uro_indices[total_m..b] {
                            using_matched[extra_uidx] = true;
                            let (extra_row, extra_code) =
                                build_matched_row(mrow, &using_ds.rows[extra_uidx]);
                            extra_rows.push(extra_row);
                            extra_codes.push(extra_code);
                            counts[extra_code as usize] += 1;
                        }
                    }
                } else {
                    new_rows.push(build_master_only_row(mrow));
                    row_codes.push(1);
                    counts[1] += 1;
                }
            }
        } else {
            for mrow in &master.rows {
                let key: Vec<KeyVal> = master_key_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&mrow[c]))
                    .collect();
                if let Some(uro_indices) = using_index.get(&key) {
                    for (match_i, &uidx) in uro_indices.iter().enumerate() {
                        using_matched[uidx] = true;
                        let (out_row, code) = build_matched_row(mrow, &using_ds.rows[uidx]);
                        if match_i == 0 {
                            new_rows.push(out_row);
                            row_codes.push(code);
                        } else {
                            extra_rows.push(out_row);
                            extra_codes.push(code);
                        }
                        counts[code as usize] += 1;
                    }
                } else {
                    new_rows.push(build_master_only_row(mrow));
                    row_codes.push(1);
                    counts[1] += 1;
                }
            }
        }

        new_rows.extend(extra_rows);
        row_codes.extend(extra_codes);

        for (uidx, matched) in using_matched.iter().enumerate() {
            if *matched {
                continue;
            }
            let mut out_row: Vec<Cell> = master
                .variables
                .iter()
                .map(|v| default_missing_cell(v.storage_type))
                .collect();
            for (&mcol, &ucol) in master_key_cols.iter().zip(&using_key_cols) {
                out_row[mcol] = using_ds.rows[uidx][ucol].clone();
            }
            for &(mcol, ucol) in &overlap_cols {
                out_row[mcol] = using_ds.rows[uidx][ucol].clone();
            }
            for &ucol in &using_only_cols {
                out_row.push(using_ds.rows[uidx][ucol].clone());
            }
            if has_merge_col {
                out_row.push(Cell::Number(2.0));
            }
            new_rows.push(out_row);
            row_codes.push(2);
            counts[2] += 1;
        }

        if new_rows.len() > self.options.max_obs {
            return Err(rc_err(
                901,
                format!(
                    "merge result ({} obs) exceeds max_obs ({})",
                    new_rows.len(),
                    self.options.max_obs
                ),
            ));
        }

        let mut merged = Dataset {
            release: master.release,
            byte_order: master.byte_order,
            dataset_label: master.dataset_label.clone(),
            timestamp: master.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: master.value_labels.clone(),
            characteristics: master.characteristics.clone(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        if !nolabel {
            for set in using_ds.value_labels {
                if !merged.value_labels.iter().any(|s| s.name() == set.name()) {
                    merged.value_labels.push(set);
                }
            }
        }
        if has_merge_col {
            merged.define_value_label(
                "_merge",
                &[
                    (1, "Master only (1)".to_string()),
                    (2, "Using only (2)".to_string()),
                    (3, "Matched (3)".to_string()),
                    (4, "Missing updated (4)".to_string()),
                    (5, "Nonmissing conflict (5)".to_string()),
                ],
                false,
            );
        }

        // Leave merged dataset in memory even if assert() fails, matching Stata [D] merge.
        self.dataset = Some(merged);

        if let Some(ref allowed) = assert_codes {
            for code in 1u8..=5 {
                if counts[code as usize] > 0 && !allowed.contains(&code) {
                    if !quiet && !self.options.quiet {
                        println!("(merged result left in memory)");
                    }
                    return Err(rc_err(
                        9,
                        format!(
                            "merge: after merge, not all observations matched assert() (unexpected _merge=={code}, {} obs)",
                            counts[code as usize]
                        ),
                    ));
                }
            }
        }

        if let Some(ref keep) = keep_codes {
            if let Some(ds) = self.dataset.as_mut() {
                let mut filtered = Vec::new();
                for (row, code) in ds.rows.drain(..).zip(row_codes) {
                    if keep.contains(&code) {
                        filtered.push(row);
                    }
                }
                ds.rows = filtered;
            }
        }

        if !quiet && !noreport {
            let mut disp_counts = counts;
            if let Some(ref keep) = keep_codes {
                for code in 1u8..=5 {
                    if !keep.contains(&code) {
                        disp_counts[code as usize] = 0;
                    }
                }
            }
            let n_unmatched = disp_counts[1] + disp_counts[2];
            let n_matched = disp_counts[3] + disp_counts[4] + disp_counts[5];
            println!("    Result                      Number of obs");
            println!("    -----------------------------------------");
            println!("    Not matched                 {:>13}", n_unmatched);
            println!("        from master             {:>13}  (_merge==1)", disp_counts[1]);
            println!("        from using              {:>13}  (_merge==2)", disp_counts[2]);
            if update {
                println!("    Matched                     {:>13}", n_matched);
                println!("        not updated             {:>13}  (_merge==3)", disp_counts[3]);
                println!("        missing updated         {:>13}  (_merge==4)", disp_counts[4]);
                println!("        nonmissing conflict     {:>13}  (_merge==5)", disp_counts[5]);
            } else {
                println!("    Matched                     {:>13}  (_merge==3)", n_matched);
            }
            println!("    -----------------------------------------");
        }
        Ok(())
    }

    pub(super) fn exec_joinby(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (keys_str, using_file_raw) = split_using_clause(main.trim())?;
        let raw_path = strip_quotes(using_file_raw.trim());
        if raw_path.is_empty() {
            return Err("joinby requires a filename after 'using'".to_string());
        }

        let mut unmatched = "none".to_string();
        let mut merge_var_name: Option<String> = None;
        let mut update = false;
        let mut replace_opt = false;
        let mut nolabel = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["unmatched", "unm", "un"]) {
                let u = inner.trim().to_ascii_lowercase();
                if !matches!(u.as_str(), "none" | "both" | "master" | "using") {
                    return Err(format!("joinby invalid unmatched() option: {inner}"));
                }
                unmatched = u;
            } else if let Some(inner) = parse_paren_option(&opt, &["_merge"]) {
                merge_var_name = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("update") {
                update = true;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace_opt = true;
            } else if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if opt.eq_ignore_ascii_case("nonotes") {
                // accepted compatibility option
            } else {
                return Err(format!("joinby option is not implemented: {opt}"));
            }
        }
        if replace_opt && !update {
            return Err("joinby option replace requires update".to_string());
        }
        if unmatched != "none" && merge_var_name.is_none() {
            merge_var_name = Some("_merge".to_string());
        }

        let mut using_path = self.resolve_path(raw_path)?;
        if using_path.extension().is_none() {
            using_path.set_extension("dta");
        }
        let using_ds = Dataset::from_dta(&using_path)?;

        let master = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        // Key variables: explicit varlist, or all common variables if omitted.
        let key_names: Vec<String> = if keys_str.trim().is_empty() {
            master
                .variables
                .iter()
                .filter(|v| using_ds.variable_index(&v.name).is_some())
                .map(|v| v.name.clone())
                .collect()
        } else {
            let cols = expand_varlist_columns(master, &keys_str)?;
            cols.into_iter()
                .map(|c| master.variables[c].name.clone())
                .collect()
        };
        if key_names.is_empty() {
            return Err("joinby: no common variables found".to_string());
        }

        if let Some(ref mname) = merge_var_name {
            if master.variable_index(mname).is_some() || using_ds.variable_index(mname).is_some() {
                return Err(format!("variable '{mname}' already defined"));
            }
        }

        let mut master_key_cols = Vec::with_capacity(key_names.len());
        let mut using_key_cols = Vec::with_capacity(key_names.len());
        for k in &key_names {
            master_key_cols.push(master.column_index(k)?);
            using_key_cols.push(using_ds.column_index(k)?);
        }

        let mut using_index: HashMap<Vec<KeyVal>, Vec<usize>> = HashMap::new();
        for (row_idx, row) in using_ds.rows.iter().enumerate() {
            let key: Vec<KeyVal> = using_key_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&row[c]))
                .collect();
            using_index.entry(key).or_default().push(row_idx);
        }

        let mut new_variables = master.variables.clone();
        let mut using_only_cols: Vec<usize> = Vec::new();
        let mut overlap_cols: Vec<(usize, usize)> = Vec::new();
        for (uidx, uvar) in using_ds.variables.iter().enumerate() {
            if using_key_cols.contains(&uidx) {
                continue;
            }
            if let Some(mcol) = master.variable_index(&uvar.name) {
                overlap_cols.push((mcol, uidx));
            } else {
                using_only_cols.push(uidx);
                new_variables.push(uvar.clone());
            }
        }
        let has_merge_col = merge_var_name.is_some();
        if let Some(ref mname) = merge_var_name {
            new_variables.push(VariableMeta {
                name: mname.clone(),
                storage_type: VariableType::Byte,
                format: default_format(VariableType::Byte).to_string(),
                label: "Matching result from joinby".to_string(),
                value_label: "_merge".to_string(),
            });
        }

        let keep_master_unmatched = matches!(unmatched.as_str(), "both" | "master");
        let keep_using_unmatched = matches!(unmatched.as_str(), "both" | "using");
        let mut using_matched = vec![false; using_ds.row_count()];
        let mut new_rows: Vec<Vec<Cell>> = Vec::new();

        for mrow in &master.rows {
            let key: Vec<KeyVal> = master_key_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&mrow[c]))
                .collect();
            if let Some(uro_indices) = using_index.get(&key) {
                for &uidx in uro_indices {
                    using_matched[uidx] = true;
                    let mut out_row = mrow.clone();
                    let mut code: u8 = 3;
                    if update {
                        let mut had_update = false;
                        let mut had_conflict = false;
                        for &(mcol, ucol) in &overlap_cols {
                            let mval = &out_row[mcol];
                            let uval = &using_ds.rows[uidx][ucol];
                            match (mval, uval) {
                                (Cell::Missing, Cell::Missing) => continue,
                                (Cell::Missing, _) => {
                                    out_row[mcol] = uval.clone();
                                    had_update = true;
                                }
                                (Cell::ExtendedMissing(ma), Cell::ExtendedMissing(ua))
                                    if ma == ua =>
                                {
                                    continue
                                }
                                (Cell::ExtendedMissing(_), _) => {
                                    out_row[mcol] = uval.clone();
                                    had_update = true;
                                }
                                (_, Cell::Missing) | (_, Cell::ExtendedMissing(_)) => continue,
                                _ if compare_cells(mval, uval) != std::cmp::Ordering::Equal => {
                                    had_conflict = true;
                                    if replace_opt {
                                        out_row[mcol] = uval.clone();
                                    }
                                }
                                _ => {}
                            }
                        }
                        if had_conflict {
                            code = 5;
                        } else if had_update {
                            code = 4;
                        }
                    }
                    for &ucol in &using_only_cols {
                        out_row.push(using_ds.rows[uidx][ucol].clone());
                    }
                    if has_merge_col {
                        out_row.push(Cell::Number(code as f64));
                    }
                    new_rows.push(out_row);
                }
            } else if keep_master_unmatched {
                let mut out_row = mrow.clone();
                for &ucol in &using_only_cols {
                    out_row.push(default_missing_cell(using_ds.variables[ucol].storage_type));
                }
                if has_merge_col {
                    out_row.push(Cell::Number(1.0));
                }
                new_rows.push(out_row);
            }
        }

        if keep_using_unmatched {
            for (uidx, matched) in using_matched.iter().enumerate() {
                if *matched {
                    continue;
                }
                let mut out_row: Vec<Cell> = master
                    .variables
                    .iter()
                    .map(|v| default_missing_cell(v.storage_type))
                    .collect();
                for (&mcol, &ucol) in master_key_cols.iter().zip(&using_key_cols) {
                    out_row[mcol] = using_ds.rows[uidx][ucol].clone();
                }
                for &(mcol, ucol) in &overlap_cols {
                    out_row[mcol] = using_ds.rows[uidx][ucol].clone();
                }
                for &ucol in &using_only_cols {
                    out_row.push(using_ds.rows[uidx][ucol].clone());
                }
                if has_merge_col {
                    out_row.push(Cell::Number(2.0));
                }
                new_rows.push(out_row);
            }
        }

        let mut joined = Dataset {
            release: master.release,
            byte_order: master.byte_order,
            dataset_label: master.dataset_label.clone(),
            timestamp: master.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: master.value_labels.clone(),
            characteristics: master.characteristics.clone(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        if !nolabel {
            for set in using_ds.value_labels {
                if !joined.value_labels.iter().any(|s| s.name() == set.name()) {
                    joined.value_labels.push(set);
                }
            }
        }
        if has_merge_col {
            joined.define_value_label(
                "_merge",
                &[
                    (1, "Master only (1)".to_string()),
                    (2, "Using only (2)".to_string()),
                    (3, "Matched (3)".to_string()),
                    (4, "Matched (update) (4)".to_string()),
                    (5, "Matched (conflict) (5)".to_string()),
                ],
                false,
            );
        }
        self.dataset = Some(joined);
        Ok(())
    }

    pub(super) fn exec_ipolate(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        let mut epolate = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("epolate") || opt.eq_ignore_ascii_case("ep") {
                epolate = true;
            } else {
                return Err(format!("ipolate option is not implemented: {opt}"));
            }
        }
        let newvar = gen_var.ok_or_else(|| "ipolate requires generate(newvar)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&varlist_str);
        if vars.len() != 2 {
            return Err("ipolate requires exactly 2 variables: yvar xvar".to_string());
        }
        let values = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let y_col = dataset.column_index(&vars[0])?;
            let x_col = dataset.column_index(&vars[1])?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let n_rows = dataset.row_count();
            let mut out = vec![Cell::Missing; n_rows];

            let groups: Vec<Vec<usize>> = if let Some(ref g) = self.active_groups {
                g.groups.clone()
            } else {
                vec![(0..n_rows).collect()]
            };

            for grp in &groups {
                let mut pairs: Vec<(f64, f64)> = Vec::new();
                for &r in grp {
                    if !mask[r] {
                        continue;
                    }
                    if let (Some(xv), Some(yv)) = (
                        dataset.rows[r][x_col].as_number(),
                        dataset.rows[r][y_col].as_number(),
                    ) {
                        pairs.push((xv, yv));
                    }
                }
                pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut knots: Vec<(f64, f64)> = Vec::new();
                let mut idx = 0usize;
                while idx < pairs.len() {
                    let x0 = pairs[idx].0;
                    let mut sum_y = pairs[idx].1;
                    let mut cnt = 1usize;
                    idx += 1;
                    while idx < pairs.len() && (pairs[idx].0 - x0).abs() == 0.0 {
                        sum_y += pairs[idx].1;
                        cnt += 1;
                        idx += 1;
                    }
                    knots.push((x0, sum_y / (cnt as f64)));
                }

                for &r in grp {
                    if !mask[r] {
                        continue;
                    }
                    let Some(xv) = dataset.rows[r][x_col].as_number() else {
                        continue;
                    };
                    if let Some(yv) = dataset.rows[r][y_col].as_number() {
                        out[r] = Cell::Number(yv);
                        continue;
                    }
                    if knots.is_empty() {
                        continue;
                    }
                    if let Some(&(_, yk)) = knots.iter().find(|&&(xk, _)| (xk - xv).abs() == 0.0) {
                        out[r] = Cell::Number(yk);
                        continue;
                    }
                    if knots.len() < 2 {
                        continue;
                    }
                    let first = knots[0];
                    let last = knots[knots.len() - 1];
                    if xv < first.0 {
                        if epolate {
                            let second = knots[1];
                            let y_interp = first.1
                                + (xv - first.0) * (second.1 - first.1) / (second.0 - first.0);
                            out[r] = Cell::Number(y_interp);
                        }
                    } else if xv > last.0 {
                        if epolate {
                            let prev = knots[knots.len() - 2];
                            let y_interp = last.1
                                + (xv - last.0) * (last.1 - prev.1) / (last.0 - prev.0);
                            out[r] = Cell::Number(y_interp);
                        }
                    } else {
                        let pos = knots.partition_point(|&(xk, _)| xk < xv);
                        let (x0, y0) = knots[pos - 1];
                        let (x1, y1) = knots[pos];
                        let y_interp = y0 + (xv - x0) * (y1 - y0) / (x1 - x0);
                        out[r] = Cell::Number(y_interp);
                    }
                }
            }
            out
        };
        let n_miss = values.iter().filter(|c| c.is_missing()).count();
        self.dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?
            .add_variable(newvar, VariableType::Float, values)?;
        if n_miss > 0 && !self.options.quiet {
            let word = if n_miss == 1 { "value" } else { "values" };
            println!("({n_miss} missing {word} generated)");
        }
        Ok(())
    }

    pub(super) fn exec_pctile(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut pcts: Vec<f64> = Vec::new();
        let mut nq_opt: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["percentiles", "percentile", "p"]) {
                for tok in inner.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        pcts.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["nquantiles", "nq", "n"]) {
                nq_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid nquantiles({inner})"))?,
                );
            } else {
                return Err(format!("_pctile option is not implemented: {opt}"));
            }
        }
        if pcts.is_empty() {
            let nq = nq_opt.unwrap_or(2);
            for k in 1..nq {
                pcts.push(100.0 * (k as f64) / (nq as f64));
            }
        }
        let (main_no_w, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let varname = var_str.trim();
        let w_vec: Option<Vec<Option<f64>>> = if let Some((_, w_raw)) = weight_clause {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let w_expr = w_raw.trim();
            let mut ws = Vec::with_capacity(ds.row_count());
            for r in 0..ds.row_count() {
                let mut env = self.scalar_env();
                env.dataset = Some(ds);
                env.row = Some(r);
                let cell = evaluate(w_expr, &env)?;
                ws.push(cell.as_number().filter(|&w| w > 0.0));
            }
            Some(ws)
        } else {
            None
        };
        let mut pairs: Vec<(f64, f64)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(varname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            ds.rows
                .iter()
                .enumerate()
                .filter_map(|(r, row)| {
                    if !mask[r] {
                        return None;
                    }
                    let x = row[col].as_number()?;
                    let w = match &w_vec {
                        Some(ws) => ws[r]?,
                        None => 1.0,
                    };
                    Some((x, w))
                })
                .collect()
        };
        self.r_results.clear();
        if w_vec.is_some() {
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            let total_w: f64 = pairs.iter().map(|(_, w)| *w).sum();
            let tol = 1e-12 * total_w;
            for (idx, p) in pcts.iter().enumerate() {
                let v = if pairs.is_empty() || total_w <= 0.0 || !total_w.is_finite() {
                    Cell::Missing
                } else {
                    let target = (*p / 100.0) * total_w;
                    let mut cum = 0.0;
                    let mut chosen = pairs.last().unwrap().0;
                    for i in 0..pairs.len() {
                        cum += pairs[i].1;
                        if cum + tol >= target {
                            chosen = if (cum - target).abs() <= tol && i + 1 < pairs.len() {
                                0.5 * (pairs[i].0 + pairs[i + 1].0)
                            } else {
                                pairs[i].0
                            };
                            break;
                        }
                    }
                    Cell::Number(chosen)
                };
                self.r_results.insert(format!("r{}", idx + 1), v);
            }
        } else {
            let mut vals: Vec<f64> = pairs.into_iter().map(|(x, _)| x).collect();
            vals.sort_by(|a, b| a.total_cmp(b));
            for (idx, p) in pcts.iter().enumerate() {
                let v = if vals.is_empty() {
                    Cell::Missing
                } else {
                    Cell::Number(stata_percentile(&vals, *p))
                };
                self.r_results.insert(format!("r{}", idx + 1), v);
            }
        }
        Ok(())
    }

    #[allow(clippy::type_complexity)]
    pub(super) fn materialize_ts_tokens(
        &mut self,
        depvar: &str,
        rhs_tokens: &[String],
    ) -> Result<(String, Vec<String>, Vec<(String, String)>), String> {
        let mut temp_map: Vec<(String, String)> = Vec::new();
        let panel_var = self.panel_var.clone();
        let time_var = self.time_var.clone();

        let mut maybe_mat = |tok: &str| -> Result<String, String> {
            if let Some((op, order, base_var)) = crate::dataset::parse_ts_op(tok) {
                let tmp_name = format!("__ts_tmp_{}", temp_map.len());
                let vals = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let vcol = ds.column_index(base_var)?;
                    let n = ds.row_count();
                    let mut v = Vec::with_capacity(n);
                    for r in 0..n {
                        v.push(crate::dataset::eval_ts_op(
                            ds,
                            r,
                            panel_var.as_deref(),
                            time_var.as_deref(),
                            vcol,
                            op,
                            order,
                        )?);
                    }
                    v
                };
                self.dataset
                    .as_mut()
                    .unwrap()
                    .add_variable(tmp_name.clone(), VariableType::Double, vals)?;
                temp_map.push((tmp_name.clone(), tok.to_string()));
                Ok(tmp_name)
            } else {
                Ok(tok.to_string())
            }
        };

        let expanded_rhs = expand_grouped_ts_tokens(rhs_tokens)?;
        let eff_dep = maybe_mat(depvar)?;
        let mut eff_rhs = Vec::with_capacity(expanded_rhs.len());
        for t in &expanded_rhs {
            eff_rhs.push(maybe_mat(t)?);
        }
        Ok((eff_dep, eff_rhs, temp_map))
    }

    pub(super) fn exec_input(&mut self, header: &str, data_lines: &[String]) -> Result<(), String> {
        let (vars_spec, options) = split_comma(header);
        let mut use_label = false;
        let mut automatic = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "label" || low == "lab" || low == "la" {
                use_label = true;
            } else if low == "automatic" || low == "auto" || low == "au" {
                automatic = true;
                use_label = true;
            }
        }
        let tokenize_input_line = |line: &str| -> Vec<String> {
            let mut toks: Vec<String> = Vec::new();
            let chars: Vec<char> = line.chars().collect();
            let mut i = 0usize;
            while i < chars.len() {
                while i < chars.len() && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= chars.len() {
                    break;
                }
                if i + 1 < chars.len() && chars[i] == '`' && chars[i + 1] == '"' {
                    i += 2;
                    let mut depth = 1usize;
                    let mut buf = String::new();
                    while i < chars.len() {
                        if i + 1 < chars.len() && chars[i] == '`' && chars[i + 1] == '"' {
                            depth += 1;
                            buf.push('`');
                            buf.push('"');
                            i += 2;
                        } else if i + 1 < chars.len() && chars[i] == '"' && chars[i + 1] == '\'' {
                            depth -= 1;
                            i += 2;
                            if depth == 0 {
                                break;
                            }
                            buf.push('"');
                            buf.push('\'');
                        } else {
                            buf.push(chars[i]);
                            i += 1;
                        }
                    }
                    toks.push(buf);
                } else if chars[i] == '"' {
                    i += 1;
                    let start = i;
                    while i < chars.len() && chars[i] != '"' {
                        i += 1;
                    }
                    toks.push(chars[start..i].iter().collect());
                    if i < chars.len() {
                        i += 1;
                    }
                } else {
                    let start = i;
                    while i < chars.len() && !chars[i].is_whitespace() {
                        i += 1;
                    }
                    toks.push(chars[start..i].iter().collect());
                }
            }
            toks
        };

        let is_append = vars_spec.trim().is_empty();
        if is_append {
            if self.dataset.is_none() {
                return Err(rc_err(104, "nothing to input"));
            }
            let n_cols = self.dataset.as_ref().unwrap().variables.len();
            if n_cols == 0 {
                return Err(rc_err(104, "nothing to input"));
            }
            let mut new_rows: Vec<Vec<Cell>> = Vec::new();
            for line in data_lines {
                let toks = tokenize_input_line(line);
                if toks.is_empty() {
                    continue;
                }
                let mut row = Vec::with_capacity(n_cols);
                for c in 0..n_cols {
                    let vmeta = self.dataset.as_ref().unwrap().variables[c].clone();
                    let raw = toks.get(c).map(String::as_str).unwrap_or(".");
                    let cell = match vmeta.storage_type {
                        VariableType::FixedString(_) | VariableType::LongString => {
                            Cell::String(if raw == "." { String::new() } else { raw.to_string() })
                        }
                        _ => {
                            if use_label && !vmeta.value_label.is_empty() {
                                let ds_ref = self.dataset.as_ref().unwrap();
                                if let Some(vl) = ds_ref
                                    .value_labels
                                    .iter()
                                    .find(|v| v.name() == vmeta.value_label)
                                {
                                    if let Some(entry) = vl
                                        .entries()
                                        .iter()
                                        .find(|e| e.label().eq_ignore_ascii_case(raw))
                                    {
                                        row.push(crate::dataset::coerce_cell(
                                            Cell::Number(entry.value() as f64),
                                            vmeta.storage_type,
                                        ));
                                        continue;
                                    }
                                }
                            }
                            if let Some(hex_val) = parse_stata_hex_float(raw) {
                                Cell::Number(hex_val)
                            } else {
                                let env = self.scalar_env();
                                evaluate(raw, &env).unwrap_or(Cell::Missing)
                            }
                        }
                    };
                    row.push(crate::dataset::coerce_cell(cell, vmeta.storage_type));
                }
                new_rows.push(row);
            }
            if let Some(ds) = self.dataset.as_mut() {
                let total_obs = ds.rows.len().checked_add(new_rows.len()).ok_or_else(|| {
                    rc_err(901, "input exceeds maximum observation limit")
                })?;
                if total_obs > self.options.max_obs {
                    return Err(rc_err(
                        901,
                        format!(
                            "input ({total_obs} obs) exceeds max_obs ({})",
                            self.options.max_obs
                        ),
                    ));
                }
                if !new_rows.is_empty() {
                    ds.sort_order.clear();
                    ds.sort_preserve_tags.clear();
                    self.data_changed = true;
                }
                ds.rows.extend(new_rows);
            }
            return Ok(());
        }

        // Expand `type(v1 v2:lbl)` and extract optional `:lblname` annotations
        let mut lbl_map: std::collections::HashMap<String, String> =
            std::collections::HashMap::new();
        let mut cleaned_spec = String::new();
        {
            let expanded = vars_spec
                .replace('(', " ( ")
                .replace(')', " ) ");
            let mut cur_type: Option<String> = None;
            let mut in_paren = false;
            for tok in expanded.split_whitespace() {
                if tok == "(" {
                    in_paren = true;
                    continue;
                }
                if tok == ")" {
                    in_paren = false;
                    cur_type = None;
                    continue;
                }
                if !in_paren
                    && (matches!(
                        tok.to_ascii_lowercase().as_str(),
                        "byte" | "int" | "long" | "float" | "double"
                    ) || {
                        let low = tok.to_ascii_lowercase();
                        low == "strl"
                            || low.strip_prefix("str").is_some_and(|n| {
                                !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit())
                            })
                    })
                {
                    cur_type = Some(tok.to_string());
                    continue;
                }
                if let Some((vname, lname)) = tok.split_once(':') {
                    lbl_map.insert(vname.to_string(), lname.to_string());
                    if let Some(ref ty) = cur_type {
                        cleaned_spec.push_str(ty);
                        cleaned_spec.push(' ');
                    }
                    cleaned_spec.push_str(vname);
                    cleaned_spec.push(' ');
                    if !in_paren {
                        cur_type = None;
                    }
                } else {
                    if let Some(ref ty) = cur_type {
                        cleaned_spec.push_str(ty);
                        cleaned_spec.push(' ');
                    }
                    cleaned_spec.push_str(tok);
                    cleaned_spec.push(' ');
                    if !in_paren && !tok.to_ascii_lowercase().starts_with("str") {
                        cur_type = None;
                    }
                }
            }
        }
        let mut vars = parse_postfile_varlist(cleaned_spec.trim())?;
        if vars.is_empty() {
            return Err(rc_err(104, "nothing to input"));
        }
        for v in &mut vars {
            if let Some(lname) = lbl_map.get(&v.name) {
                v.value_label = lname.clone();
            }
        }
        let n_cols = vars.len();
        let existing_labels = self
            .dataset
            .as_ref()
            .map(|d| d.value_labels.clone())
            .unwrap_or_default();
        let mut auto_labels: std::collections::HashMap<String, Vec<(i32, String)>> =
            std::collections::HashMap::new();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(data_lines.len());
        for line in data_lines {
            let toks = tokenize_input_line(line);
            if toks.is_empty() {
                continue;
            }
            let mut row = Vec::with_capacity(n_cols);
            for (c, vmeta) in vars.iter().enumerate() {
                let raw = toks.get(c).map(String::as_str).unwrap_or(".");
                let cell = match vmeta.storage_type {
                    VariableType::FixedString(_) | VariableType::LongString => {
                        Cell::String(if raw == "." { String::new() } else { raw.to_string() })
                    }
                    _ => {
                        if use_label && !vmeta.value_label.is_empty() {
                            if let Some(vl) = existing_labels
                                .iter()
                                .find(|v| v.name() == vmeta.value_label)
                            {
                                if let Some(entry) = vl
                                    .entries()
                                    .iter()
                                    .find(|e| e.label().eq_ignore_ascii_case(raw))
                                {
                                    row.push(crate::dataset::coerce_cell(
                                        Cell::Number(entry.value() as f64),
                                        vmeta.storage_type,
                                    ));
                                    continue;
                                }
                            }
                            if automatic && raw != "." && raw.parse::<f64>().is_err() {
                                let entries = auto_labels
                                    .entry(vmeta.value_label.clone())
                                    .or_default();
                                if let Some((code, _)) =
                                    entries.iter().find(|(_, l)| l.eq_ignore_ascii_case(raw))
                                {
                                    row.push(crate::dataset::coerce_cell(
                                        Cell::Number(*code as f64),
                                        vmeta.storage_type,
                                    ));
                                    continue;
                                }
                                let existing_max = existing_labels
                                    .iter()
                                    .find(|v| v.name() == vmeta.value_label)
                                    .and_then(|vl| vl.entries().iter().map(|e| e.value()).max())
                                    .unwrap_or(0);
                                let auto_max = entries.iter().map(|(c, _)| *c).max().unwrap_or(0);
                                let next_code = existing_max.max(auto_max) + 1;
                                let mut chars = raw.chars();
                                let cap_label = match chars.next() {
                                    None => String::new(),
                                    Some(f) => {
                                        f.to_uppercase().collect::<String>() + chars.as_str()
                                    }
                                };
                                entries.push((next_code, cap_label));
                                row.push(crate::dataset::coerce_cell(
                                    Cell::Number(next_code as f64),
                                    vmeta.storage_type,
                                ));
                                continue;
                            }
                        }
                        if let Some(hex_val) = parse_stata_hex_float(raw) {
                            Cell::Number(hex_val)
                        } else {
                            let env = self.scalar_env();
                            evaluate(raw, &env).unwrap_or(Cell::Missing)
                        }
                    }
                };
                row.push(crate::dataset::coerce_cell(cell, vmeta.storage_type));
            }
            rows.push(row);
        }
        if rows.len() > self.options.max_obs {
            return Err(rc_err(
                901,
                format!(
                    "input ({} obs) exceeds max_obs ({})",
                    rows.len(),
                    self.options.max_obs
                ),
            ));
        }
        // If dataset already has variables, never silently overwrite it:
        // error with r(110) if any requested variable already exists.
        if let Some(ds) = self.dataset.as_mut() {
            if !ds.variables.is_empty() {
                if let Some(dup) = vars
                    .iter()
                    .find(|nv| ds.variables.iter().any(|ev| ev.name == nv.name))
                {
                    return Err(rc_err(
                        110,
                        format!("variable {} already defined", dup.name),
                    ));
                }
                let prev_nvars = ds.variables.len();
                let target_rows = ds.rows.len().max(rows.len());
                if ds.rows.len() < target_rows {
                    ds.sort_order.clear();
                    ds.sort_preserve_tags.clear();
                    for _ in ds.rows.len()..target_rows {
                        let pad: Vec<Cell> = ds.variables[..prev_nvars]
                            .iter()
                            .map(|ev| {
                                if matches!(
                                    ev.storage_type,
                                    VariableType::FixedString(_) | VariableType::LongString
                                ) {
                                    Cell::String(String::new())
                                } else {
                                    Cell::Missing
                                }
                            })
                            .collect();
                        ds.rows.push(pad);
                    }
                }
                for (c, vmeta) in vars.into_iter().enumerate() {
                    let is_str = matches!(
                        vmeta.storage_type,
                        VariableType::FixedString(_) | VariableType::LongString
                    );
                    ds.variables.push(vmeta);
                    for r in 0..ds.rows.len() {
                        let val = rows
                            .get(r)
                            .and_then(|row| row.get(c))
                            .cloned()
                            .unwrap_or_else(|| {
                                if is_str {
                                    Cell::String(String::new())
                                } else {
                                    Cell::Missing
                                }
                            });
                        ds.rows[r].push(val);
                    }
                }
                for (lname, entries) in auto_labels {
                    ds.define_value_label(&lname, &entries, true);
                }
                self.data_changed = true;
                return Ok(());
            }
        }
        let mut ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vars,
            rows,
            value_labels: existing_labels,
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        for (lname, entries) in auto_labels {
            ds.define_value_label(&lname, &entries, true);
        }
        self.dataset = Some(ds);
        self.data_changed = true;
        Ok(())
    }

    pub(super) fn exec_fillin(&mut self, rest: &str) -> Result<(), String> {
        let var_names = split_names(rest.trim());
        if var_names.len() < 2 {
            return Err("fillin requires at least 2 variables".to_string());
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let key_cols: Vec<usize> = var_names
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        // Collect distinct sorted values for each key variable
        let mut distinct: Vec<Vec<Cell>> = Vec::with_capacity(key_cols.len());
        for &col in &key_cols {
            let mut vals: Vec<Cell> = ds.rows.iter().map(|r| r[col].clone()).collect();
            vals.sort_by(compare_cells);
            vals.dedup_by(|a, b| compare_cells(a, b) == std::cmp::Ordering::Equal);
            distinct.push(vals);
        }

        // Index existing key combinations
        let mut existing: std::collections::HashSet<String> = std::collections::HashSet::new();
        for row in &ds.rows {
            let key = key_cols
                .iter()
                .map(|&c| format!("{:?}", row[c]))
                .collect::<Vec<_>>()
                .join("\x1f");
            existing.insert(key);
        }

        let n_orig = ds.row_count();
        let n_vars = ds.variables.len();
        let mut fillin_flags = vec![Cell::Number(0.0); n_orig];

        // Recursive Cartesian product over distinct key values
        let mut combo: Vec<Cell> = Vec::with_capacity(key_cols.len());
        fn gen_combos(
            depth: usize,
            distinct: &[Vec<Cell>],
            combo: &mut Vec<Cell>,
            out: &mut Vec<Vec<Cell>>,
        ) {
            if depth == distinct.len() {
                out.push(combo.clone());
                return;
            }
            for val in &distinct[depth] {
                combo.push(val.clone());
                gen_combos(depth + 1, distinct, combo, out);
                combo.pop();
            }
        }
        let mut all_combos = Vec::new();
        gen_combos(0, &distinct, &mut combo, &mut all_combos);

        for c in all_combos {
            let key = c
                .iter()
                .map(|cell| format!("{cell:?}"))
                .collect::<Vec<_>>()
                .join("\x1f");
            if !existing.contains(&key) {
                let mut new_row = vec![Cell::Missing; n_vars];
                for (i, &col) in key_cols.iter().enumerate() {
                    new_row[col] = c[i].clone();
                }
                ds.rows.push(new_row);
                fillin_flags.push(Cell::Number(1.0));
            }
        }
        let _ = ds.drop_variable("_fillin");
        ds.add_variable("_fillin".to_string(), VariableType::Byte, fillin_flags)?;
        let sort_keys: Vec<(usize, bool)> = key_cols.iter().map(|&c| (c, true)).collect();
        ds.sort_rows(&sort_keys);
        Ok(())
    }

    pub(super) fn exec_tsfill(&mut self, rest: &str) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let full = split_option_tokens(options)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("full"));
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset or xtset)".to_string())?;
        let pname = self.panel_var.clone();

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let t_col = ds.column_index(&tname)?;
        let p_col = match &pname {
            Some(pv) => Some(ds.column_index(pv)?),
            None => None,
        };
        let n_vars = ds.variables.len();

        let global_min = ds
            .rows
            .iter()
            .filter_map(|r| r[t_col].as_number())
            .reduce(f64::min)
            .ok_or_else(|| "tsfill: no non-missing time values".to_string())?;
        let global_max = ds
            .rows
            .iter()
            .filter_map(|r| r[t_col].as_number())
            .reduce(f64::max)
            .unwrap();

        let mut panel_times: HashMap<String, (Option<Cell>, Vec<i64>)> = HashMap::new();
        for row in &ds.rows {
            let Some(tv) = row[t_col].as_number() else {
                continue;
            };
            let pcell = p_col.map(|c| row[c].clone());
            let pkey = pcell
                .as_ref()
                .map(|c| format!("{c:?}"))
                .unwrap_or_default();
            panel_times
                .entry(pkey)
                .or_insert_with(|| (pcell, Vec::new()))
                .1
                .push(tv.round() as i64);
        }

        let g_lo = global_min.round() as i64;
        let g_hi = global_max.round() as i64;
        for (pcell, times) in panel_times.values() {
            let lo = if full {
                g_lo
            } else {
                *times.iter().min().unwrap_or(&g_lo)
            };
            let hi = if full {
                g_hi
            } else {
                *times.iter().max().unwrap_or(&g_hi)
            };
            let set: std::collections::HashSet<i64> = times.iter().copied().collect();
            for t in lo..=hi {
                if !set.contains(&t) {
                    let mut new_row = vec![Cell::Missing; n_vars];
                    if let (Some(pc), Some(pv)) = (p_col, pcell) {
                        new_row[pc] = pv.clone();
                    }
                    new_row[t_col] = Cell::Number(t as f64);
                    ds.rows.push(new_row);
                }
            }
        }
        let mut sort_keys = Vec::new();
        if let Some(pc) = p_col {
            sort_keys.push((pc, true));
        }
        sort_keys.push((t_col, true));
        ds.sort_rows(&sort_keys);
        Ok(())
    }

    pub(super) fn exec_contract(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut freq_name = "_freq".to_string();
        let mut cfreq_name: Option<String> = None;
        let mut percent_name: Option<String> = None;
        let mut cpercent_name: Option<String> = None;
        let mut pct_float = false;
        let mut pct_format = "%8.2f".to_string();
        let mut nomiss = false;
        let mut zero = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["freq", "f"]) {
                freq_name = inner;
            } else if let Some(inner) = parse_paren_option(&opt, &["cfreq", "cf"]) {
                cfreq_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["percent", "p"]) {
                percent_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["cpercent", "cp"]) {
                cpercent_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["format"]) {
                pct_format = inner.trim().to_string();
            } else if opt.eq_ignore_ascii_case("float") {
                pct_float = true;
            } else if opt.eq_ignore_ascii_case("nomiss") {
                nomiss = true;
            } else if opt.eq_ignore_ascii_case("zero") || opt.eq_ignore_ascii_case("z") {
                zero = true;
            } else {
                return Err(format!("contract option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (new_vars, new_rows) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(dataset, varlist_str.trim())?;
            if cols.is_empty() {
                return Err("contract requires a varlist".to_string());
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut groups: Vec<(Vec<Cell>, usize)> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let key: Vec<Cell> = cols.iter().map(|&c| dataset.rows[r][c].clone()).collect();
                if nomiss && key.iter().any(Cell::is_missing) {
                    continue;
                }
                if let Some(entry) = groups.iter_mut().find(|(k, _)| {
                    k.iter()
                        .zip(&key)
                        .all(|(a, b)| compare_cells(a, b) == std::cmp::Ordering::Equal)
                }) {
                    entry.1 += 1;
                } else {
                    groups.push((key, 1));
                }
            }
            if zero {
                let mut distinct_per_col: Vec<Vec<Cell>> = Vec::with_capacity(cols.len());
                for &c in &cols {
                    let mut vals: Vec<Cell> = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            continue;
                        }
                        let cell = &dataset.rows[r][c];
                        if nomiss && cell.is_missing() {
                            continue;
                        }
                        if !vals
                            .iter()
                            .any(|existing| compare_cells(existing, cell) == std::cmp::Ordering::Equal)
                        {
                            vals.push(cell.clone());
                        }
                    }
                    vals.sort_by(compare_cells);
                    distinct_per_col.push(vals);
                }
                if distinct_per_col.iter().all(|v| !v.is_empty()) {
                    let mut total_combos: usize = 1;
                    for vals in &distinct_per_col {
                        total_combos = total_combos
                            .checked_mul(vals.len())
                            .ok_or_else(|| rc_err(901, "contract, zero exceeds maximum observation limit"))?;
                        if total_combos > self.options.max_obs {
                            return Err(rc_err(
                                901,
                                format!(
                                    "contract, zero ({total_combos} obs) exceeds max_obs ({})",
                                    self.options.max_obs
                                ),
                            ));
                        }
                    }
                    let mut combos: Vec<Vec<Cell>> = vec![Vec::with_capacity(cols.len())];
                    for vals in &distinct_per_col {
                        let next_cap = combos
                            .len()
                            .checked_mul(vals.len())
                            .ok_or_else(|| rc_err(901, "contract, zero exceeds maximum observation limit"))?;
                        let mut next = Vec::with_capacity(next_cap);
                        for combo in &combos {
                            for v in vals {
                                let mut row = combo.clone();
                                row.push(v.clone());
                                next.push(row);
                            }
                        }
                        combos = next;
                    }
                    for key in combos {
                        if !groups.iter().any(|(k, _)| {
                            k.iter()
                                .zip(&key)
                                .all(|(a, b)| compare_cells(a, b) == std::cmp::Ordering::Equal)
                        }) {
                            groups.push((key, 0));
                        }
                    }
                }
            }
            groups.sort_by(|(a, _), (b, _)| {
                for (ca, cb) in a.iter().zip(b) {
                    let ord = compare_cells(ca, cb);
                    if ord != std::cmp::Ordering::Equal {
                        return ord;
                    }
                }
                std::cmp::Ordering::Equal
            });
            let total_freq: usize = groups.iter().map(|(_, c)| *c).sum();
            let pct_type = if pct_float {
                VariableType::Float
            } else {
                VariableType::Double
            };
            let mut new_vars: Vec<VariableMeta> =
                cols.iter().map(|&c| dataset.variables[c].clone()).collect();
            let mut seen_names: std::collections::HashSet<String> = new_vars
                .iter()
                .map(|v| v.name.clone())
                .collect();
            let check_unique = |seen: &mut std::collections::HashSet<String>, vname: &str| -> Result<(), String> {
                if !seen.insert(vname.to_string()) {
                    return Err(rc_err(110, format!("variable {vname} already defined")));
                }
                Ok(())
            };
            check_unique(&mut seen_names, &freq_name)?;
            new_vars.push(VariableMeta {
                name: freq_name,
                storage_type: VariableType::Long,
                format: default_format(VariableType::Long).to_string(),
                label: "Frequency".to_string(),
                value_label: String::new(),
            });
            if let Some(cf_name) = cfreq_name.clone() {
                check_unique(&mut seen_names, &cf_name)?;
                new_vars.push(VariableMeta {
                    name: cf_name,
                    storage_type: VariableType::Long,
                    format: default_format(VariableType::Long).to_string(),
                    label: "Cumulative frequency".to_string(),
                    value_label: String::new(),
                });
            }
            if let Some(p_name) = percent_name.clone() {
                check_unique(&mut seen_names, &p_name)?;
                new_vars.push(VariableMeta {
                    name: p_name,
                    storage_type: pct_type,
                    format: pct_format.clone(),
                    label: "Percent".to_string(),
                    value_label: String::new(),
                });
            }
            if let Some(cp_name) = cpercent_name.clone() {
                check_unique(&mut seen_names, &cp_name)?;
                new_vars.push(VariableMeta {
                    name: cp_name,
                    storage_type: pct_type,
                    format: pct_format,
                    label: "Cumulative percent".to_string(),
                    value_label: String::new(),
                });
            }
            let mut cum = 0usize;
            let new_rows: Vec<Vec<Cell>> = groups
                .into_iter()
                .map(|(mut key, cnt)| {
                    cum += cnt;
                    key.push(Cell::Number(cnt as f64));
                    if cfreq_name.is_some() {
                        key.push(Cell::Number(cum as f64));
                    }
                    if percent_name.is_some() {
                        key.push(if total_freq > 0 {
                            Cell::Number(100.0 * (cnt as f64) / (total_freq as f64))
                        } else {
                            Cell::Missing
                        });
                    }
                    if cpercent_name.is_some() {
                        key.push(if total_freq > 0 {
                            Cell::Number(100.0 * (cum as f64) / (total_freq as f64))
                        } else {
                            Cell::Missing
                        });
                    }
                    key
                })
                .collect();
            (new_vars, new_rows)
        };
        let ds = self.dataset.as_mut().unwrap();
        ds.variables = new_vars;
        ds.rows = new_rows;
        ds.sort_order.clear();
        self.data_changed = true;
        Ok(())
    }

    pub(super) fn exec_describe(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut short_mode = false;
        let mut simple_mode = false;
        let mut numbers_mode = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if opt.eq_ignore_ascii_case("short") || opt.eq_ignore_ascii_case("s") {
                short_mode = true;
            } else if low.len() >= 2 && "simple".starts_with(&low) {
                simple_mode = true;
            } else if !low.is_empty() && "numbers".starts_with(&low) {
                numbers_mode = true;
            } else if (low.len() >= 4 && "fullnames".starts_with(&low))
                || (low.len() >= 4 && "varlist".starts_with(&low))
            {
                // accepted formatting/return options (`varlist` populates r(varlist) below)
            } else {
                return Err(format!("describe option is not implemented: {opt}"));
            }
        }
        let (using_main, using_opt) = split_optional_using(main);
        let temp_using_ds: Option<Dataset> = if let Some(u_raw) = using_opt {
            let mut path = self.resolve_path(strip_quotes(u_raw.trim()))?;
            if path.extension().is_none() {
                path.set_extension("dta");
            }
            Some(Dataset::from_dta(&path)?)
        } else {
            None
        };
        let names = split_names(using_main.trim());
        let dataset = match temp_using_ds.as_ref() {
            Some(ds) => ds,
            None => self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?,
        };
        let indices: Vec<usize> = if using_main.trim().is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            expand_varlist_columns(dataset, using_main.trim())?
        };
        let _ = names;

        let n = dataset.row_count();
        let k = dataset.variables.len();
        let sortlist: String = dataset
            .sort_order
            .iter()
            .filter_map(|&idx| dataset.variables.get(idx as usize).map(|v| v.name.as_str()))
            .collect::<Vec<_>>()
            .join(" ");

        let width: usize = dataset
            .variables
            .iter()
            .map(|v| match v.storage_type {
                VariableType::Byte => 1,
                VariableType::Int => 2,
                VariableType::Long | VariableType::Float => 4,
                VariableType::Double => 8,
                VariableType::FixedString(n) => n as usize,
                VariableType::LongString => 8,
            })
            .sum();

        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n as f64));
        r_map.insert("k".to_string(), Cell::Number(k as f64));
        r_map.insert("width".to_string(), Cell::Number(width as f64));
        r_map.insert("widthmax".to_string(), Cell::Number(1_048_576.0));
        r_map.insert("k_max".to_string(), Cell::Number(5_000.0));
        r_map.insert("N_max".to_string(), Cell::Number(2_147_483_619.0));
        r_map.insert("changed".to_string(), Cell::Number(0.0));
        r_map.insert(
            "datalabel".to_string(),
            Cell::String(dataset.dataset_label.clone()),
        );
        r_map.insert("sortlist".to_string(), Cell::String(sortlist.clone()));
        let varlist_str: String = indices
            .iter()
            .map(|&i| dataset.variables[i].name.as_str())
            .collect::<Vec<_>>()
            .join(" ");
        r_map.insert("varlist".to_string(), Cell::String(varlist_str));
        self.r_results = r_map;

        if !quiet {
            if simple_mode {
                let line: Vec<&str> = indices
                    .iter()
                    .map(|&i| dataset.variables[i].name.as_str())
                    .collect();
                println!("{}", line.join("  "));
            } else {
                if self.current_frame != "default" && temp_using_ds.is_none() {
                    println!("Frame: {}", self.current_frame);
                }
                if temp_using_ds.is_none() {
                    if let Some(sfn) = self.globals.get("S_FN") {
                        if !sfn.is_empty() {
                            let disp = std::path::Path::new(sfn)
                                .file_name()
                                .map(|n| n.to_string_lossy().into_owned())
                                .unwrap_or_else(|| sfn.clone());
                            println!("Contains data from {disp}");
                        }
                    }
                }
                if dataset.dataset_label.is_empty() {
                    println!("Observations: {:>10}", coef_table::fmt_int_commas(n));
                } else {
                    println!(
                        "Observations: {:>10}                  {}",
                        coef_table::fmt_int_commas(n),
                        dataset.dataset_label
                    );
                }
                println!("   Variables: {:>10}", k);
                if !short_mode {
                    println!(
                        "{:<16} {:<8} {:<10} {:<12} Variable label",
                        "Variable name", "Storage", "Display", "Value label"
                    );
                    for &i in &indices {
                        let v = &dataset.variables[i];
                        let alias_info = {
                            let mut a_frame = None;
                            let mut a_var = None;
                            for c in &dataset.characteristics {
                                if matches!(
                                    c.target(),
                                    dta::stata::dta::characteristic::CharacteristicTarget::Variable(vn)
                                        if vn == &v.name
                                ) {
                                    if c.name() == "_fralias_frame" {
                                        a_frame = Some(c.value().trim());
                                    } else if c.name() == "_fralias_var" {
                                        a_var = Some(c.value().trim());
                                    }
                                }
                            }
                            match (a_frame, a_var) {
                                (Some(f), Some(tv)) => Some((f, tv)),
                                _ => None,
                            }
                        };
                        let st_label: String = if let Some((af, av)) = alias_info {
                            let linked_ds = if af == self.current_frame {
                                self.dataset.as_ref()
                            } else {
                                self.frames.get(af).and_then(|o| o.as_ref())
                            };
                            linked_ds
                                .and_then(|lds| lds.variable_index(av).map(|vi| &lds.variables[vi]))
                                .map(|lv| storage_type_label(lv.storage_type).to_string())
                                .unwrap_or_else(|| "unknown".to_string())
                        } else {
                            storage_type_label(v.storage_type).to_string()
                        };
                        if numbers_mode {
                            let disp_name = abbrev_name(&v.name, 8);
                            println!(
                                "{:>4}. {:<10} {:<8} {:<10} {:<12} {}",
                                i + 1,
                                disp_name,
                                st_label,
                                v.format,
                                v.value_label,
                                v.label
                            );
                        } else {
                            println!(
                                "{:<16} {:<8} {:<10} {:<12} {}",
                                v.name,
                                st_label,
                                v.format,
                                v.value_label,
                                v.label
                            );
                        }
                    }
                }
                println!("Sorted by: {sortlist}");
                if temp_using_ds.is_none() && self.data_changed && k > 0 {
                    println!("     Note: Dataset has changed since last saved.");
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_list(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noobs = false;
        let mut nolabel = false;
        let mut abbrev: usize = 8;
        for opt in split_option_tokens(options) {
            if matches!(
                opt.to_ascii_lowercase().as_str(),
                "noo" | "noob" | "noobs"
            ) {
                noobs = true;
            } else if matches!(opt.to_ascii_lowercase().as_str(), "nolabel" | "nol") {
                nolabel = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &[
                    "abbreviate", "abbreviat", "abbrevia", "abbrevi", "abbrev", "abbre", "abbr",
                    "abb", "ab",
                ],
            ) {
                if let Ok(n) = inner.trim().parse::<usize>() {
                    abbrev = n.max(5);
                }
            } else if matches!(
                opt.to_ascii_lowercase().as_str(),
                "clean"
                    | "table"
                    | "subvarname"
                    | "subvar"
                    | "compress"
                    | "comp"
                    | "header"
                    | "noheader"
                    | "divider"
                    | "nodivider"
            ) || parse_paren_option(
                &opt,
                &["sep", "separator", "sepby", "sepbyexp"],
            )
            .is_some()
            {
                // accepted formatting options
            } else {
                return Err(format!("list option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        // Support plain variables/wildcards as well as time-series operators (e.g. L.wage, l.price).
        enum ListCol {
            Plain(usize),
            Ts { label: String, vals: Vec<Cell>, fmt: String },
        }
        let mut cols: Vec<ListCol> = Vec::new();
        if varlist_str.trim().is_empty() {
            for i in 0..dataset.variables.len() {
                cols.push(ListCol::Plain(i));
            }
        } else {
            for tok in split_names(varlist_str.trim()) {
                if let Some((op_raw, base_name)) = tok.split_once('.') {
                    let bytes = op_raw.as_bytes();
                    let mut ops: Vec<(char, usize)> = Vec::new();
                    let mut pos = 0usize;
                    let mut valid_chain = !bytes.is_empty();
                    while pos < bytes.len() {
                        let ch = (bytes[pos] as char).to_ascii_lowercase();
                        if !matches!(ch, 'l' | 'f' | 'd' | 's') {
                            valid_chain = false;
                            break;
                        }
                        pos += 1;
                        let ds = pos;
                        while pos < bytes.len() && bytes[pos].is_ascii_digit() {
                            pos += 1;
                        }
                        let ord = if pos == ds {
                            1usize
                        } else if let Ok(v) = op_raw[ds..pos].parse::<usize>() {
                            v
                        } else {
                            valid_chain = false;
                            break;
                        };
                        ops.push((ch, ord));
                    }
                    if valid_chain && !ops.is_empty() && dataset.variable_index(base_name).is_some() {
                        let base_col = dataset.column_index(base_name)?;
                        let fmt = dataset.variables[base_col].format.clone();
                        let delta = self.resolve_xt_delta();
                        let pcol = self
                            .panel_var
                            .as_ref()
                            .and_then(|pv| dataset.variable_index(pv));
                        let tcol = self
                            .time_var
                            .as_ref()
                            .and_then(|tv| dataset.variable_index(tv));
                        let mut vals = vec![Cell::Missing; dataset.row_count()];
                        if let Some(tc) = tcol {
                            let all_true = vec![true; dataset.row_count()];
                            let groups: Vec<Vec<usize>> = if let Some(pc) = pcol {
                                crate::xt::build_panel_index(dataset, pc, Some(tc), &all_true)
                                    .panels
                                    .into_iter()
                                    .map(|(_, g)| g)
                                    .collect()
                            } else {
                                let mut rows: Vec<usize> = (0..dataset.row_count()).collect();
                                rows.sort_by(|&a, &b| {
                                    dataset.rows[a][tc]
                                        .as_number()
                                        .unwrap_or(f64::INFINITY)
                                        .total_cmp(
                                            &dataset.rows[b][tc].as_number().unwrap_or(f64::INFINITY),
                                        )
                                });
                                vec![rows]
                            };
                            for grp in &groups {
                                let mut by_t: Vec<(f64, usize)> = grp
                                    .iter()
                                    .filter_map(|&r| {
                                        dataset.rows[r][tc].as_number().map(|t| (t, r))
                                    })
                                    .collect();
                                by_t.sort_by(|a, b| a.0.total_cmp(&b.0));
                                let mut cur_series: Vec<Option<f64>> = by_t
                                    .iter()
                                    .map(|&(_, r)| dataset.rows[r][base_col].as_number())
                                    .collect();
                                // Apply TS operators right-to-left (e.g., `dl2.n` applies `L2`, then `D`).
                                for &(op_ch, order) in ops.iter().rev() {
                                    let prev = cur_series.clone();
                                    let step = (order as f64) * delta;
                                    let tol = 1e-6 * (1.0 + step.abs() + delta.abs());
                                    let lookup = |target: f64| -> Option<f64> {
                                        let idx = by_t.binary_search_by(|probe| {
                                            probe.0.total_cmp(&(target - tol))
                                        });
                                        let start = match idx {
                                            Ok(i) | Err(i) => i,
                                        };
                                        for (pos_i, &(tv, _)) in
                                            by_t.iter().enumerate().skip(start).take(3)
                                        {
                                            if (tv - target).abs() <= tol {
                                                return prev[pos_i];
                                            }
                                            if tv > target + tol {
                                                break;
                                            }
                                        }
                                        None
                                    };
                                    for (i, &(t_cur, _)) in by_t.iter().enumerate() {
                                        let cur_v = prev[i];
                                        cur_series[i] = match op_ch {
                                            'l' => lookup(t_cur - step),
                                            'f' => lookup(t_cur + step),
                                            's' => match (cur_v, lookup(t_cur - step)) {
                                                (Some(a), Some(b)) => Some(a - b),
                                                _ => None,
                                            },
                                            'd' => {
                                                if order == 1 {
                                                    match (cur_v, lookup(t_cur - delta)) {
                                                        (Some(a), Some(b)) => Some(a - b),
                                                        _ => None,
                                                    }
                                                } else {
                                                    let mut sum = 0.0;
                                                    let mut ok = true;
                                                    let mut binom = 1.0_f64;
                                                    for k in 0..=order {
                                                        let v_opt = if k == 0 {
                                                            cur_v
                                                        } else {
                                                            lookup(t_cur - (k as f64) * delta)
                                                        };
                                                        match v_opt {
                                                            Some(v) => {
                                                                let sign = if k % 2 == 0 {
                                                                    1.0
                                                                } else {
                                                                    -1.0
                                                                };
                                                                sum += sign * binom * v;
                                                            }
                                                            None => {
                                                                ok = false;
                                                                break;
                                                            }
                                                        }
                                                        binom = binom * ((order - k) as f64)
                                                            / ((k + 1) as f64);
                                                    }
                                                    if ok { Some(sum) } else { None }
                                                }
                                            }
                                            _ => None,
                                        };
                                    }
                                }
                                for (i, &(_, r_cur)) in by_t.iter().enumerate() {
                                    if let Some(v) = cur_series[i] {
                                        vals[r_cur] = Cell::Number(v);
                                    }
                                }
                            }
                        }
                        cols.push(ListCol::Ts {
                            label: tok,
                            vals,
                            fmt,
                        });
                        continue;
                    }
                }
                for idx in expand_varlist_columns(dataset, &tok)? {
                    cols.push(ListCol::Plain(idx));
                }
            }
        }
        let mask = self.selected_mask(dataset, &qualifiers)?;
        if quiet {
            return Ok(());
        }
        if !noobs {
            print!("{:>6} ", "");
        }
        for c in &cols {
            let name = match c {
                ListCol::Plain(i) => dataset.variables[*i].name.as_str(),
                ListCol::Ts { label, .. } => label.as_str(),
            };
            print!("{:>12} ", abbrev_name(name, abbrev));
        }
        println!();
        for (row_idx, &selected) in mask.iter().enumerate() {
            if !selected {
                continue;
            }
            if !noobs {
                print!("{:>5}. ", row_idx + 1);
            }
            for c in &cols {
                let (cell, vfmt, col_opt) = match c {
                    ListCol::Plain(col) => (
                        &dataset.rows[row_idx][*col],
                        dataset.variables[*col].format.as_str(),
                        Some(*col),
                    ),
                    ListCol::Ts { vals, fmt, .. } => (&vals[row_idx], fmt.as_str(), None),
                };
                let fmt_cell = |c: &Cell| -> String {
                    if let Cell::Number(num) = c {
                        if vfmt.ends_with('c')
                            && !vfmt.starts_with("%tc")
                            && !vfmt.starts_with("%tC")
                            && !vfmt.starts_with("%-tc")
                            && !vfmt.starts_with("%-tC")
                            && num.is_finite()
                            && num.fract() == 0.0
                            && *num >= 0.0
                        {
                            return coef_table::fmt_int_commas(num.round() as usize);
                        }
                        if vfmt == "%9.0g" && num.is_finite() {
                            return coef_table::fmt_g(*num, 9);
                        }
                        if vfmt == "%12.0g" && num.is_finite() {
                            return coef_table::fmt_g(*num, 12);
                        }
                        if (vfmt.starts_with("%td")
                            || vfmt.starts_with("%tc")
                            || vfmt.starts_with("%tC")
                            || vfmt.starts_with("%tb")
                            || vfmt.starts_with("%tm")
                            || vfmt.starts_with("%tq")
                            || vfmt.starts_with("%th")
                            || vfmt.starts_with("%tw")
                            || vfmt.starts_with("%ty")
                            || vfmt.starts_with("%-td")
                            || vfmt.starts_with("%-tc")
                            || vfmt.starts_with("%-tC")
                            || vfmt.starts_with("%-tb"))
                            && num.is_finite()
                        {
                            let s = crate::expression::format_with_stata_fmt_in_dir(*num, vfmt, Some(&self.cwd));
                            if !s.is_empty() {
                                return s;
                            }
                        }
                        if vfmt.starts_with('%') && (vfmt.ends_with('f') || vfmt.ends_with('e')) && num.is_finite() {
                            return format_cell_with_stata_fmt(c, vfmt);
                        }
                    }
                    format_cell_for_display(c)
                };
                let s = if let (false, Some(col)) = (nolabel, col_opt) {
                    let lname = dataset.variables[col].value_label.as_str();
                    if !lname.is_empty() {
                        if let Some(num) = cell.as_number() {
                            if num.fract() == 0.0 {
                                let code = num as i32;
                                dataset
                                    .value_labels
                                    .iter()
                                    .find(|sl| sl.name() == lname)
                                    .and_then(|sl| sl.entries().iter().find(|e| e.value() == code))
                                    .map(|e| e.label().to_string())
                                    .unwrap_or_else(|| fmt_cell(cell))
                            } else {
                                fmt_cell(cell)
                            }
                        } else {
                            fmt_cell(cell)
                        }
                    } else {
                        fmt_cell(cell)
                    }
                } else {
                    fmt_cell(cell)
                };
                print!("{s:>12} ");
            }
            println!();
        }
        Ok(())
    }

    pub(super) fn exec_duplicates(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (raw_sub, raw_after) = split_word(trimmed);
        let (subcmd, after_sub) = if let Some(stripped) = raw_sub.strip_suffix(',') {
            (stripped, format!(",{raw_after}"))
        } else {
            (raw_sub, raw_after.to_string())
        };
        let sub_lower = subcmd.to_ascii_lowercase();
        if sub_lower.is_empty() {
            return Err(subcommand_err("duplicates", ""));
        }
        let (main, options) = split_comma(after_sub.trim());
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);

        let mut gen_var: Option<String> = None;
        let mut force = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else {
                return Err(format!("duplicates option is not implemented: {opt}"));
            }
        }

        let (indices, mask, n_selected, counts_by_key) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                (0..dataset.variables.len()).collect()
            } else {
                let mut out = Vec::new();
                for name in &names {
                    out.push(dataset.column_index(name)?);
                }
                out
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut counts: HashMap<Vec<KeyVal>, usize> = HashMap::new();
            let mut n_sel = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                n_sel += 1;
                let key: Vec<KeyVal> = indices
                    .iter()
                    .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                    .collect();
                *counts.entry(key).or_insert(0) += 1;
            }
            (indices, mask, n_sel, counts)
        };

        match sub_lower.as_str() {
            "report" | "rep" | "r" => {
                let unique_val = counts_by_key.len();
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                r_map.insert("unique_value".to_string(), Cell::Number(unique_val as f64));
                self.r_results = r_map;
                if !quiet {
                    let mut by_copies: std::collections::BTreeMap<usize, usize> =
                        std::collections::BTreeMap::new();
                    for &c in counts_by_key.values() {
                        *by_copies.entry(c).or_insert(0) += c;
                    }
                    println!("Duplicates in terms of {}", if names.is_empty() { "all variables".to_string() } else { names.join(" ") });
                    println!("{:>10}  {:>12}  {:>10}", "Copies", "Observations", "Surplus");
                    for (copies, obs) in by_copies {
                        let surplus = obs - (obs / copies);
                        println!("{copies:>10}  {obs:>12}  {surplus:>10}");
                    }
                }
                Ok(())
            }
            "list" | "l" | "examples" | "example" | "ex" | "e" => {
                let examples_only = sub_lower.starts_with('e');
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                // Group duplicate observation indices preserving first-seen key order.
                let mut groups_map: std::collections::HashMap<Vec<KeyVal>, Vec<usize>> =
                    std::collections::HashMap::new();
                let mut key_order: Vec<Vec<KeyVal>> = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let key: Vec<KeyVal> = indices
                        .iter()
                        .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                        .collect();
                    let entry = groups_map.entry(key.clone()).or_insert_with(|| {
                        key_order.push(key);
                        Vec::new()
                    });
                    entry.push(r);
                }
                let dup_groups: Vec<Vec<usize>> = key_order
                    .into_iter()
                    .filter_map(|k| {
                        let rows = groups_map.remove(&k)?;
                        (rows.len() > 1).then_some(rows)
                    })
                    .collect();
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                self.r_results = r_map;
                if !quiet {
                    println!(
                        "Duplicates in terms of {}",
                        if names.is_empty() {
                            "all variables".to_string()
                        } else {
                            names.join(" ")
                        }
                    );
                    if dup_groups.is_empty() {
                        println!("(0 observations are duplicates)");
                    } else {
                        let display_cols: Vec<usize> = if names.is_empty() {
                            (0..dataset.variables.len()).collect()
                        } else {
                            indices.clone()
                        };
                        print!("{:>7} {:>7}", "Group", "Obs");
                        for &c in &display_cols {
                            print!(" {:>10}", dataset.variables[c].name);
                        }
                        println!();
                        for (gi, rows) in dup_groups.iter().enumerate() {
                            let group_id = gi + 1;
                            let iter_rows = if examples_only {
                                &rows[..1]
                            } else {
                                rows.as_slice()
                            };
                            for &r in iter_rows {
                                print!("{group_id:>7} {:>7}", r + 1);
                                for &c in &display_cols {
                                    print!(" {:>10}", format_cell_for_display(&dataset.rows[r][c]));
                                }
                                println!();
                            }
                        }
                    }
                }
                Ok(())
            }
            "tag" => {
                let gname = gen_var
                    .ok_or_else(|| "duplicates tag requires generate(newvar)".to_string())?;
                let values = {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mut vals = Vec::with_capacity(dataset.row_count());
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            vals.push(Cell::Missing);
                            continue;
                        }
                        let key: Vec<KeyVal> = indices
                            .iter()
                            .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                            .collect();
                        let copies = counts_by_key.get(&key).copied().unwrap_or(1);
                        vals.push(Cell::Number((copies.saturating_sub(1)) as f64));
                    }
                    vals
                };
                self.dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?
                    .add_variable(gname, VariableType::Long, values)?;
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                self.r_results = r_map;
                if !quiet {
                    println!(
                        "Duplicates in terms of {}",
                        if names.is_empty() {
                            "all variables".to_string()
                        } else {
                            names.join(" ")
                        }
                    );
                }
                Ok(())
            }
            "drop" => {
                if !names.is_empty() && !force {
                    return Err("force option required when dropping duplicates by varlist".to_string());
                }
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut seen: std::collections::HashSet<Vec<KeyVal>> =
                    std::collections::HashSet::new();
                let mut dropped = 0usize;
                let mut keep_flags = Vec::with_capacity(dataset.row_count());
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        keep_flags.push(true);
                        continue;
                    }
                    let key: Vec<KeyVal> = indices
                        .iter()
                        .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                        .collect();
                    if seen.insert(key) {
                        keep_flags.push(true);
                    } else {
                        keep_flags.push(false);
                        dropped += 1;
                    }
                }
                let mut row_i = 0usize;
                dataset.rows.retain(|_| {
                    let keep = keep_flags[row_i];
                    row_i += 1;
                    keep
                });
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                r_map.insert("N_drop".to_string(), Cell::Number(dropped as f64));
                self.r_results = r_map;
                if !quiet {
                    println!("({dropped} observations deleted)");
                }
                Ok(())
            }
            other => Err(subcommand_err("duplicates", other)),
        }
    }

    pub(super) fn exec_destring(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut force = false;
        let mut percent = false;
        let mut dpcomma = false;
        let mut use_float = false;
        let mut gen_vars: Option<Vec<String>> = None;
        let mut ignore_chars = String::new();
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if opt.eq_ignore_ascii_case("percent") {
                percent = true;
            } else if opt.eq_ignore_ascii_case("dpcomma") {
                dpcomma = true;
            } else if opt.eq_ignore_ascii_case("float") {
                use_float = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_vars = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["ignore", "i"]) {
                ignore_chars = strip_quotes(&inner).to_string();
            } else {
                return Err(format!("destring option is not implemented: {opt}"));
            }
        }
        if !replace && gen_vars.is_none() {
            return Err("destring requires either replace or generate()".to_string());
        }

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let indices: Vec<usize> = if main.trim().is_empty() {
            dataset
                .variables
                .iter()
                .enumerate()
                .filter(|(_, v)| is_string_type(v.storage_type))
                .map(|(i, _)| i)
                .collect()
        } else {
            expand_varlist_columns(dataset, main.trim())?
        };
        if let Some(ref gvars) = gen_vars {
            if gvars.len() != indices.len() {
                return Err("destring generate() count must match varlist count".to_string());
            }
        }

        let mut converted: Vec<(usize, Option<String>, Vec<Cell>)> = Vec::new();
        for (pos, &col) in indices.iter().enumerate() {
            if !is_string_type(dataset.variables[col].storage_type) {
                continue;
            }
            let mut vals = Vec::with_capacity(dataset.row_count());
            for row in &dataset.rows {
                let text = match &row[col] {
                    Cell::String(s) => s.as_str(),
                    Cell::Missing | Cell::ExtendedMissing(_) => "",
                    Cell::Number(n) => {
                        vals.push(Cell::Number(*n));
                        continue;
                    }
                };
                let mut cleaned: String = if ignore_chars.is_empty() {
                    text.trim().to_string()
                } else {
                    text.chars()
                        .filter(|c| !ignore_chars.contains(*c))
                        .collect::<String>()
                        .trim()
                        .to_string()
                };
                let mut had_pct = false;
                if percent && cleaned.contains('%') {
                    had_pct = true;
                    cleaned = cleaned.replace('%', "").trim().to_string();
                }
                if dpcomma {
                    cleaned = cleaned.replace(',', ".");
                }
                if cleaned.is_empty() || cleaned == "." {
                    vals.push(Cell::Missing);
                } else if let Some(num) = cleaned.parse::<f64>().ok().filter(|v| v.is_finite()) {
                    let final_num = if had_pct { num / 100.0 } else { num };
                    vals.push(Cell::Number(final_num));
                } else if force {
                    vals.push(Cell::Missing);
                } else {
                    return Err(format!(
                        "{}: contains nonnumeric characters ('{text}'); specify , force to convert to missing",
                        dataset.variables[col].name
                    ));
                }
            }
            let target = gen_vars.as_ref().map(|g| g[pos].clone());
            converted.push((col, target, vals));
        }

        for (col, target, vals) in converted {
            let target_type = if use_float {
                VariableType::Float
            } else {
                let mut all_int = true;
                let mut min_v = f64::INFINITY;
                let mut max_v = f64::NEG_INFINITY;
                let mut has_num = false;
                for c in &vals {
                    if let Cell::Number(x) = c {
                        has_num = true;
                        if x.fract() != 0.0 || !x.is_finite() {
                            all_int = false;
                            break;
                        }
                        if *x < min_v {
                            min_v = *x;
                        }
                        if *x > max_v {
                            max_v = *x;
                        }
                    }
                }
                if !has_num || (all_int && min_v >= -127.0 && max_v <= 100.0) {
                    VariableType::Byte
                } else if all_int && min_v >= -32767.0 && max_v <= 32740.0 {
                    VariableType::Int
                } else if all_int && min_v >= -2_147_483_647.0 && max_v <= 2_147_483_620.0 {
                    VariableType::Long
                } else {
                    VariableType::Double
                }
            };
            let src_name = dataset.variables[col].name.clone();
            let tlabel = storage_type_label(target_type);
            if let Some(new_name) = target {
                if !self.options.quiet {
                    println!("{src_name}: all characters numeric; {new_name} generated as {tlabel}");
                }
                dataset.add_variable(new_name, target_type, vals)?;
            } else {
                if !self.options.quiet {
                    println!("{src_name}: all characters numeric; replaced as {tlabel}");
                }
                dataset.variables[col].storage_type = target_type;
                dataset.variables[col].format = "%10.0g".to_string();
                for (row, val) in dataset.rows.iter_mut().zip(vals) {
                    row[col] = val;
                }
                if dataset.sort_order.contains(&(col as u32)) {
                    dataset.sort_order.clear();
                }
                dataset.sort_preserve_tags.clear();
                self.data_changed = true;
            }
        }
        Ok(())
    }

    pub(super) fn exec_tostring(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut gen_vars: Option<Vec<String>> = None;
        let mut fmt_opt: Option<String> = None;
        let mut use_display_fmt = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("force") {
                // accepted
            } else if "usedisplayformat".starts_with(&opt.to_ascii_lowercase()) && !opt.is_empty() {
                use_display_fmt = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["format", "fmt", "f"]) {
                fmt_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if matches!(
                opt.trim().to_ascii_lowercase().as_str(),
                "format()" | "fmt()" | "f()"
            ) {
                // empty format() is a no-op in Stata tostring
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_vars = Some(split_names(&inner));
            } else {
                return Err(format!("tostring option is not implemented: {opt}"));
            }
        }
        if !replace && gen_vars.is_none() {
            return Err("tostring requires either replace or generate()".to_string());
        }

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if main.trim().is_empty() {
            return Err("tostring requires a varlist".to_string());
        }
        let indices = expand_varlist_columns(dataset, main.trim())?;
        if let Some(ref gvars) = gen_vars {
            if gvars.len() != indices.len() {
                return Err("tostring generate() count must match varlist count".to_string());
            }
        }

        let mut converted: Vec<(usize, Option<String>, u16, Vec<Cell>)> = Vec::new();
        for (pos, &col) in indices.iter().enumerate() {
            let eff_fmt = fmt_opt.as_deref().unwrap_or_else(|| {
                if use_display_fmt {
                    dataset.variables[col].format.as_str()
                } else {
                    "%12.0g"
                }
            });
            let mut max_len = 1usize;
            let mut vals = Vec::with_capacity(dataset.row_count());
            for row in &dataset.rows {
                let s = match &row[col] {
                    Cell::Number(v) => crate::expression::format_with_stata_fmt_in_dir(*v, eff_fmt, Some(&self.cwd)),
                    other => format_cell_for_display(other),
                };
                max_len = max_len.max(s.len());
                vals.push(Cell::String(s));
            }
            let width = max_len.min(2045) as u16;
            let target = gen_vars.as_ref().map(|g| g[pos].clone());
            converted.push((col, target, width, vals));
        }

        for (col, target, width, vals) in converted {
            let stype = VariableType::FixedString(width);
            if let Some(new_name) = target {
                dataset.add_variable(new_name, stype, vals)?;
            } else {
                dataset.variables[col].storage_type = stype;
                dataset.variables[col].format = default_format(stype).to_string();
                dataset.variables[col].value_label.clear();
                for (row, val) in dataset.rows.iter_mut().zip(vals) {
                    row[col] = val;
                }
                if dataset.sort_order.contains(&(col as u32)) {
                    dataset.sort_order.clear();
                }
                dataset.sort_preserve_tags.clear();
                self.data_changed = true;
            }
        }
        Ok(())
    }

    pub(super) fn exec_encode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        let mut label_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["label", "lab", "l"]) {
                label_name = Some(inner);
            } else {
                return Err(format!("encode option is not implemented: {opt}"));
            }
        }
        let newvar = gen_var.ok_or_else(|| "encode requires generate(newvar)".to_string())?;
        let lbl_name = label_name.unwrap_or_else(|| newvar.clone());

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        let Some(src_name) = names.first() else {
            return Err("encode requires a string variable name".to_string());
        };

        let (pairs, vals) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(src_name)?;
            if !is_string_type(dataset.variables[col].storage_type) {
                return Err(format!("encode: '{src_name}' is not a string variable"));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut unique: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Cell::String(s) = &dataset.rows[r][col] {
                    if !s.is_empty() {
                        unique.insert(s.clone());
                    }
                }
            }
            let code_map: HashMap<String, i32> = unique
                .iter()
                .enumerate()
                .map(|(i, s)| (s.clone(), (i + 1) as i32))
                .collect();
            let pairs: Vec<(i32, String)> = unique
                .into_iter()
                .enumerate()
                .map(|(i, s)| ((i + 1) as i32, s))
                .collect();
            let mut vals = Vec::with_capacity(dataset.row_count());
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    vals.push(Cell::Missing);
                    continue;
                }
                if let Cell::String(s) = &dataset.rows[r][col] {
                    if let Some(&code) = code_map.get(s) {
                        vals.push(Cell::Number(f64::from(code)));
                    } else {
                        vals.push(Cell::Missing);
                    }
                } else {
                    vals.push(Cell::Missing);
                }
            }
            (pairs, vals)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        dataset.add_variable(newvar.clone(), VariableType::Long, vals)?;
        dataset.define_value_label(&lbl_name, &pairs, false);
        dataset.set_value_label_name(&newvar, &lbl_name)?;
        Ok(())
    }

    pub(super) fn exec_decode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else {
                return Err(format!("decode option is not implemented: {opt}"));
            }
        }
        let newvar = gen_var.ok_or_else(|| "decode requires generate(newvar)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        let Some(src_name) = names.first() else {
            return Err("decode requires a variable name".to_string());
        };

        let (width, vals) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(src_name)?;
            let lbl_name = &dataset.variables[col].value_label;
            if lbl_name.is_empty() {
                return Err(rc_err(
                    182,
                    format!("decode: '{src_name}' has no value label attached"),
                ));
            }
            let set = dataset
                .value_labels
                .iter()
                .find(|s| s.name() == lbl_name)
                .ok_or_else(|| format!("value label '{lbl_name}' not found"))?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut max_len = 1usize;
            let mut vals = Vec::with_capacity(dataset.row_count());
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    vals.push(Cell::String(String::new()));
                    continue;
                }
                let text = if let Some(num) = dataset.rows[r][col].as_number() {
                    let code = num.trunc() as i32;
                    set.entries()
                        .iter()
                        .find(|e| e.value() == code)
                        .map(|e| e.label().to_string())
                        .unwrap_or_default()
                } else {
                    String::new()
                };
                max_len = max_len.max(text.len());
                vals.push(Cell::String(text));
            }
            (max_len.min(2045) as u16, vals)
        };

        self.dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?
            .add_variable(newvar, VariableType::FixedString(width), vals)
    }

    pub(super) fn exec_recode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_vars: Option<Vec<String>> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_vars = Some(split_names(&inner));
            } else {
                return Err(format!("recode option is not implemented: {opt}"));
            }
        }

        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let (var_names, rules) = parse_recode_spec(&spec_str)?;
        if var_names.is_empty() || rules.is_empty() {
            return Err("recode requires varlist and at least one (rule)".to_string());
        }

        let (indices, recoded_cols) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices = expand_varlist_columns(dataset, &var_names.join(" "))?;
            if let Some(ref gvars) = gen_vars {
                if gvars.len() != indices.len() {
                    return Err("recode generate() count must match varlist count".to_string());
                }
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut out_cols = Vec::with_capacity(indices.len());
            for &col in &indices {
                let mut vals = Vec::with_capacity(dataset.row_count());
                for (r, &sel) in mask.iter().enumerate() {
                    let orig = &dataset.rows[r][col];
                    if !sel {
                        vals.push(orig.clone());
                        continue;
                    }
                    vals.push(apply_recode_rules(orig, &rules));
                }
                out_cols.push(vals);
            }
            (indices, out_cols)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (pos, (&col, vals)) in indices.iter().zip(recoded_cols).enumerate() {
            let diffs = dataset
                .rows
                .iter()
                .zip(&vals)
                .filter(|(row, nv)| match (&row[col], *nv) {
                    (Cell::Number(a), Cell::Number(b)) => a != b,
                    (Cell::Missing, Cell::Missing) => false,
                    (Cell::ExtendedMissing(a), Cell::ExtendedMissing(b)) => a != b,
                    (Cell::String(a), Cell::String(b)) => a != b,
                    _ => true,
                })
                .count();
            let src_name = dataset.variables[col].name.clone();
            if let Some(ref gvars) = gen_vars {
                let gname = gvars[pos].clone();
                if !self.options.quiet {
                    let noun = if diffs == 1 { "difference" } else { "differences" };
                    println!(
                        "({} {noun} between {src_name} and {gname})",
                        coef_table::fmt_int_commas(diffs)
                    );
                }
                dataset.add_variable(gname, VariableType::Double, vals)?;
            } else {
                if !self.options.quiet {
                    let noun = if diffs == 1 { "change" } else { "changes" };
                    println!(
                        "({src_name}: {} {noun} made)",
                        coef_table::fmt_int_commas(diffs)
                    );
                }
                for (row, val) in dataset.rows.iter_mut().zip(vals) {
                    row[col] = val;
                }
                if diffs > 0 {
                    if dataset.sort_order.contains(&(col as u32)) {
                        dataset.sort_order.clear();
                    }
                    dataset.sort_preserve_tags.clear();
                    self.data_changed = true;
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_reshape(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        let sub_lower = subcmd.to_ascii_lowercase();
        if sub_lower.is_empty() {
            return Err(subcommand_err("reshape", ""));
        }
        let (main, options) = split_comma(after_sub.trim());
        let stubs = split_names(main.trim());
        if stubs.is_empty() {
            return Err("reshape requires at least one stub variable name".to_string());
        }

        let mut i_vars: Vec<String> = Vec::new();
        let mut j_var: Option<String> = None;
        let mut j_string = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("string") {
                j_string = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                i_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["j"]) {
                let parts = split_names(&inner);
                j_var = parts.first().cloned();
            } else {
                return Err(format!("reshape option is not implemented: {opt}"));
            }
        }
        if i_vars.is_empty() {
            return Err("reshape requires i(varlist)".to_string());
        }
        let j_name = j_var.unwrap_or_else(|| "_j".to_string());

        match sub_lower.as_str() {
            "wide" => self.exec_reshape_wide(&stubs, &i_vars, &j_name),
            "long" => self.exec_reshape_long(&stubs, &i_vars, &j_name, j_string, quiet),
            other => Err(subcommand_err("reshape", other)),
        }
    }

    pub(super) fn exec_reshape_wide(
        &mut self,
        stubs: &[String],
        i_vars: &[String],
        j_name: &str,
    ) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut i_cols = Vec::with_capacity(i_vars.len());
        for name in i_vars {
            i_cols.push(dataset.column_index(name)?);
        }
        let j_col = dataset.column_index(j_name)?;
        let mut stub_cols = Vec::with_capacity(stubs.len());
        for s in stubs {
            stub_cols.push(dataset.column_index(s)?);
        }

        // Unmentioned columns must be constant within i.
        let const_cols: Vec<usize> = (0..dataset.variables.len())
            .filter(|c| !i_cols.contains(c) && *c != j_col && !stub_cols.contains(c))
            .collect();

        // Collect sorted unique j values and sorted unique i groups.
        let mut j_vals: Vec<(KeyVal, Cell, String)> = Vec::new();
        let mut seen_j: HashMap<KeyVal, usize> = HashMap::new();
        for row in &dataset.rows {
            let cell = &row[j_col];
            if cell.is_missing() {
                return Err(format!("reshape wide: j variable '{j_name}' contains missing values"));
            }
            let kv = KeyVal::from_cell(cell);
            if !seen_j.contains_key(&kv) {
                let suffix = format_cell_for_display(cell);
                seen_j.insert(kv.clone(), j_vals.len());
                j_vals.push((kv, cell.clone(), suffix));
            }
        }
        j_vals.sort_by(|a, b| compare_cells(&a.1, &b.1));
        let j_pos_map: HashMap<KeyVal, usize> = j_vals
            .iter()
            .enumerate()
            .map(|(pos, (kv, _, _))| (kv.clone(), pos))
            .collect();

        let mut row_indices: Vec<usize> = (0..dataset.row_count()).collect();
        row_indices.sort_by(|&a, &b| {
            for &c in &i_cols {
                let ord = compare_cells(&dataset.rows[a][c], &dataset.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            std::cmp::Ordering::Equal
        });

        let mut i_groups: Vec<Vec<usize>> = Vec::new();
        let mut i_map: HashMap<Vec<KeyVal>, usize> = HashMap::new();
        for r in row_indices {
            let ikey: Vec<KeyVal> = i_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                .collect();
            if let Some(&gidx) = i_map.get(&ikey) {
                i_groups[gidx].push(r);
            } else {
                let gidx = i_groups.len();
                i_map.insert(ikey, gidx);
                i_groups.push(vec![r]);
            }
        }

        // Output columns: i_vars, then for each j_val each stub, then const_cols.
        let mut new_variables: Vec<VariableMeta> = Vec::new();
        for &c in &i_cols {
            new_variables.push(dataset.variables[c].clone());
        }
        for (_, _, suffix) in &j_vals {
            for (s_idx, &scol) in stub_cols.iter().enumerate() {
                let mut meta = dataset.variables[scol].clone();
                meta.name = format!("{}{}", stubs[s_idx], suffix);
                new_variables.push(meta);
            }
        }
        for &c in &const_cols {
            new_variables.push(dataset.variables[c].clone());
        }

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(i_groups.len());
        for group in &i_groups {
            let first_row = group[0];
            // Check constant-within-i for unmentioned variables.
            for &ccol in &const_cols {
                let expected_kv = KeyVal::from_cell(&dataset.rows[first_row][ccol]);
                for &r in &group[1..] {
                    if KeyVal::from_cell(&dataset.rows[r][ccol]) != expected_kv {
                        return Err(rc_err(
                            9,
                            format!(
                                "variable {} not constant within {}",
                                dataset.variables[ccol].name,
                                i_vars.join(" ")
                            ),
                        ));
                    }
                }
            }

            let mut out_row: Vec<Cell> = Vec::with_capacity(new_variables.len());
            for &c in &i_cols {
                out_row.push(dataset.rows[first_row][c].clone());
            }
            let stub_start = out_row.len();
            for _ in 0..j_vals.len() {
                for &scol in &stub_cols {
                    out_row.push(default_missing_cell(dataset.variables[scol].storage_type));
                }
            }

            let mut seen_j_in_group: std::collections::HashSet<usize> =
                std::collections::HashSet::new();
            for &r in group {
                let jkv = KeyVal::from_cell(&dataset.rows[r][j_col]);
                let jpos = j_pos_map[&jkv];
                if !seen_j_in_group.insert(jpos) {
                    return Err(rc_err(
                        9,
                        format!(
                            "values of variable {j_name} not unique within {}",
                            i_vars.join(" ")
                        ),
                    ));
                }
                for (s_idx, &scol) in stub_cols.iter().enumerate() {
                    out_row[stub_start + jpos * stub_cols.len() + s_idx] =
                        dataset.rows[r][scol].clone();
                }
            }

            for &c in &const_cols {
                out_row.push(dataset.rows[first_row][c].clone());
            }
            new_rows.push(out_row);
        }

        let old_obs = dataset.row_count();
        let old_vars = dataset.variables.len();
        let new_obs = new_rows.len();
        let new_vars = new_variables.len();
        let n_j = j_vals.len();
        let j_vals_str: Vec<String> = j_vals.iter().map(|(_, _, s)| s.clone()).collect();
        let sort_order: Vec<u32> = (0..i_cols.len()).map(|idx| idx as u32).collect();
        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: dataset.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order,
            sort_preserve_tags: Vec::new(),
        });
        self.data_changed = true;
        if !self.options.quiet {
            println!("(j = {})", j_vals_str.join(" "));
            println!("Data                               Long   ->   Wide");
            println!("{}", "-".repeat(60));
            println!("Number of observations       {old_obs:>10}   ->   {new_obs:<10}");
            println!("Number of variables          {old_vars:>10}   ->   {new_vars:<10}");
            println!("j variable ({n_j} values)       {j_name:<12} ->   (dropped)");
            println!("xij variables:");
            for stub in stubs {
                let wide_names: Vec<String> =
                    j_vals_str.iter().map(|s| format!("{stub}{s}")).collect();
                println!("                  {stub:<12} ->   {}", wide_names.join(" "));
            }
            println!("{}", "-".repeat(60));
        }
        Ok(())
    }

    pub(super) fn exec_reshape_long(
        &mut self,
        stubs: &[String],
        i_vars: &[String],
        j_name: &str,
        j_string: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut i_cols = Vec::with_capacity(i_vars.len());
        for name in i_vars {
            i_cols.push(dataset.column_index(name)?);
        }

        // Check i uniqueness in wide form.
        let mut seen_i: std::collections::HashSet<Vec<KeyVal>> = std::collections::HashSet::new();
        for row in &dataset.rows {
            let ikey: Vec<KeyVal> = i_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&row[c]))
                .collect();
            if !seen_i.insert(ikey) {
                return Err(rc_err(
                    9,
                    format!(
                        "variable {} does not uniquely identify the observations",
                        i_vars.join(" ")
                    ),
                ));
            }
        }

        // Find matching stub columns and collect unique j suffixes.
        let mut matched_cols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut stub_j_col: HashMap<(usize, String), usize> = HashMap::new();
        let mut j_suffixes: Vec<(String, Cell)> = Vec::new();
        let mut seen_suffix: std::collections::HashSet<String> = std::collections::HashSet::new();

        for (col_idx, var) in dataset.variables.iter().enumerate() {
            if i_cols.contains(&col_idx) {
                continue;
            }
            for (s_idx, stub) in stubs.iter().enumerate() {
                if var.name.len() > stub.len()
                    && var
                        .name
                        .get(..stub.len())
                        .is_some_and(|head| head.eq_ignore_ascii_case(stub))
                {
                    let suffix = &var.name[stub.len()..];
                    let j_cell = if j_string {
                        Cell::String(suffix.to_string())
                    } else if let Ok(num) = suffix.parse::<f64>() {
                        Cell::Number(num)
                    } else {
                        continue;
                    };
                    matched_cols.insert(col_idx);
                    stub_j_col.insert((s_idx, suffix.to_string()), col_idx);
                    if seen_suffix.insert(suffix.to_string()) {
                        j_suffixes.push((suffix.to_string(), j_cell));
                    }
                    break;
                }
            }
        }

        if j_suffixes.is_empty() {
            return Err("reshape long: no variables matched the specified stub(s)".to_string());
        }
        j_suffixes.sort_by(|a, b| compare_cells(&a.1, &b.1));

        let const_cols: Vec<usize> = (0..dataset.variables.len())
            .filter(|c| !i_cols.contains(c) && !matched_cols.contains(c))
            .collect();

        // Determine j storage type.
        let j_type = if j_string {
            let max_w = j_suffixes
                .iter()
                .map(|(s, _)| s.len())
                .max()
                .unwrap_or(1)
                .max(1) as u16;
            VariableType::FixedString(max_w)
        } else {
            VariableType::Double
        };

        // Determine each stub's output storage type.
        let mut stub_types: Vec<VariableType> = Vec::with_capacity(stubs.len());
        for s_idx in 0..stubs.len() {
            let mut stype: Option<VariableType> = None;
            for (suffix, _) in &j_suffixes {
                if let Some(&col) = stub_j_col.get(&(s_idx, suffix.clone())) {
                    let t = dataset.variables[col].storage_type;
                    stype = Some(match stype {
                        None => t,
                        Some(prev) => promote_storage_type(prev, t, true)?,
                    });
                }
            }
            stub_types.push(stype.unwrap_or(VariableType::Double));
        }

        // Output columns: i_vars, j_var, const_cols, stubs.
        let mut new_variables: Vec<VariableMeta> = Vec::new();
        for &c in &i_cols {
            new_variables.push(dataset.variables[c].clone());
        }
        new_variables.push(VariableMeta {
            name: j_name.to_string(),
            storage_type: j_type,
            format: default_format(j_type).to_string(),
            label: String::new(),
            value_label: String::new(),
        });
        for (s_idx, stub) in stubs.iter().enumerate() {
            let st = stub_types[s_idx];
            new_variables.push(VariableMeta {
                name: stub.clone(),
                storage_type: st,
                format: default_format(st).to_string(),
                label: String::new(),
                value_label: String::new(),
            });
        }
        for &c in &const_cols {
            new_variables.push(dataset.variables[c].clone());
        }

        let mut row_indices: Vec<usize> = (0..dataset.row_count()).collect();
        row_indices.sort_by(|&a, &b| {
            for &c in &i_cols {
                let ord = compare_cells(&dataset.rows[a][c], &dataset.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            std::cmp::Ordering::Equal
        });

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(row_indices.len() * j_suffixes.len());
        for r in row_indices {
            for (suffix, j_cell) in &j_suffixes {
                let mut out_row = Vec::with_capacity(new_variables.len());
                for &c in &i_cols {
                    out_row.push(dataset.rows[r][c].clone());
                }
                out_row.push(j_cell.clone());
                for (s_idx, &st) in stub_types.iter().enumerate() {
                    if let Some(&col) = stub_j_col.get(&(s_idx, suffix.clone())) {
                        out_row.push(dataset.rows[r][col].clone());
                    } else {
                        out_row.push(default_missing_cell(st));
                    }
                }
                for &c in &const_cols {
                    out_row.push(dataset.rows[r][c].clone());
                }
                new_rows.push(out_row);
            }
        }

        let old_obs = dataset.row_count();
        let old_vars = dataset.variables.len();
        let new_obs = new_rows.len();
        let new_vars = new_variables.len();
        let n_j = j_suffixes.len();
        let j_vals_str: Vec<String> = j_suffixes.iter().map(|(s, _)| s.clone()).collect();
        let _xij_names: Vec<String> = stubs
            .iter()
            .enumerate()
            .flat_map(|(s_idx, stub)| {
                j_suffixes
                    .iter()
                    .filter(|&(suf, _)| stub_j_col.contains_key(&(s_idx, suf.clone()))).map(|(suf, _)| format!("{stub}{suf}"))
                    .collect::<Vec<_>>()
            })
            .collect();
        let sort_order: Vec<u32> = (0..=i_cols.len()).map(|idx| idx as u32).collect();
        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: dataset.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order,
            sort_preserve_tags: Vec::new(),
        });
        if !quiet {
            println!("(j = {})", j_vals_str.join(" "));
            println!("Data                               Wide   ->   Long");
            println!("{}", "-".repeat(60));
            println!("Number of observations       {old_obs:>10}   ->   {new_obs:<10}");
            println!("Number of variables          {old_vars:>10}   ->   {new_vars:<10}");
            println!("j variable ({n_j} values)                    ->   {j_name}");
            println!("xij variables:");
            for (s_idx, stub) in stubs.iter().enumerate() {
                let snames: Vec<String> = j_suffixes
                    .iter()
                    .filter(|&(suf, _)| stub_j_col
                            .contains_key(&(s_idx, suf.clone()))).map(|(suf, _)| format!("{stub}{suf}"))
                    .collect();
                println!("                  {}   ->   {stub}", snames.join(" "));
            }
            println!("{}", "-".repeat(60));
        }
        self.data_changed = true;
        Ok(())
    }

    /// Stata `[D] xpose`: transposes the dataset in memory (`xpose, clear [format varname promote]`).
    pub(super) fn exec_stack(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let mut into_vars: Vec<String> = Vec::new();
        let mut clear = false;
        let mut wide = false;
        let mut group_opt: Option<usize> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                clear = true;
            } else if low == "wide" {
                wide = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["into"]) {
                into_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["group", "g"]) {
                group_opt = inner.trim().parse::<usize>().ok();
            }
        }
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        if !clear {
            return Err(rc_err(4, "no; data in memory would be lost"));
        }
        let mask = self.selected_mask(ds, &qualifiers)?;
        // Expand varlist without deduplicating: `stack` allows repeating variables across groups
        // (e.g. `stack id y1 x1 zero one id y2 zero x2 two, into(id y z1 z2 model) clear`).
        let mut src_cols = Vec::new();
        for name in split_names(&var_str) {
            if name == "_all" || name == "*" {
                src_cols.extend(0..ds.variables.len());
            } else if let Some((start_name, end_name)) = name.split_once('-') {
                if !start_name.is_empty() && !end_name.is_empty() && !end_name.contains('-') {
                    let start_idx = ds.column_index(start_name)?;
                    let end_idx = ds.column_index(end_name)?;
                    if start_idx > end_idx {
                        return Err(format!("variables out of order in varlist range: {name}"));
                    }
                    src_cols.extend(start_idx..=end_idx);
                } else {
                    src_cols.push(ds.column_index(&name)?);
                }
            } else if name.contains('*') || name.contains('?') {
                for (index, variable) in ds.variables.iter().enumerate() {
                    if wildcard_match(&name, &variable.name) {
                        src_cols.push(index);
                    }
                }
            } else {
                src_cols.push(ds.column_index(&name)?);
            }
        }
        if src_cols.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        let k = if let Some(g) = group_opt {
            g.max(1)
        } else if !into_vars.is_empty() {
            into_vars.len()
        } else {
            return Err(rc_err(198, "stack requires group(#) or into(newvarlist)"));
        };
        if src_cols.len() % k != 0 {
            return Err(rc_err(198, "number of variables must be a multiple of groups"));
        }
        let n_groups = src_cols.len() / k;
        let out_names: Vec<String> = if !into_vars.is_empty() {
            if into_vars.len() != k {
                return Err(rc_err(198, "into() length does not match number of stacked columns"));
            }
            into_vars
        } else {
            src_cols[..k].iter().map(|&c| ds.variables[c].name.clone()).collect()
        };
        let mut new_vars = vec![VariableMeta {
            name: "_stack".to_string(),
            storage_type: VariableType::Int,
            format: "%8.0g".to_string(),
            value_label: String::new(),
            label: String::new(),
        }];
        for (j, nm) in out_names.iter().enumerate() {
            let src_meta = &ds.variables[src_cols[j]];
            new_vars.push(VariableMeta {
                name: nm.clone(),
                storage_type: src_meta.storage_type,
                format: src_meta.format.clone(),
                value_label: src_meta.value_label.clone(),
                label: src_meta.label.clone(),
            });
        }
        let mut wide_cols: Vec<usize> = Vec::new();
        if wide {
            for &col in &src_cols {
                let col_name = &ds.variables[col].name;
                if !out_names.iter().any(|nm| nm == col_name) && !wide_cols.contains(&col) {
                    wide_cols.push(col);
                    new_vars.push(ds.variables[col].clone());
                }
            }
        }
        let mut new_rows = Vec::new();
        for g in 0..n_groups {
            let group_slice = &src_cols[g * k..(g + 1) * k];
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                let mut nr = Vec::with_capacity(1 + k + wide_cols.len());
                nr.push(Cell::Number((g + 1) as f64));
                for &col in group_slice {
                    nr.push(row[col].clone());
                }
                for &col in &wide_cols {
                    if group_slice.contains(&col) {
                        nr.push(row[col].clone());
                    } else {
                        nr.push(default_missing_cell(ds.variables[col].storage_type));
                    }
                }
                new_rows.push(nr);
            }
        }
        self.dataset = Some(Dataset {
            release: ds.release,
            byte_order: ds.byte_order,
            dataset_label: ds.dataset_label.clone(),
            timestamp: ds.timestamp,
            variables: new_vars,
            rows: new_rows,
            value_labels: ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        Ok(())
    }

    pub(super) fn exec_xpose(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        if !main.trim().is_empty() {
            return Err("xpose does not accept a varlist".to_string());
        }
        let mut clear = false;
        let mut add_varname = false;
        let mut promote = false;
        let mut preserve_fmt = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "clear" => clear = true,
                "varname" | "var" | "varn" | "varna" | "varnam" => add_varname = true,
                "promote" | "prom" | "promo" | "promot" => promote = true,
                "format" | "fmt" | "form" | "forma" => preserve_fmt = true,
                _ => return Err(format!("xpose option is not implemented: {opt}")),
            }
        }
        if !clear {
            return Err(crate::errors::rc_err(
                198,
                "xpose requires the clear option".to_string(),
            ));
        }
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let aliases: Vec<String> = dataset
            .variables
            .iter()
            .filter(|v| {
                dataset.characteristics.iter().any(|c| {
                    matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(vn)
                            if vn == &v.name
                    ) && c.name() == "_fralias_frame"
                })
            })
            .map(|v| v.name.clone())
            .collect();
        if !aliases.is_empty() {
            let joined = aliases.join(" and ");
            return Err(rc_err(
                109,
                format!(
                    "alias variables not allowed\n    Alias variables detected: {joined}.\n    You could use command frunalias to recast these variables to avoid this error message."
                ),
            ));
        }
        let n_obs = dataset.row_count();
        let n_vars = dataset.variables.len();

        let storage_type = if promote
            || dataset
                .variables
                .iter()
                .any(|v| matches!(v.storage_type, VariableType::Double | VariableType::Long))
        {
            VariableType::Double
        } else {
            VariableType::Float
        };
        let display_fmt = if preserve_fmt {
            dataset
                .variables
                .iter()
                .find(|v| {
                    !matches!(
                        v.storage_type,
                        VariableType::FixedString(_) | VariableType::LongString
                    ) && !v.format.is_empty()
                })
                .map(|v| v.format.clone())
                .unwrap_or_else(|| "%9.0g".to_string())
        } else {
            "%9.0g".to_string()
        };

        let varname_col = dataset
            .variables
            .iter()
            .position(|v| v.name == "_varname" && is_string_type(v.storage_type));
        let custom_names: Option<Vec<String>> = varname_col.map(|vc| {
            (0..n_obs)
                .map(|r| match &dataset.rows[r][vc] {
                    Cell::String(s) if !s.trim().is_empty() => s.trim().to_string(),
                    _ => format!("v{}", r + 1),
                })
                .collect()
        });
        let kept_var_indices: Vec<usize> = (0..n_vars)
            .filter(|&i| Some(i) != varname_col)
            .collect();

        let mut new_variables = Vec::with_capacity(n_obs + usize::from(add_varname));
        let mut seen_names = std::collections::HashSet::with_capacity(n_obs + 1);
        if add_varname {
            seen_names.insert("_varname".to_string());
        }
        for i in 1..=n_obs {
            let vname = custom_names
                .as_ref()
                .map(|ns| ns[i - 1].clone())
                .unwrap_or_else(|| format!("v{i}"));
            let mut chars = vname.chars();
            let valid_ident = vname.len() <= 32
                && chars
                    .next()
                    .is_some_and(|f| f.is_ascii_alphabetic() || f == '_')
                && chars.all(|c| c.is_ascii_alphanumeric() || c == '_');
            if !valid_ident {
                return Err(rc_err(
                    198,
                    format!("{vname} invalid variable name in _varname"),
                ));
            }
            if !seen_names.insert(vname.clone()) {
                return Err(rc_err(110, format!("variable {vname} already defined")));
            }
            new_variables.push(VariableMeta {
                name: vname,
                storage_type,
                format: display_fmt.clone(),
                label: String::new(),
                value_label: String::new(),
            });
        }
        if add_varname {
            let max_len = kept_var_indices
                .iter()
                .map(|&i| dataset.variables[i].name.len())
                .max()
                .unwrap_or(1)
                .clamp(1, 2045);
            new_variables.push(VariableMeta {
                name: "_varname".to_string(),
                storage_type: VariableType::FixedString(max_len as u16),
                format: format!("%{max_len}s"),
                label: String::new(),
                value_label: String::new(),
            });
        }

        let mut new_rows = Vec::with_capacity(kept_var_indices.len());
        for v_idx in kept_var_indices {
            let var = &dataset.variables[v_idx];
            let mut row = Vec::with_capacity(new_variables.len());
            for obs_idx in 0..n_obs {
                let cell = match &dataset.rows[obs_idx][v_idx] {
                    Cell::Number(x) => Cell::Number(*x),
                    Cell::ExtendedMissing(c) => Cell::ExtendedMissing(*c),
                    Cell::Missing | Cell::String(_) => Cell::Missing,
                };
                row.push(cell);
            }
            if add_varname {
                row.push(Cell::String(var.name.clone()));
            }
            new_rows.push(row);
        }

        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        });
        Ok(())
    }

    pub(super) fn exec_clonevar(&mut self, rest: &str) -> Result<(), String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        let eq = main
            .find('=')
            .ok_or_else(|| "clonevar requires 'newvar = varname'".to_string())?;
        let newvar = main[..eq].trim().to_string();
        let src_name = main[eq + 1..].trim();
        if newvar.is_empty() || src_name.is_empty() {
            return Err("clonevar requires 'newvar = varname'".to_string());
        }
        let (meta, values, miss_count) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if dataset.variable_index(&newvar).is_some() {
                return Err(format!("variable '{newvar}' already defined"));
            }
            let src_col = dataset.column_index(src_name)?;
            let mut meta = dataset.variables[src_col].clone();
            meta.name = newvar.clone();
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut vals = Vec::with_capacity(dataset.row_count());
            let mut miss_count = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    vals.push(dataset.rows[r][src_col].clone());
                } else {
                    vals.push(default_missing_cell(meta.storage_type));
                    miss_count += 1;
                }
            }
            (meta, vals, miss_count)
        };
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        dataset.variables.push(meta);
        for (row, val) in dataset.rows.iter_mut().zip(values) {
            row.push(val);
        }
        if miss_count > 0 && !self.options.quiet {
            let noun = if miss_count == 1 {
                "missing value"
            } else {
                "missing values"
            };
            println!("({miss_count} {noun} generated)");
        }
        Ok(())
    }

    pub(super) fn exec_isid(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut do_sort = false;
        let mut missok = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("sort") {
                do_sort = true;
            } else if opt.eq_ignore_ascii_case("missok") {
                missok = true;
            } else {
                return Err(format!("isid option is not implemented: {opt}"));
            }
        }
        let names = split_names(main.trim());
        if names.is_empty() {
            return Err("isid requires at least one variable name".to_string());
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut cols = Vec::with_capacity(names.len());
        for name in &names {
            cols.push(dataset.column_index(name)?);
        }
        let mut seen: std::collections::HashSet<Vec<KeyVal>> = std::collections::HashSet::new();
        for row in &dataset.rows {
            if !missok && cols.iter().any(|&c| row[c].is_missing()) {
                return Err(format!(
                    "variable(s) {} should never be missing",
                    names.join(" ")
                ));
            }
            let key: Vec<KeyVal> = cols.iter().map(|&c| KeyVal::from_cell(&row[c])).collect();
            if !seen.insert(key) {
                let msg = if names.len() == 1 {
                    format!(
                        "variable {} does not uniquely identify the observations",
                        names[0]
                    )
                } else {
                    format!(
                        "variables {} do not uniquely identify the observations",
                        names.join(" ")
                    )
                };
                return Err(rc_err(459, msg));
            }
        }
        if do_sort {
            let keys: Vec<(usize, bool)> = cols.into_iter().map(|c| (c, true)).collect();
            dataset.sort_rows(&keys);
        }
        Ok(())
    }

    pub(super) fn exec_levelsof(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut local_name: Option<String> = None;
        let mut matrow_name: Option<String> = None;
        let mut include_missing = false;
        let mut separate = " ".to_string();
        let mut clean = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["local", "loc", "l"]) {
                local_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["matrow", "matr"]) {
                matrow_name = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["separate", "sep", "s"]) {
                separate = strip_quotes(&inner).to_string();
            } else if !opt.is_empty() && "missing".starts_with(&opt.to_ascii_lowercase()) {
                include_missing = true;
            } else if opt.eq_ignore_ascii_case("clean") {
                clean = true;
            } else {
                return Err(format!("levelsof option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let var_name = var_str.trim();
        if var_name.is_empty() {
            return Err("levelsof requires a variable name".to_string());
        }
        let (levels_str, n_levels, n_obs, numeric_vals) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(var_name)?;
            let is_str = is_string_type(dataset.variables[col].storage_type);
            if matrow_name.is_some() && is_str {
                return Err(rc_err(109, "levelsof: matrow() not allowed with string variable"));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut distinct: Vec<Cell> = Vec::new();
            let mut n_obs = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let cell = &dataset.rows[r][col];
                let is_miss = cell.is_missing() || matches!(cell, Cell::String(s) if s.is_empty());
                if is_miss && !include_missing {
                    continue;
                }
                n_obs += 1;
                if !distinct
                    .iter()
                    .any(|c| compare_cells(c, cell) == std::cmp::Ordering::Equal)
                {
                    distinct.push(cell.clone());
                }
            }
            distinct.sort_by(compare_cells);
            let formatted: Vec<String> = distinct
                .iter()
                .map(|c| {
                    let s = format_cell_for_display(c);
                    if is_str && !clean {
                        format!("`\"{s}\"'")
                    } else {
                        s
                    }
                })
                .collect();
            let numeric_vals: Vec<f64> = if !is_str {
                distinct
                    .iter()
                    .map(|c| c.as_number().unwrap_or(f64::NAN))
                    .collect()
            } else {
                Vec::new()
            };
            let n_levels = formatted.len();
            (formatted.join(&separate), n_levels, n_obs, numeric_vals)
        };
        if let Some(mname) = matrow_name {
            if !numeric_vals.is_empty() {
                let n = numeric_vals.len();
                let mut m = StataMatrix::new(n, 1, numeric_vals);
                m.col_names = vec![var_name.to_string()];
                self.matrices.insert(mname, m);
            }
        }
        self.r_results.clear();
        self.r_results
            .insert("levels".to_string(), Cell::String(levels_str.clone()));
        self.r_results
            .insert("r".to_string(), Cell::Number(n_levels as f64));
        self.r_results
            .insert("N".to_string(), Cell::Number(n_obs as f64));
        if let Some(loc) = local_name {
            self.locals.insert(loc, levels_str.clone());
        }
        if !quiet {
            println!("{levels_str}");
        }
        Ok(())
    }

    pub(super) fn exec_xtset(&mut self, rest: &str, quiet: bool, is_xtset: bool) -> Result<(), String> {
        self.exec_xtset_v2(rest, quiet, is_xtset)
    }

    #[allow(dead_code)]
    fn exec_xtset_legacy_unused(&mut self, rest: &str, quiet: bool, is_xtset: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let clear_opt = split_option_tokens(options)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("clear"));
        if clear_opt {
            self.panel_var = None;
            self.time_var = None;
            if let Some(ds) = self.dataset.as_mut() {
                ds.characteristics.retain(|c| {
                    !(matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                    ) && matches!(c.name(), "_TSpanel" | "_TStvar" | "_TSdelta"))
                });
            }
            return Ok(());
        }
        let names = split_names(main.trim());
        if names.is_empty() {
            let panel_name = self.panel_var.clone().or_else(|| {
                self.dataset.as_ref().and_then(|ds| {
                    ds.characteristics
                        .iter()
                        .find(|c| {
                            matches!(
                                c.target(),
                                dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                            ) && c.name() == "_TSpanel"
                        })
                        .map(|c| c.value().trim().to_string())
                        .filter(|s| !s.is_empty())
                })
            });
            let time_name = self.time_var.clone().or_else(|| {
                self.dataset.as_ref().and_then(|ds| {
                    ds.characteristics
                        .iter()
                        .find(|c| {
                            matches!(
                                c.target(),
                                dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                            ) && c.name() == "_TStvar"
                        })
                        .map(|c| c.value().trim().to_string())
                        .filter(|s| !s.is_empty())
                })
            });
            if is_xtset && panel_name.is_none() {
                return Err(crate::errors::rc_err(459, "panel variable not set"));
            }
            if !is_xtset && time_name.is_none() {
                return Err(crate::errors::rc_err(459, "time variable not set"));
            }
            self.r_results.clear();
            if let Some(ref pv) = panel_name {
                self.r_results
                    .insert("panelvar".to_string(), Cell::String(pv.clone()));
            }
            let mut disp_bal: Option<String> = None;
            let mut disp_tmin: Option<f64> = None;
            let mut disp_tmax: Option<f64> = None;
            if let Some(ref tv) = time_name {
                self.r_results
                    .insert("timevar".to_string(), Cell::String(tv.clone()));
                self.r_results
                    .insert("tdelta".to_string(), Cell::Number(super::fin_cmds::get_ts_delta(self)));
                if let Some(ds) = &self.dataset {
                    if let Ok(tcol) = ds.column_index(tv) {
                        let unit1 = stata_time_unit_from_fmt(&ds.variables[tcol].format);
                        self.r_results
                            .insert("unit1".to_string(), Cell::String(unit1.to_string()));
                        let mut tmin = f64::INFINITY;
                        let mut tmax = f64::NEG_INFINITY;
                        for row in &ds.rows {
                            if let Some(v) = row[tcol].as_number() {
                                if v < tmin {
                                    tmin = v;
                                }
                                if v > tmax {
                                    tmax = v;
                                }
                            }
                        }
                        if tmin.is_finite() {
                            self.r_results.insert("tmin".to_string(), Cell::Number(tmin));
                            self.r_results.insert("tmax".to_string(), Cell::Number(tmax));
                            disp_tmin = Some(tmin);
                            disp_tmax = Some(tmax);
                        }
                        if let Some(ref pv) = panel_name {
                            if let Ok(pcol) = ds.column_index(pv) {
                                let (bal, imin, imax) = compute_panel_balance(ds, pcol, tcol);
                                self.r_results
                                    .insert("balanced".to_string(), Cell::String(bal.to_string()));
                                disp_bal = Some(bal.to_string());
                                if imin.is_finite() {
                                    self.r_results.insert("imin".to_string(), Cell::Number(imin));
                                    self.r_results.insert("imax".to_string(), Cell::Number(imax));
                                }
                            }
                        }
                    }
                }
            }
            if !quiet {
                match (&panel_name, &time_name) {
                    (Some(pv), Some(tv)) => {
                        if let Some(bal) = &disp_bal {
                            println!("Panel variable: {pv} ({bal})");
                        } else {
                            println!("Panel variable: {pv}");
                        }
                        if let (Some(lo), Some(hi)) = (disp_tmin, disp_tmax) {
                            println!("Time variable: {tv}, {} to {}", coef_table::fmt_g(lo, 9), coef_table::fmt_g(hi, 9));
                        } else {
                            println!("Time variable: {tv}");
                        }
                    }
                    (Some(pv), None) => println!("Panel variable: {pv}"),
                    (None, Some(tv)) => println!("Time variable: {tv}"),
                    (None, None) => {}
                }
            }
            return Ok(());
        }
        let mut tdelta_val = 1.0f64;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["delta"]) {
                if let Ok(d) = inner.trim().parse::<f64>() {
                    if d > 0.0 && d.is_finite() {
                        tdelta_val = d;
                    }
                }
            }
        }
        let (panel_name, time_name, time_unit1, tmin, tmax, panel_balance) = {
            let dataset = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            let (pcol, tcol) = if names.len() == 1 {
                if is_xtset {
                    (Some(dataset.column_index(&names[0])?), None)
                } else {
                    (None, Some(dataset.column_index(&names[0])?))
                }
            } else {
                (
                    Some(dataset.column_index(&names[0])?),
                    Some(dataset.column_index(&names[1])?),
                )
            };
            let mut keys = Vec::new();
            if let Some(pc) = pcol {
                keys.push((pc, true));
            }
            if let Some(tc) = tcol {
                keys.push((tc, true));
            }
            dataset.sort_rows(&keys);
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            let mut unit1 = ".";
            if let Some(tc) = tcol {
                unit1 = stata_time_unit_from_fmt(&dataset.variables[tc].format);
                for row in &dataset.rows {
                    if let Some(v) = row[tc].as_number() {
                        if v < tmin {
                            tmin = v;
                        }
                        if v > tmax {
                            tmax = v;
                        }
                    }
                }
            }
            let bal_info = match (pcol, tcol) {
                (Some(pc), Some(tc)) => Some(compute_panel_balance(dataset, pc, tc)),
                _ => None,
            };
            (
                pcol.map(|c| dataset.variables[c].name.clone()),
                tcol.map(|c| dataset.variables[c].name.clone()),
                unit1.to_string(),
                tmin,
                tmax,
                bal_info,
            )
        };
        self.r_results.clear();
        self.panel_var = panel_name.clone();
        self.time_var = time_name.clone();
        // Keep dataset `_dta[_TSpanel]`/`_dta[_TStvar]`/`_dta[_TSdelta]`/`_dta[iis]`/`_dta[tis]` synchronized with tsset/xtset
        if let Some(ds) = self.dataset.as_mut() {
            ds.characteristics.retain(|c| {
                !(matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(c.name(), "iis" | "tis" | "_TSpanel" | "_TStvar" | "_TSdelta"))
            });
            if let Some(ref pv) = panel_name {
                for cname in ["iis", "_TSpanel"] {
                    if let Ok(ch) = crate::dataset::make_characteristic(
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                        cname,
                        pv,
                    ) {
                        ds.characteristics.push(ch);
                    }
                }
            }
            if let Some(ref tv) = time_name {
                for cname in ["tis", "_TStvar"] {
                    if let Ok(ch) = crate::dataset::make_characteristic(
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                        cname,
                        tv,
                    ) {
                        ds.characteristics.push(ch);
                    }
                }
                if let Ok(ch) = crate::dataset::make_characteristic(
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                    "_TSdelta",
                    &tdelta_val.to_string(),
                ) {
                    ds.characteristics.push(ch);
                }
            }
        }
        if let Some(ref pv) = panel_name {
            self.r_results
                .insert("panelvar".to_string(), Cell::String(pv.clone()));
        }
        if let Some(ref tv) = time_name {
            self.r_results
                .insert("timevar".to_string(), Cell::String(tv.clone()));
            self.r_results
                .insert("tdelta".to_string(), Cell::Number(tdelta_val));
            self.r_results
                .insert("unit1".to_string(), Cell::String(time_unit1.clone()));
        }
        if tmin.is_finite() {
            self.r_results
                .insert("tmin".to_string(), Cell::Number(tmin));
            self.r_results
                .insert("tmax".to_string(), Cell::Number(tmax));
        }
        if let Some((bal, imin, imax)) = panel_balance {
            self.r_results
                .insert("balanced".to_string(), Cell::String(bal.to_string()));
            if imin.is_finite() {
                self.r_results
                    .insert("imin".to_string(), Cell::Number(imin));
                self.r_results
                    .insert("imax".to_string(), Cell::Number(imax));
            }
        }
        if !quiet {
            let bal_str = panel_balance
                .map(|(b, _, _)| format!(" ({b})"))
                .unwrap_or_default();
            if let Some(pv) = &panel_name {
                println!("Panel variable: {pv}{bal_str}");
            }
            if let Some(tv) = &time_name {
                if tmin.is_finite() && tmax.is_finite() {
                    println!(
                        "Time variable: {tv}, {} to {}",
                        format_cell_for_display(&Cell::Number(tmin)),
                        format_cell_for_display(&Cell::Number(tmax))
                    );
                } else {
                    println!("Time variable: {tv}");
                }
                let unit_word = match time_unit1.as_str() {
                    "y" => "year",
                    "q" => "quarter",
                    "m" => "month",
                    "w" => "week",
                    "d" => "day",
                    _ => "unit",
                };
                let plural = if (tdelta_val - 1.0).abs() < 1e-12 { "" } else { "s" };
                println!(
                    "Delta: {} {unit_word}{plural}",
                    format_cell_for_display(&Cell::Number(tdelta_val))
                );
            }
        }
        Ok(())
    }

    /// `[TS] tsappend`: append future time-series observations (per panel if panelvar set).
    pub(super) fn exec_tsappend(&mut self, rest: &str) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut add_n: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                let n: i64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid tsappend add({inner})")))?;
                if n < 0 {
                    return Err(rc_err(198, "tsappend add() must be nonnegative"));
                }
                add_n = Some(n as usize);
            }
        }
        let add = add_n.ok_or_else(|| rc_err(198, "tsappend requires add(#)"))?;
        if add == 0 {
            return Ok(());
        }
        let time_var = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "time variable not set"))?;
        let panel_var = self.panel_var.clone();
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let tcol = ds.column_index(&time_var)?;
        let pcol = match panel_var {
            Some(ref pv) => Some(ds.column_index(pv)?),
            None => None,
        };
        let blank_row: Vec<Cell> = ds
            .variables
            .iter()
            .map(|v| default_missing_cell(v.storage_type))
            .collect();
        if let Some(pc) = pcol {
            // Collect distinct panels and their max time value
            let mut panels: Vec<(Cell, f64)> = Vec::new();
            for row in &ds.rows {
                let pval = &row[pc];
                let tval = row[tcol].as_number().unwrap_or(f64::NEG_INFINITY);
                if let Some(entry) = panels
                    .iter_mut()
                    .find(|(p, _)| compare_cells(p, pval) == std::cmp::Ordering::Equal)
                {
                    if tval > entry.1 {
                        entry.1 = tval;
                    }
                } else {
                    panels.push((pval.clone(), tval));
                }
            }
            for (pval, tmax) in panels {
                if !tmax.is_finite() {
                    continue;
                }
                for step in 1..=add {
                    let mut nr = blank_row.clone();
                    nr[pc] = pval.clone();
                    nr[tcol] = Cell::Number(tmax + step as f64);
                    ds.rows.push(nr);
                }
            }
            ds.sort_rows(&[(pc, true), (tcol, true)]);
        } else {
            let tmax = ds
                .rows
                .iter()
                .filter_map(|r| r[tcol].as_number())
                .fold(f64::NEG_INFINITY, f64::max);
            if !tmax.is_finite() {
                return Err(rc_err(2000, "no observations"));
            }
            for step in 1..=add {
                let mut nr = blank_row.clone();
                nr[tcol] = Cell::Number(tmax + step as f64);
                ds.rows.push(nr);
            }
            ds.sort_rows(&[(tcol, true)]);
        }
        Ok(())
    }

    /// `[TS] tsreport`: report gaps in the declared time-series or panel time variable.
    pub(super) fn exec_tsreport(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let time_var = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(111, "time variable not set; use tsset or xtset"))?;
        let panel_var = self.panel_var.clone();
        let delta = super::fin_cmds::get_ts_delta(self);
        let (n_obs, n_gaps, n_panels, tmin, tmax, tfmt) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let tcol = ds.column_index(&time_var)?;
            let tfmt = ds.variables[tcol].format.clone();
            let pcol = match panel_var.as_deref() {
                Some(p) => Some(ds.column_index(p)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut by_panel: std::collections::BTreeMap<String, Vec<f64>> =
                std::collections::BTreeMap::new();
            let mut n_obs = 0usize;
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(tv) = ds.rows[r][tcol].as_number() else {
                    continue;
                };
                n_obs += 1;
                if tv < tmin {
                    tmin = tv;
                }
                if tv > tmax {
                    tmax = tv;
                }
                let pkey = match pcol {
                    Some(pc) => format_cell_for_display(&ds.rows[r][pc]),
                    None => String::new(),
                };
                by_panel.entry(pkey).or_default().push(tv);
            }
            let mut n_gaps = 0usize;
            for times in by_panel.values_mut() {
                times.sort_by(|a, b| a.total_cmp(b));
                for w in times.windows(2) {
                    let diff = w[1] - w[0];
                    if diff > delta + 1e-9 {
                        n_gaps += 1;
                    }
                }
            }
            (n_obs, n_gaps, by_panel.len(), tmin, tmax, tfmt)
        };
        self.r_results.clear();
        self.r_results
            .insert("N_obs".to_string(), Cell::Number(n_obs as f64));
        self.r_results
            .insert("N_gaps".to_string(), Cell::Number(n_gaps as f64));
        if panel_var.is_some() {
            self.r_results
                .insert("N_panels".to_string(), Cell::Number(n_panels as f64));
        }
        if tmin.is_finite() {
            self.r_results
                .insert("start".to_string(), Cell::Number(tmin));
            self.r_results
                .insert("end".to_string(), Cell::Number(tmax));
        }
        if !quiet {
            let fmt_commas = |n: usize| -> String {
                let s = n.to_string();
                let mut out = String::new();
                for (i, ch) in s.chars().rev().enumerate() {
                    if i > 0 && i % 3 == 0 {
                        out.push(',');
                    }
                    out.push(ch);
                }
                out.chars().rev().collect()
            };
            let fmt_tv = |v: f64| -> String {
                if !v.is_finite() {
                    ".".to_string()
                } else if !tfmt.is_empty() && tfmt.starts_with('%') {
                    crate::expression::format_with_stata_fmt_in_dir(v, &tfmt, Some(&self.cwd))
                } else {
                    super::coef_table::fmt_g(v, 10)
                }
            };
            println!("Time variable: {time_var}");
            println!("Starting period = {}", fmt_tv(tmin));
            println!("Ending period   = {}", fmt_tv(tmax));
            println!("Number of obs   = {}", fmt_commas(n_obs));
            println!("Number of gaps  = {}", fmt_commas(n_gaps));
        }
        Ok(())
    }

    /// `[D] split`: split string variable into parts on delimiter(s) or whitespace.
    pub(super) fn exec_split(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main.trim())?;
        let vname = var_part.trim();
        if vname.is_empty() {
            return Err(rc_err(198, "split requires a string variable"));
        }
        let mut parse_delims: Option<Vec<String>> = None;
        let mut gen_stub: Option<String> = None;
        let mut limit: Option<usize> = None;
        let mut do_destring = false;
        let mut ds_force = false;
        let mut ds_float = false;
        let mut ds_percent = false;
        let mut ds_ignore = String::new();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(open) = opt.find('(') {
                let oname = opt[..open].trim().to_ascii_lowercase();
                if (oname == "parse" || oname == "p") && opt.ends_with(')') {
                    let inner = &opt[open + 1..opt.len() - 1];
                    let toks = split_quoted_tokens(inner);
                    if toks.is_empty() || inner.trim().is_empty() {
                        let raw_d = if inner.len() >= 2 && inner.starts_with('"') && inner.ends_with('"') {
                            &inner[1..inner.len() - 1]
                        } else {
                            inner
                        };
                        parse_delims = Some(vec![raw_d.to_string()]);
                    } else {
                        parse_delims = Some(toks);
                    }
                    continue;
                }
            }
            if let Some(inner) =
                parse_paren_option(&opt, &["generate", "generat", "genera", "gener", "gene", "gen", "g"])
            {
                gen_stub = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["limit", "l"]) {
                limit = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid split limit({inner})")))?,
                );
            } else if low == "destring" {
                do_destring = true;
            } else if low == "force" {
                ds_force = true;
            } else if low == "float" {
                ds_float = true;
            } else if low == "percent" {
                ds_percent = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["ignore"]) {
                ds_ignore = strip_quotes(&inner).to_string();
            } else if low == "notrim" || low == "noparse" {
                // accepted
            } else {
                return Err(rc_err(198, format!("split option is not implemented: {opt}")));
            }
        }

        let (src_name, mask, parts_per_row, max_parts) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let col = ds.column_index(vname)?;
            if !is_string_type(ds.variables[col].storage_type) {
                return Err(rc_err(109, format!("{vname} not string")));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut parts_per_row: Vec<Vec<String>> = Vec::with_capacity(ds.row_count());
            let mut max_parts = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    parts_per_row.push(Vec::new());
                    continue;
                }
                let raw = match &ds.rows[r][col] {
                    Cell::String(s) => s.as_str(),
                    _ => "",
                };
                let mut parts: Vec<String> = match &parse_delims {
                    None => raw.split_whitespace().map(str::to_string).collect(),
                    Some(delims) => {
                        let mut res = Vec::new();
                        let mut rem = raw;
                        while !rem.is_empty() {
                            let mut earliest: Option<(usize, usize)> = None;
                            for d in delims {
                                if d.is_empty() {
                                    continue;
                                }
                                if let Some(pos) = rem.find(d.as_str()) {
                                    if earliest.is_none_or(|(ep, _)| pos < ep) {
                                        earliest = Some((pos, d.len()));
                                    }
                                }
                            }
                            if let Some((pos, dlen)) = earliest {
                                res.push(rem[..pos].to_string());
                                rem = &rem[pos + dlen..];
                            } else {
                                res.push(rem.to_string());
                                break;
                            }
                        }
                        if raw.is_empty() {
                            Vec::new()
                        } else {
                            res
                        }
                    }
                };
                if let Some(lim) = limit {
                    parts.truncate(lim);
                }
                max_parts = max_parts.max(parts.len());
                parts_per_row.push(parts);
            }
            (ds.variables[col].name.clone(), mask, parts_per_row, max_parts)
        };

        let stub = gen_stub.unwrap_or(src_name);
        let mut created: Vec<String> = Vec::new();
        {
            let ds = self.dataset.as_mut().unwrap();
            let nrows = ds.row_count();
            for k in 0..max_parts {
                let new_name = format!("{stub}{}", k + 1);
                let mut max_len = 1usize;
                let mut vals = Vec::with_capacity(nrows);
                for (r, parts) in parts_per_row.iter().enumerate() {
                    let s = if mask[r] {
                        parts.get(k).cloned().unwrap_or_default()
                    } else {
                        String::new()
                    };
                    max_len = max_len.max(s.len());
                    vals.push(Cell::String(s));
                }
                let stype = VariableType::FixedString(max_len.min(2045) as u16);
                ds.add_variable(new_name.clone(), stype, vals)?;
                created.push(new_name);
            }
        }

        if do_destring && !created.is_empty() {
            let mut opts = String::from("replace");
            if ds_force {
                opts.push_str(" force");
            }
            if ds_float {
                opts.push_str(" float");
            }
            if ds_percent {
                opts.push_str(" percent");
            }
            if !ds_ignore.is_empty() {
                opts.push_str(&format!(" ignore(\"{ds_ignore}\")"));
            }
            for cname in &created {
                let _ = self.exec_destring(&format!("{cname}, {opts}"));
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("nvars".to_string(), Cell::Number(created.len() as f64));
        self.r_results
            .insert("varlist".to_string(), Cell::String(created.join(" ")));
        if !quiet {
            println!("variables created as string: {}", created.join(" "));
        }
        Ok(())
    }

    /// `[D] separate`: create separate variables containing values from `varname` by group.
    pub(super) fn exec_separate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_raw: Option<String> = None;
        let mut gen_stub: Option<String> = None;
        let mut sequential = false;
        let mut include_missing = false;
        let mut shortlabel = false;
        let mut veryshortlabel = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["generate", "generat", "genera", "gener", "gene", "gen", "g"],
            ) {
                gen_stub = Some(strip_quotes(inner.trim()).to_string());
            } else if low.len() >= 2 && "sequential".starts_with(&low) {
                sequential = true;
            } else if !low.is_empty() && "missing".starts_with(&low) {
                include_missing = true;
            } else if low.len() >= 2 && "shortlabel".starts_with(&low) {
                shortlabel = true;
            } else if !low.is_empty() && "veryshortlabel".starts_with(&low) {
                veryshortlabel = true;
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let by_raw = by_raw.ok_or_else(|| rc_err(198, "option by() required"))?;
        let by_trimmed = by_raw.trim();
        if by_trimmed.is_empty() {
            return Err(rc_err(198, "option by() required"));
        }

        let (var_part, qualifiers) = split_qualifiers(main.trim())?;
        let var_tokens = split_names(var_part.trim());
        if var_tokens.is_empty() {
            return Err(rc_err(198, "separate requires a variable name"));
        }
        if var_tokens.len() > 1 {
            return Err(rc_err(198, format!("too many variables specified: {}", var_part.trim())));
        }
        let var_name = &var_tokens[0];

        if let Some(ref stub) = gen_stub {
            if !is_valid_stata_varname(stub) {
                return Err(rc_err(198, format!("{stub} invalid stub name")));
            }
        }

        let (src_col, src_meta, src_is_str, mask, by_label_text, by_is_str, by_val_label, by_cells, distinct) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let src_col = ds.column_index(var_name)?;
            let src_meta = ds.variables[src_col].clone();
            let src_is_str = is_string_type(src_meta.storage_type);

            let mask = self.selected_mask(ds, &qualifiers)?;
            if !mask.iter().any(|&sel| sel) {
                return Err(rc_err(2000, "no observations"));
            }

            let nrows = ds.row_count();
            let (by_label_text, by_is_str, by_val_label, by_cells) =
                if is_valid_stata_varname(by_trimmed) {
                    let by_col = ds.column_index(by_trimmed)?;
                    let by_meta = &ds.variables[by_col];
                    let is_str = is_string_type(by_meta.storage_type);
                    let cells: Vec<Cell> = (0..nrows).map(|r| ds.rows[r][by_col].clone()).collect();
                    (by_meta.name.clone(), is_str, by_meta.value_label.clone(), cells)
                } else {
                    let mut cells = Vec::with_capacity(nrows);
                    for r in 0..nrows {
                        let env = self.row_env(ds, r);
                        let val = evaluate(by_trimmed, &env)?;
                        let normalized = match val {
                            Cell::Missing => Cell::Missing,
                            Cell::ExtendedMissing(mv) => Cell::ExtendedMissing(mv),
                            Cell::Number(v) => {
                                if v.is_nan() {
                                    Cell::Missing
                                } else if v != 0.0 {
                                    Cell::Number(1.0)
                                } else {
                                    Cell::Number(0.0)
                                }
                            }
                            Cell::String(_) => {
                                return Err(rc_err(
                                    109,
                                    format!("type mismatch in by({by_trimmed})"),
                                ));
                            }
                        };
                        cells.push(normalized);
                    }
                    (by_trimmed.to_string(), false, String::new(), cells)
                };

            let mut distinct: Vec<Cell> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let cell = &by_cells[r];
                let is_miss = cell.is_missing() || matches!(cell, Cell::String(s) if s.is_empty());
                if is_miss && !include_missing {
                    continue;
                }
                if !distinct
                    .iter()
                    .any(|c| compare_cells(c, cell) == std::cmp::Ordering::Equal)
                {
                    distinct.push(cell.clone());
                }
            }
            if distinct.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            distinct.sort_by(compare_cells);

            (
                src_col,
                src_meta,
                src_is_str,
                mask,
                by_label_text,
                by_is_str,
                by_val_label,
                by_cells,
                distinct,
            )
        };

        let is_missing_cell = |c: &Cell| c.is_missing() || matches!(c, Cell::String(s) if s.is_empty());
        let use_values = !sequential
            && !by_is_str
            && distinct
                .iter()
                .filter(|c| !is_missing_cell(c))
                .all(|c| matches!(c, Cell::Number(v) if v.is_finite() && v.fract() == 0.0 && *v >= 0.0 && *v < 10_000.0));

        let mut seq_idx = 0usize;
        let mut suffixes: Vec<String> = Vec::with_capacity(distinct.len());
        for c in &distinct {
            let suffix = match c {
                Cell::Missing => "_".to_string(),
                Cell::ExtendedMissing(mv) => {
                    let s = mv.to_string();
                    format!("_{}", s.trim_start_matches('.'))
                }
                Cell::String(s) if s.is_empty() => "_".to_string(),
                Cell::Number(v) if use_values => format!("{}", *v as i64),
                _ => {
                    seq_idx += 1;
                    format!("{seq_idx}")
                }
            };
            suffixes.push(suffix);
        }

        let max_suffix_len = suffixes.iter().map(|s| s.chars().count()).max().unwrap_or(0);
        let stub = if let Some(ref s) = gen_stub {
            if s.chars().count() + max_suffix_len > 32 {
                let bad = suffixes
                    .iter()
                    .find(|suf| s.chars().count() + suf.chars().count() > 32)
                    .map(|suf| format!("{s}{suf}"))
                    .unwrap_or_else(|| s.clone());
                return Err(rc_err(198, format!("variable name '{bad}' too long")));
            }
            s.clone()
        } else {
            let limit = 32usize.saturating_sub(max_suffix_len);
            src_meta.name.chars().take(limit).collect()
        };

        let new_names: Vec<String> = suffixes.iter().map(|suf| format!("{stub}{suf}")).collect();

        let created = {
            let ds = self.dataset.as_mut().unwrap();
            for new_name in &new_names {
                if ds.variable_index(new_name).is_some() {
                    return Err(rc_err(110, format!("variable {new_name} already defined")));
                }
            }

            let nrows = ds.row_count();
            let mut created = Vec::with_capacity(new_names.len());
            for (group_cell, new_name) in distinct.iter().zip(new_names) {
                let val_str = match group_cell {
                    Cell::String(s) => s.clone(),
                    Cell::Number(v) => {
                        if !by_val_label.is_empty() && v.is_finite() && v.fract() == 0.0 {
                            let code = *v as i32;
                            ds.value_labels
                                .iter()
                                .find(|s| s.name() == by_val_label)
                                .and_then(|s| s.entries().iter().find(|e| e.value() == code))
                                .map(|e| e.label().to_string())
                                .unwrap_or_else(|| format_stata_number(*v))
                        } else {
                            format_stata_number(*v)
                        }
                    }
                    Cell::Missing => ".".to_string(),
                    Cell::ExtendedMissing(mv) => mv.to_string(),
                };
                let var_label = if veryshortlabel {
                    val_str
                } else if shortlabel {
                    format!("{by_label_text} == {val_str}")
                } else {
                    format!("{}, {by_label_text} == {val_str}", src_meta.name)
                };

                let mut vals = Vec::with_capacity(nrows);
                for r in 0..nrows {
                    if mask[r] && compare_cells(&by_cells[r], group_cell) == std::cmp::Ordering::Equal {
                        vals.push(ds.rows[r][src_col].clone());
                    } else if src_is_str {
                        vals.push(Cell::String(String::new()));
                    } else {
                        vals.push(Cell::Missing);
                    }
                }

                ds.add_variable(new_name.clone(), src_meta.storage_type, vals)?;
                if let Some(nc) = ds.variable_index(&new_name) {
                    ds.variables[nc].format = src_meta.format.clone();
                    ds.variables[nc].value_label = src_meta.value_label.clone();
                    ds.variables[nc].label = var_label;
                    ds.compress_columns(&[nc]);
                }
                created.push(new_name);
            }
            created
        };

        self.r_results.clear();
        self.r_results
            .insert("varlist".to_string(), Cell::String(created.join(" ")));

        if !quiet {
            let ds = self.dataset.as_ref().unwrap();
            println!(
                "{:<15} {:<8} {:<10} {:<10} Variable label",
                "Variable", "Storage", "Display", "Value"
            );
            println!("{:<15} {:<8} {:<10} {:<10}", "    name", "  type", " format", "label");
            println!("{}", "-".repeat(79));
            for vname in &created {
                if let Some(idx) = ds.variable_index(vname) {
                    let v = &ds.variables[idx];
                    println!(
                        "{:<15} {:<8} {:<10} {:<10} {}",
                        v.name,
                        storage_type_label(v.storage_type),
                        v.format,
                        v.value_label,
                        v.label
                    );
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_format(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if trimmed.is_empty() {
            return Ok(());
        }
        let Some(pct_pos) = trimmed.find('%') else {
            // Stata `[D] format [varlist]` without a `%fmt` displays current formats.
            let _cols = expand_varlist_columns(dataset, trimmed)?;
            return Ok(());
        };
        let (fmt, vars_str) = if pct_pos == 0 {
            let (first_tok, after_first) = split_word(trimmed);
            if after_first.trim().is_empty() {
                return Err("format requires a format and variable list".to_string());
            }
            (first_tok, after_first.trim().to_string())
        } else {
            (trimmed[pct_pos..].trim(), trimmed[..pct_pos].trim().to_string())
        };
        if vars_str.is_empty() {
            return Err("format requires a format and variable list".to_string());
        }
        let cols = expand_varlist_columns(dataset, &vars_str)?;
        for col in cols {
            dataset.variables[col].format = fmt.to_string();
        }
        Ok(())
    }

    pub(super) fn exec_mvdecode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mv_spec: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["mv"]) {
                mv_spec = Some(inner);
            } else {
                return Err(format!("mvdecode option is not implemented: {opt}"));
            }
        }
        let mv_str = mv_spec.ok_or_else(|| "mvdecode requires mv(...)".to_string())?;
        let rules = parse_mvdecode_rules(&mv_str)?;

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        if varlist_str.trim().is_empty() {
            return Err("mvdecode requires a varlist".to_string());
        }
        let (cols, mask) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(dataset, &varlist_str)?;
            if cols.is_empty() {
                return Err("mvdecode requires a varlist".to_string());
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            (cols, mask)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            for &col in &cols {
                if let Some(num) = dataset.rows[r][col].as_number() {
                    for (code, target_mv) in &rules {
                        if (num - *code).abs() == 0.0 {
                            dataset.rows[r][col] = target_mv.clone();
                            if dataset.sort_order.contains(&(col as u32)) {
                                dataset.sort_order.clear();
                            }
                            dataset.sort_preserve_tags.clear();
                            self.data_changed = true;
                            break;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_mvencode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mv_spec: Option<String> = None;
        let mut override_existing = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("override") {
                override_existing = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["mv"]) {
                mv_spec = Some(inner);
            } else {
                return Err(format!("mvencode option is not implemented: {opt}"));
            }
        }
        let mv_str = mv_spec.ok_or_else(|| "mvencode requires mv(...)".to_string())?;
        let rules = parse_mvencode_rules(&mv_str)?;

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        if names.is_empty() {
            return Err("mvencode requires a varlist".to_string());
        }
        let (cols, mask) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(dataset, varlist_str.trim())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            (cols, mask)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut conflicts = false;
        for &col in &cols {
            let vname = &dataset.variables[col].name;
            if is_string_type(dataset.variables[col].storage_type) {
                if !self.options.quiet {
                    println!("{vname:>12}: string variable ignored");
                }
                continue;
            }
            if !override_existing {
                for (_, target) in &rules {
                    let count = mask
                        .iter()
                        .enumerate()
                        .filter(|&(r, &sel)| {
                            sel && dataset.rows[r][col]
                                .as_number()
                                .is_some_and(|n| (n - *target).abs() == 0.0)
                        })
                        .count();
                    if count > 0 {
                        conflicts = true;
                        if !self.options.quiet {
                            let t_s = format_stata_number(*target);
                            let obs_s = coef_table::fmt_int_commas(count);
                            let noun = if count == 1 { "observation" } else { "observations" };
                            println!("{vname:>12}: already {t_s} in {obs_s:>6} {noun}");
                        }
                    }
                }
            }
        }
        if conflicts && !override_existing {
            return Err(rc_err(9, "no action taken"));
        }
        for &col in &cols {
            if is_string_type(dataset.variables[col].storage_type) {
                continue;
            }
            let mut encoded = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel || !dataset.rows[r][col].is_missing() {
                    continue;
                }
                for (matcher, target) in &rules {
                    let matches = match matcher {
                        None => true,
                        Some(m_cell) => &dataset.rows[r][col] == m_cell,
                    };
                    if matches {
                        dataset.rows[r][col] = Cell::Number(*target);
                        encoded += 1;
                        if dataset.sort_order.contains(&(col as u32)) {
                            dataset.sort_order.clear();
                        }
                        dataset.sort_preserve_tags.clear();
                        break;
                    }
                }
            }
            if encoded > 0 && !self.options.quiet {
                let vname = &dataset.variables[col].name;
                let noun = if encoded == 1 {
                    "missing value"
                } else {
                    "missing values"
                };
                println!("{vname:>12}: {encoded} {noun}");
            }
        }
        self.data_changed = true;
        Ok(())
    }

    pub(super) fn exec_rename(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let trimmed = main.trim();
        let mut upper = false;
        let mut lower = false;
        let mut addnumber = false;
        let mut renumber = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "upper" {
                upper = true;
            } else if low == "lower" {
                lower = true;
            } else if low == "addnumber" || low == "addnum" {
                addnumber = true;
            } else if low == "renumber" || low == "renum" {
                renumber = true;
            } else {
                return Err(format!("rename option is not implemented: {opt}"));
            }
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if upper || lower {
            let names = split_names(trimmed);
            if names.is_empty() {
                return Err("rename requires variable names".to_string());
            }
            let targets: Vec<String> = if names.len() == 1 && (names[0] == "*" || names[0] == "_all") {
                dataset.variables.iter().map(|variable| variable.name.clone()).collect()
            } else {
                names
            };
            let mut pairs = Vec::new();
            for name in targets {
                let new_name = if upper {
                    name.to_ascii_uppercase()
                } else {
                    name.to_ascii_lowercase()
                };
                pairs.push((name, new_name));
            }
            dataset.rename_variables(&pairs)?;
            self.data_changed = true;
            return Ok(());
        }

        let mut pairs = Vec::new();
        if trimmed.starts_with('(') {
            let first_close = trimmed
                .find(')')
                .ok_or_else(|| "missing ')' in rename variable list".to_string())?;
            let old_patterns = split_names(&trimmed[1..first_close]);
            let rest_after = trimmed[first_close + 1..].trim_start();
            if rest_after.starts_with('(') {
                let second_close = rest_after
                    .find(')')
                    .ok_or_else(|| "missing ')' in rename new-name list".to_string())?;
                if !rest_after[second_close + 1..].trim().is_empty() {
                    return Err("unexpected text after rename new-name list".to_string());
                }
                let new_patterns = split_names(&rest_after[1..second_close]);
                if old_patterns.len() != new_patterns.len() {
                    return Err("rename lists must have the same length".to_string());
                }
                for (old_pattern, new_pattern) in old_patterns.iter().zip(&new_patterns) {
                    collect_rename_pairs(dataset, old_pattern, new_pattern, &mut pairs)?;
                }
            } else if !rest_after.is_empty() {
                // Stata rules 11 / 18: `rename (a b c) admit=` or `rename (a b c) v#, addnumber`
                let rhs = rest_after.trim();
                for (i, old_name) in old_patterns.iter().enumerate() {
                    if dataset.variable_index(old_name).is_none() {
                        return Err(rc_err(111, format!("variable '{old_name}' not found")));
                    }
                    let new_name = if rhs.contains('#') && (addnumber || renumber) {
                        rhs.replacen('#', &(i + 1).to_string(), 1)
                    } else if rhs.contains('=') {
                        rhs.replacen('=', old_name, 1)
                    } else if let Some(prefix) = rhs.strip_suffix('*') {
                        format!("{prefix}{old_name}")
                    } else {
                        return Err("rename requires (old names) (new names)".to_string());
                    };
                    pairs.push((old_name.clone(), new_name));
                }
            } else {
                return Err("rename requires (old names) (new names)".to_string());
            }
        } else {
            let names = split_names(trimmed);
            if names.len() != 2 {
                return Err("rename requires old new or (old list) (new list)".to_string());
            }
            if (addnumber || renumber) && names[1].contains('#') {
                let mut matched = Vec::new();
                collect_rename_pairs(dataset, &names[0], &names[1], &mut matched)?;
                for (i, (old_name, _)) in matched.into_iter().enumerate() {
                    let new_name = names[1].replacen('#', &(i + 1).to_string(), 1);
                    pairs.push((old_name, new_name));
                }
            } else {
                collect_rename_pairs(dataset, &names[0], &names[1], &mut pairs)?;
            }
        }
        dataset.rename_variables(&pairs)?;
        self.data_changed = true;
        Ok(())
    }

    /// `[P] tabdisp rowvar [colvar [supercolvar]] [if] [in], cellvar(varlist) [format(%fmt) ...]`
    pub(super) fn exec_tabdisp(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut cellvars_raw: Option<String> = None;
        let mut fmt_opt: Option<String> = None;
        let mut concise = false;
        let mut missing_ok = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(
                &opt,
                &["cellvar", "cellva", "cellv", "cell", "cel", "ce", "c"],
            ) {
                cellvars_raw = Some(inner.trim().to_string());
            } else if let Some(inner) =
                parse_paren_option(&opt, &["format", "forma", "form", "for", "fo", "f"])
            {
                fmt_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if parse_paren_option(
                &opt,
                &[
                    "stubwidth",
                    "cellwidth",
                    "csepwidth",
                    "scsepwidth",
                    "by",
                    "dots",
                ],
            )
            .is_some()
            {
                // accepted display layout options
            } else if matches!(
                low.as_str(),
                "center" | "left" | "totals" | "total" | "tot"
            ) {
                // accepted display flags
            } else if low.len() >= 3 && "concise".starts_with(&low) {
                concise = true;
            } else if !low.is_empty() && "missing".starts_with(&low) {
                missing_ok = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let cellvars_str =
            cellvars_raw.ok_or_else(|| rc_err(198, "tabdisp requires cellvar(varlist)"))?;
        let (vars_part, qualifiers) = split_qualifiers(main.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let row_tokens: Vec<&str> = vars_part.split_whitespace().collect();
        if row_tokens.is_empty() {
            return Err(rc_err(198, "tabdisp requires a row variable"));
        }
        let row_col = ds.column_index(row_tokens[0])?;
        let cell_cols = expand_varlist_columns(ds, &cellvars_str)?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        if quiet {
            return Ok(());
        }
        let row_meta = &ds.variables[row_col];
        let row_vlabel = if row_meta.value_label.is_empty() {
            None
        } else {
            ds.value_labels
                .iter()
                .find(|vl| vl.name() == row_meta.value_label)
        };
        let mut header = format!("{:<36} |", row_meta.name);
        for &c in &cell_cols {
            let lbl = if ds.variables[c].label.is_empty() {
                ds.variables[c].name.as_str()
            } else {
                ds.variables[c].label.as_str()
            };
            header.push_str(&format!(" {:>12}", lbl));
        }
        println!("{header}");
        println!("{}", "-".repeat(header.len()));
        for (r, &keep) in mask.iter().enumerate() {
            if !keep {
                continue;
            }
            if !missing_ok && ds.rows[r][row_col].is_missing() {
                continue;
            }
            if concise && cell_cols.iter().all(|&c| ds.rows[r][c].is_missing()) {
                continue;
            }
            let row_key = match &ds.rows[r][row_col] {
                Cell::Number(v) => {
                    let iv = v.round() as i32;
                    if (v - iv as f64).abs() == 0.0 {
                        row_vlabel
                            .and_then(|vl| {
                                vl.entries()
                                    .iter()
                                    .find(|e| e.value() == iv)
                                    .map(|e| e.label().to_string())
                            })
                            .unwrap_or_else(|| format!("{iv}"))
                    } else {
                        format_cell_for_display(&ds.rows[r][row_col])
                    }
                }
                other => format_cell_for_display(other),
            };
            let mut line = format!("{:<36} |", row_key);
            for &c in &cell_cols {
                let s = match &ds.rows[r][c] {
                    Cell::Number(v) => {
                        if let Some(ref f) = fmt_opt {
                            crate::expression::format_with_stata_fmt(*v, f)
                        } else {
                            format!("{v:.4}")
                        }
                    }
                    Cell::Missing => ".".to_string(),
                    Cell::ExtendedMissing(ch) => format!(".{ch}"),
                    Cell::String(s) => s.clone(),
                };
                line.push_str(&format!(" {:>12}", s));
            }
            println!("{line}");
        }
        Ok(())
    }

    /// `[R] cumul varname [if] [in] [fw aw], generate(newvar) [freq equal]`
    pub(super) fn exec_cumul(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut gen_var: Option<String> = None;
        let mut freq = false;
        let mut equal = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
                gen_var = Some(inner.trim().to_string());
            } else if matches!(low.as_str(), "freq" | "f") {
                freq = true;
            } else if matches!(low.as_str(), "equal" | "e" | "eq") {
                equal = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let newvar = gen_var.ok_or_else(|| rc_err(198, "cumul requires generate(newvar)"))?;
        let (var_and_w, qualifiers) = split_qualifiers(main.trim())?;
        let (var_part, weight_clause) = split_weight_clause(var_and_w.trim())?;
        let vname = var_part.trim();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let col = ds.column_index(vname)?;
        let w_col = match &weight_clause {
            Some((_, wv)) => Some(ds.column_index(wv)?),
            None => None,
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let n = ds.row_count();
        let mut items: Vec<(usize, f64, f64)> = Vec::new();
        for (r, &inc) in mask.iter().enumerate() {
            if !inc {
                continue;
            }
            let Some(val) = ds.rows[r][col].as_number() else {
                continue;
            };
            if !val.is_finite() {
                continue;
            }
            let w = if let Some(wc) = w_col {
                match ds.rows[r][wc].as_number() {
                    Some(wv) if wv.is_finite() && wv > 0.0 => wv,
                    _ => continue,
                }
            } else {
                1.0
            };
            items.push((r, val, w));
        }
        items.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
        let total_w: f64 = items.iter().map(|x| x.2).sum();
        let mut out = vec![Cell::Missing; n];
        if total_w > 0.0 {
            let mut cum = 0.0f64;
            let mut i = 0;
            while i < items.len() {
                if equal {
                    let mut j = i;
                    let mut tie_w = 0.0;
                    while j < items.len() && items[j].1 == items[i].1 {
                        tie_w += items[j].2;
                        j += 1;
                    }
                    cum += tie_w;
                    let cval = if freq { cum } else { cum / total_w };
                    for item in &items[i..j] {
                        out[item.0] = Cell::Number(cval);
                    }
                    i = j;
                } else {
                    cum += items[i].2;
                    let cval = if freq { cum } else { cum / total_w };
                    out[items[i].0] = Cell::Number(cval);
                    i += 1;
                }
            }
        }
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        ds_mut.add_variable(newvar, VariableType::Float, out)?;
        Ok(())
    }

    pub(super) fn exec_label(&mut self, rest: &str) -> Result<(), String> {
        let (subcommand, rest) = split_word(rest);
        match subcommand.to_ascii_lowercase().as_str() {
            "variable" | "var" | "va" => {
                let (name, label) = split_word(rest);
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let index = dataset.column_index(name)?;
                let mut text = strip_quotes(label.trim()).to_string();
                // Stata [D] label silently truncates variable labels to 80 bytes.
                if text.len() > 80 {
                    let mut end = 80;
                    while end > 0 && !text.is_char_boundary(end) {
                        end -= 1;
                    }
                    text.truncate(end);
                }
                dataset.variables[index].label = text;
                Ok(())
            }
            "define" | "def" | "de" => {
                if self.dataset.is_none() {
                    self.dataset = Some(Dataset {
                        release: Release::V118,
                        byte_order: ByteOrder::LittleEndian,
                        dataset_label: String::new(),
                        timestamp: None,
                        variables: Vec::new(),
                        rows: Vec::new(),
                        value_labels: Vec::new(),
                        characteristics: Vec::new(),
                        sort_order: Vec::new(),
                        sort_preserve_tags: Vec::new(),
                    });
                }
                let dataset = self.dataset.as_mut().unwrap();
                let (main, options) = split_comma(rest);
                let (name, remainder) = split_word(main.trim());
                if name.is_empty() {
                    return Err("label define requires a label name".to_string());
                }
                let mut add = false;
                let mut modify = false;
                let mut replace = false;
                for option in split_option_tokens(options) {
                    if option.eq_ignore_ascii_case("add") {
                        add = true;
                    } else if option.eq_ignore_ascii_case("modify") {
                        modify = true;
                    } else if option.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if option.eq_ignore_ascii_case("nofix") {
                        // Labels are written exactly as provided; nothing extra to disable.
                    } else {
                        return Err(format!("label define option is not implemented: {option}"));
                    }
                }
                let pairs = parse_label_pairs(remainder)?;
                if pairs.is_empty() && !add && !modify {
                    return Err(format!("label define '{name}' requires value-label pairs"));
                }
                if let Some(existing) = dataset.value_labels.iter().find(|s| s.name() == name) {
                    if !add && !modify && !replace {
                        return Err(rc_err(110, format!("label {name} already defined")));
                    }
                    if add && !modify {
                        for (val, _) in &pairs {
                            if existing.entries().iter().any(|e| e.value() == *val) {
                                return Err(rc_err(180, "invalid attempt to modify label"));
                            }
                        }
                    }
                }
                dataset.define_value_label(name, &pairs, add || modify);
                Ok(())
            }
            "val" | "valu" | "value" | "values" => {
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut words = rest.split_whitespace();
                let variable = words
                    .next()
                    .ok_or_else(|| "label values requires a variable name".to_string())?;
                let label_name = words.next().unwrap_or(".");
                dataset.set_value_label_name(variable, label_name)
            }
            "drop" => {
                let (name, _) = split_word(rest.trim());
                if name.is_empty() {
                    return Err("label drop requires a label name".to_string());
                }
                if name == "_all" {
                    if let Some(dataset) = self.dataset.as_mut() {
                        dataset.value_labels.clear();
                    }
                    return Ok(());
                }
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                dataset.drop_value_label(name);
                Ok(())
            }
            "da" | "dat" | "data" => {
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                dataset.dataset_label = strip_quotes(rest.trim()).to_string();
                Ok(())
            }
            "save" => {
                // Stata `[D] label save [lblnames] using filename [, replace]`
                let (main, _opts) = split_comma(rest.trim());
                let (lbls_part, file_part) = if let Some(pos) = main.to_ascii_lowercase().find(" using ") {
                    (&main[..pos], &main[pos + 7..])
                } else if let Some(rest_u) = main.trim_start().strip_prefix("using ") {
                    ("", rest_u)
                } else {
                    return Err(rc_err(198, "label save requires 'using filename'"));
                };
                let raw_path = strip_quotes(file_part.trim());
                let mut path = self.resolve_path(raw_path)?;
                if path.extension().is_none() {
                    path.set_extension("do");
                }
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let req_names = split_names(lbls_part.trim());
                let mut lines = Vec::new();
                for set in &dataset.value_labels {
                    if !req_names.is_empty() && !req_names.iter().any(|n| n == set.name()) {
                        continue;
                    }
                    for entry in set.entries() {
                        let lbl = entry.label();
                        lines.push(format!(
                            "label define {} {} `\"{lbl}\"', modify",
                            set.name(),
                            entry.value()
                        ));
                    }
                }
                if let Some(parent) = path.parent() {
                    let _ = fs::create_dir_all(parent);
                }
                fs::write(&path, lines.join("\n") + "\n")
                    .map_err(|e| rc_err(603, format!("label save failed: {e}")))?;
                if !self.options.quiet {
                    let shown = path
                        .file_name()
                        .map(|n| n.to_string_lossy().into_owned())
                        .unwrap_or_else(|| raw_path.to_string());
                    println!("file {shown} saved");
                }
                Ok(())
            }
            "rename" | "ren" => {
                let names = split_names(rest.trim());
                if names.len() != 2 {
                    return Err(rc_err(198, "label rename requires old and new label names"));
                }
                let (old_name, new_name) = (&names[0], &names[1]);
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                if ds.value_labels.iter().any(|s| s.name() == new_name) {
                    return Err(rc_err(110, format!("label {new_name} already defined")));
                }
                let pairs: Vec<(i32, String)> = ds
                    .value_labels
                    .iter()
                    .find(|s| s.name() == old_name)
                    .ok_or_else(|| rc_err(111, format!("value label {old_name} not found")))?
                    .entries()
                    .iter()
                    .map(|e| (e.value(), e.label().to_string()))
                    .collect();
                ds.define_value_label(new_name, &pairs, false);
                for v in &mut ds.variables {
                    if v.value_label == *old_name {
                        v.value_label = new_name.clone();
                    }
                }
                ds.drop_value_label(old_name);
                Ok(())
            }
            "dir" => {
                let names: Vec<String> = self
                    .dataset
                    .as_ref()
                    .map(|ds| {
                        ds.value_labels
                            .iter()
                            .map(|s| s.name().to_string())
                            .collect()
                    })
                    .unwrap_or_default();
                if !self.options.quiet {
                    for n in &names {
                        println!("{n}");
                    }
                }
                self.r_results.clear();
                self.r_results
                    .insert("names".to_string(), Cell::String(names.join(" ")));
                Ok(())
            }
            "l" | "li" | "lis" | "list" => {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let names = split_names(rest.trim());
                let sets: Vec<_> = if names.is_empty() {
                    dataset.value_labels.iter().collect()
                } else {
                    let mut out = Vec::new();
                    for name in &names {
                        if let Some(set) = dataset.value_labels.iter().find(|s| s.name() == name) {
                            out.push(set);
                        } else {
                            return Err(format!("value label {name} not found"));
                        }
                    }
                    out
                };
                if !self.options.quiet {
                    for set in &sets {
                        println!("{}:", set.name());
                        for entry in set.entries() {
                            println!("{:>12} {}", entry.value(), entry.label());
                        }
                    }
                }
                self.r_results.clear();
                if let Some(last_set) = sets.last() {
                    let entries = last_set.entries();
                    let k = entries.len();
                    self.r_results.insert("k".to_string(), Cell::Number(k as f64));
                    if let (Some(min_v), Some(max_v)) = (
                        entries.iter().map(|e| e.value()).min(),
                        entries.iter().map(|e| e.value()).max(),
                    ) {
                        self.r_results
                            .insert("min".to_string(), Cell::Number(min_v as f64));
                        self.r_results
                            .insert("max".to_string(), Cell::Number(max_v as f64));
                    }
                    self.r_results
                        .insert("nemiss".to_string(), Cell::Number(0.0));
                    self.r_results
                        .insert("hasemiss".to_string(), Cell::Number(0.0));
                }
                Ok(())
            }
            "copy" | "cop" => {
                let (main, options) = split_comma(rest);
                let names = split_names(main.trim());
                if names.len() != 2 {
                    return Err(rc_err(198, "label copy requires two label names"));
                }
                let mut replace = false;
                let mut toframe: Option<String> = None;
                for opt in split_option_tokens(options) {
                    if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["toframe", "tofr", "to"]) {
                        toframe = Some(inner.trim().to_string());
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let (src_entries, is_same_frame) = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    let src = ds
                        .value_labels
                        .iter()
                        .find(|vl| vl.name() == names[0])
                        .ok_or_else(|| rc_err(111, format!("value label {} not found", names[0])))?;
                    let entries: Vec<(i32, String)> = src
                        .entries()
                        .iter()
                        .map(|e| (e.value(), e.label().to_string()))
                        .collect();
                    let same = toframe
                        .as_deref()
                        .map(|f| f == self.current_frame)
                        .unwrap_or(true);
                    (entries, same)
                };
                if is_same_frame {
                    let ds = self
                        .dataset
                        .as_mut()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    if ds.value_labels.iter().any(|vl| vl.name() == names[1]) && !replace {
                        return Err(rc_err(110, format!("value label {} already defined", names[1])));
                    }
                    ds.define_value_label(&names[1], &src_entries, replace);
                } else {
                    let fname = toframe.unwrap();
                    let slot = self
                        .frames
                        .get_mut(&fname)
                        .ok_or_else(|| rc_err(111, format!("frame {fname} not found")))?;
                    let target_ds = slot.get_or_insert_with(|| Dataset {
                        release: Release::V118,
                        byte_order: ByteOrder::LittleEndian,
                        dataset_label: String::new(),
                        timestamp: None,
                        variables: Vec::new(),
                        rows: Vec::new(),
                        value_labels: Vec::new(),
                        characteristics: Vec::new(),
                        sort_order: Vec::new(),
                        sort_preserve_tags: Vec::new(),
                    });
                    if target_ds.value_labels.iter().any(|vl| vl.name() == names[1]) && !replace {
                        return Err(rc_err(110, format!("value label {} already defined", names[1])));
                    }
                    target_ds.define_value_label(&names[1], &src_entries, replace);
                }
                Ok(())
            }
            "language" | "lang" | "lan" | "la" => {
                use dta::stata::dta::characteristic::CharacteristicTarget;
                let (main, options) = split_comma(rest.trim());
                let lang_name = main.trim();
                let mut is_new = false;
                let mut is_copy = false;
                let mut is_rename = false;
                let mut is_delete = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "new" {
                        is_new = true;
                    } else if low == "copy" {
                        is_copy = true;
                    } else if low == "rename" {
                        is_rename = true;
                    } else if low == "delete" || low == "del" {
                        is_delete = true;
                    }
                }
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let get_d = |d: &Dataset, k: &str| -> Option<String> {
                    d.characteristics
                        .iter()
                        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == k)
                        .map(|c| c.value().to_string())
                };
                let get_v = |d: &Dataset, vn: &str, k: &str| -> Option<String> {
                    d.characteristics
                        .iter()
                        .find(|c| matches!(c.target(), CharacteristicTarget::Variable(v) if v == vn) && c.name() == k)
                        .map(|c| c.value().to_string())
                };
                let save_cur = |d: &mut Dataset, cur: &str| {
                    let lbl = d.dataset_label.clone();
                    let _ = d.set_characteristic(CharacteristicTarget::Dataset, &format!("_lang_d_{cur}"), &lbl);
                    let snap: Vec<(String, String, String)> = d
                        .variables
                        .iter()
                        .map(|v| (v.name.clone(), v.label.clone(), v.value_label.clone()))
                        .collect();
                    for (vn, vl, vlab) in snap {
                        let _ = d.set_characteristic(
                            CharacteristicTarget::Variable(vn.clone()),
                            &format!("_lang_v_{cur}"),
                            &vl,
                        );
                        let _ = d.set_characteristic(
                            CharacteristicTarget::Variable(vn),
                            &format!("_lang_l_{cur}"),
                            &vlab,
                        );
                    }
                };
                let load_lang = |d: &mut Dataset, lang: &str| {
                    d.dataset_label = get_d(d, &format!("_lang_d_{lang}")).unwrap_or_default();
                    let vnames: Vec<String> = d.variables.iter().map(|v| v.name.clone()).collect();
                    for (idx, vn) in vnames.iter().enumerate() {
                        let vl = get_v(d, vn, &format!("_lang_v_{lang}")).unwrap_or_default();
                        let vlab = get_v(d, vn, &format!("_lang_l_{lang}")).unwrap_or_default();
                        d.variables[idx].label = vl;
                        d.variables[idx].value_label = vlab;
                    }
                };
                let mut langs: Vec<String> = get_d(ds, "_lang_list")
                    .map(|s| split_names(&s))
                    .unwrap_or_default();
                let cur = get_d(ds, "_lang_c").unwrap_or_else(|| "default".to_string());
                if langs.is_empty() {
                    langs.push(cur.clone());
                }
                if lang_name.is_empty() {
                    if !self.options.quiet {
                        println!("Language for variable and value labels");
                        println!("  In this dataset, label language is currently set to: {cur}");
                        println!("  Available languages:");
                        for l in &langs {
                            println!("    {l}");
                        }
                    }
                    self.r_results.clear();
                    self.r_results.insert("language".to_string(), Cell::String(cur));
                    self.r_results.insert("languages".to_string(), Cell::String(langs.join(" ")));
                    self.r_results.insert("k".to_string(), Cell::Number(langs.len() as f64));
                    return Ok(());
                }
                if is_rename {
                    save_cur(ds, &cur);
                    if let Some(pos) = langs.iter().position(|l| l == &cur) {
                        langs[pos] = lang_name.to_string();
                    } else {
                        langs.push(lang_name.to_string());
                    }
                    save_cur(ds, lang_name);
                    let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_lang_c", lang_name);
                    let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_lang_list", &langs.join(" "));
                } else if is_new {
                    save_cur(ds, &cur);
                    if !langs.iter().any(|l| l == lang_name) {
                        langs.push(lang_name.to_string());
                    }
                    if is_copy {
                        save_cur(ds, lang_name);
                    } else {
                        ds.dataset_label.clear();
                        for v in &mut ds.variables {
                            v.label.clear();
                            v.value_label.clear();
                        }
                        save_cur(ds, lang_name);
                    }
                    let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_lang_c", lang_name);
                    let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_lang_list", &langs.join(" "));
                } else if is_delete {
                    if lang_name == cur {
                        return Err(rc_err(198, "cannot delete currently active language"));
                    }
                    langs.retain(|l| l != lang_name);
                    let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_lang_list", &langs.join(" "));
                } else {
                    if !langs.iter().any(|l| l == lang_name) {
                        return Err(rc_err(111, format!("language {lang_name} not defined")));
                    }
                    save_cur(ds, &cur);
                    load_lang(ds, lang_name);
                    let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_lang_c", lang_name);
                }
                Ok(())
            }
            other => Err(subcommand_err("label", other)),
        }
    }

    pub(super) fn exec_sort(&mut self, rest: &str, gsort: bool) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, options) = split_comma(rest);
        let mut mfirst = false;
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("stable") {
                // Rust slice::sort_by is always stable
            } else if gsort && opt.eq_ignore_ascii_case("mfirst") {
                mfirst = true;
            } else if gsort {
                if let Some(inner) = parse_paren_option(
                    &opt,
                    &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
                ) {
                    gen_var = Some(inner);
                } else {
                    return Err(format!("gsort options are not implemented: {opt}"));
                }
            } else {
                return Err(format!("sort options are not implemented: {opt}"));
            }
        }
        let names = split_names(main);
        if names.is_empty() {
            return Err("sort requires at least one variable".to_string());
        }
        let mut keys = Vec::with_capacity(names.len());
        for raw_name in names {
            let (name, ascending) = if gsort {
                if let Some(stripped) = raw_name.strip_prefix('+') {
                    (stripped, true)
                } else if let Some(stripped) = raw_name.strip_prefix('-') {
                    (stripped, false)
                } else {
                    (raw_name.as_str(), true)
                }
            } else {
                (raw_name.as_str(), true)
            };
            let column = dataset.column_index(name)?;
            keys.push((column, ascending));
        }
        dataset.sort_rows_with_missing(&keys, mfirst);
        if let Some(gname) = gen_var {
            let mut vals = Vec::with_capacity(dataset.row_count());
            let mut grp = 0i32;
            for r in 0..dataset.row_count() {
                let same_as_prev = r > 0
                    && keys.iter().all(|&(c, _)| {
                        compare_cells(&dataset.rows[r][c], &dataset.rows[r - 1][c])
                            == std::cmp::Ordering::Equal
                    });
                if !same_as_prev {
                    grp += 1;
                }
                vals.push(Cell::Number(grp as f64));
            }
            dataset.add_variable(gname, VariableType::Long, vals)?;
        }
        Ok(())
    }

    /// `[D] cf` — compare variables in the dataset in memory against a `.dta` file.
    pub(super) fn exec_cf(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut verbose = false;
        let mut all = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "verbose" || low == "verb" || low == "v" {
                verbose = true;
            } else if low == "all" {
                all = true;
            } else {
                return Err(format!("cf option is not implemented: {opt}"));
            }
        }
        let (varlist_str, using_raw) = split_using_clause(main.trim())
            .map_err(|_| "cf requires 'using filename'".to_string())?;
        let raw_path = strip_quotes(using_raw.trim());
        if raw_path.is_empty() {
            return Err("cf requires a filename after 'using'".to_string());
        }
        let mut using_path = self.resolve_path(raw_path)?;
        if using_path.extension().is_none() {
            using_path.set_extension("dta");
        }
        let using_ds = Dataset::from_dta(&using_path)?;
        let master = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if master.row_count() != using_ds.row_count() {
            let msg = format!(
                "master has {} obs., using has {} obs.",
                master.row_count(),
                using_ds.row_count()
            );
            if !quiet {
                println!("{msg}");
            }
            return Err(crate::errors::rc_err(9, msg));
        }
        let cols = if varlist_str.trim().is_empty() {
            (0..master.variables.len()).collect()
        } else {
            expand_varlist_columns(master, varlist_str.trim())?
        };
        let mut any_diff = false;
        for col in cols {
            let vname = &master.variables[col].name;
            let Some(ucol) = using_ds.variable_index(vname) else {
                if !quiet {
                    println!("{vname:>16}:  does not exist in using");
                }
                any_diff = true;
                continue;
            };
            let m_is_str = matches!(
                master.variables[col].storage_type,
                VariableType::FixedString(_) | VariableType::LongString
            );
            let u_is_str = matches!(
                using_ds.variables[ucol].storage_type,
                VariableType::FixedString(_) | VariableType::LongString
            );
            if m_is_str != u_is_str {
                if !quiet {
                    println!("{vname:>16}:  type mismatch");
                }
                any_diff = true;
                continue;
            }
            let mut mismatches = 0usize;
            for r in 0..master.row_count() {
                if compare_cells(&master.rows[r][col], &using_ds.rows[r][ucol])
                    != std::cmp::Ordering::Equal
                {
                    mismatches += 1;
                    if verbose && !quiet {
                        println!(
                            "obs {}. {} in master; {} in using",
                            r + 1,
                            format_cell_for_display(&master.rows[r][col]),
                            format_cell_for_display(&using_ds.rows[r][ucol])
                        );
                    }
                }
            }
            if mismatches > 0 {
                if !quiet {
                    println!("{vname:>16}:  {mismatches} mismatches");
                }
                any_diff = true;
            } else if (all || verbose) && !quiet {
                println!("{vname:>16}:  match");
            }
        }
        if any_diff {
            Err(crate::errors::rc_err(9, "datasets differ"))
        } else {
            Ok(())
        }
    }

    pub(super) fn exec_order(&mut self, rest: &str) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, options) = split_comma(rest);
        let listed = if main.trim().is_empty() {
            Vec::new()
        } else {
            expand_varlist_columns(dataset, main.trim())?
        };
        let option_text = options.trim().to_ascii_lowercase();
        let mut order = Vec::new();
        if option_text == "alphabetical" || option_text == "alphabetic" || option_text == "alpha" {
            let mut indices: Vec<usize> = (0..dataset.variables.len()).collect();
            indices.sort_by_key(|&index| dataset.variables[index].name.to_ascii_lowercase());
            order = indices;
        } else if listed.is_empty() {
            return Err("order requires a variable list".to_string());
        } else {
            let mut remaining: Vec<usize> = (0..dataset.variables.len())
                .filter(|index| !listed.contains(index))
                .collect();
            if option_text.is_empty() || option_text == "first" {
                let mut unique = Vec::new();
                for index in listed {
                    if !unique.contains(&index) {
                        unique.push(index);
                    }
                }
                order = unique;
                order.append(&mut remaining);
            } else if option_text == "last" {
                order.append(&mut remaining);
                for index in listed {
                    if !order.contains(&index) {
                        order.push(index);
                    }
                }
            } else if let Some(target_var) =
                parse_paren_option(options.trim(), &["before", "b", "be", "bef", "befo", "befor"])
            {
                let target_idx = dataset.column_index(target_var.trim())?;
                let mut unique = Vec::new();
                for index in listed {
                    if !unique.contains(&index) {
                        unique.push(index);
                    }
                }
                let mut inserted = false;
                for idx in remaining {
                    if idx == target_idx && !inserted {
                        order.extend(unique.iter().copied());
                        inserted = true;
                    }
                    order.push(idx);
                }
                if !inserted {
                    order.extend(unique);
                }
            } else if let Some(target_var) =
                parse_paren_option(options.trim(), &["after", "a", "af", "aft", "afte"])
            {
                let target_idx = dataset.column_index(target_var.trim())?;
                let mut unique = Vec::new();
                for index in listed {
                    if !unique.contains(&index) {
                        unique.push(index);
                    }
                }
                let mut inserted = false;
                for idx in remaining {
                    order.push(idx);
                    if idx == target_idx && !inserted {
                        order.extend(unique.iter().copied());
                        inserted = true;
                    }
                }
                if !inserted {
                    order.extend(unique);
                }
            } else {
                return Err(format!("order option is not implemented: {}", options.trim()));
            }
        }
        dataset.reorder_variables(&order)
    }
}

impl Interpreter {
    /// `_xtreg_chk_cl2 clustvar ivar [touse]` (Stata internal): verify that the panel
    /// variable is nested within the cluster variable, i.e. `clustvar` is constant
    /// within each `ivar`. Fails with r(459) otherwise.
    pub(super) fn exec_xtreg_chk_cl2(&mut self, rest: &str) -> Result<(), String> {
        let toks = split_names(rest);
        if toks.len() < 2 {
            return Err(rc_err(198, "_xtreg_chk_cl2 requires clustvar ivar [touse]"));
        }
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let cl = dataset.column_index(&toks[0])?;
        let iv = dataset.column_index(&toks[1])?;
        let touse = match toks.get(2) {
            Some(t) => Some(dataset.column_index(t)?),
            None => None,
        };
        let mut seen: HashMap<String, String> = HashMap::new();
        for row in &dataset.rows {
            if let Some(t) = touse {
                if !matches!(&row[t], Cell::Number(x) if *x != 0.0) {
                    continue;
                }
            }
            let key = format_cell_for_display(&row[iv]);
            let val = format_cell_for_display(&row[cl]);
            match seen.get(&key) {
                Some(prev) if *prev != val => {
                    return Err(rc_err(
                        459,
                        format!(
                            "{} is not nested within {} (variable {} varies within {})",
                            toks[1], toks[0], toks[0], toks[1]
                        ),
                    ));
                }
                Some(_) => {}
                None => {
                    seen.insert(key, val);
                }
            }
        }
        Ok(())
    }

    /// `[D] datasignature` / `_datasignature` — deterministic signature of dataset dimensions, schema, and values.
    /// Supports `datasignature [varlist]`, `datasignature set [, reset]`, `datasignature confirm`,
    /// `datasignature report`, and `datasignature clear`.
    pub(super) fn exec_datasignature(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let mut nonames = false;
        let mut _reset = false;
        let mut saving_path: Option<(String, bool)> = None;
        for opt in split_option_tokens(opts) {
            let low = opt.to_ascii_lowercase();
            if low == "nonames" || low == "noname" {
                nonames = true;
            } else if low == "reset" || low == "strict" || low == "fast" {
                _reset = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p_part, p_opts) = split_comma(&inner);
                let rep = split_option_tokens(p_opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                saving_path = Some((strip_quotes(p_part.trim()).to_string(), rep));
            }
        }
        let (first_tok, after_first) = split_word(main.trim());
        let sub_low = first_tok.to_ascii_lowercase();
        let (subcmd, rest_after_sub) = match sub_low.as_str() {
            "set" | "confirm" | "report" | "clear" => (sub_low.as_str(), after_first.trim()),
            _ => ("", main.trim()),
        };
        let (varlist_part, using_path): (&str, Option<String>) =
            if let Some(after_u) = strip_prefix_word(rest_after_sub, "using") {
                ("", Some(strip_quotes(after_u.trim()).to_string()))
            } else {
                (rest_after_sub, None)
            };
        if subcmd == "clear" {
            if let Some(ds) = self.dataset.as_mut() {
                let _ = ds.set_characteristic(dta::stata::dta::characteristic::CharacteristicTarget::Dataset, "_datasignature", "");
            }
            return Ok(());
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| crate::errors::rc_err(2000, "no dataset in memory"))?;
        let cols: Vec<usize> = if varlist_part.is_empty() || matches!(subcmd, "set" | "confirm" | "report") {
            (0..ds.variables.len()).collect()
        } else {
            expand_varlist_columns(ds, varlist_part)?
        };
        let fnv_mix = |mut h: u64, bytes: &[u8]| -> u64 {
            for &b in bytes {
                h ^= b as u64;
                h = h.wrapping_mul(0x1000_0000_01b3);
            }
            h
        };
        let mut h_names: u64 = 0xcbf2_9ce4_8422_2325;
        let mut h_data: u64 = 0xcbf2_9ce4_8422_2325;
        for &c in &cols {
            let v = &ds.variables[c];
            if !nonames {
                h_names = fnv_mix(h_names, v.name.as_bytes());
                h_names = fnv_mix(h_names, &[0xff]);
            }
            let ttag = format!("{:?}", v.storage_type);
            h_data = fnv_mix(h_data, ttag.as_bytes());
            for row in &ds.rows {
                match &row[c] {
                    Cell::Number(x) => {
                        h_data = fnv_mix(h_data, &[1]);
                        h_data = fnv_mix(h_data, &x.to_bits().to_le_bytes());
                    }
                    Cell::String(s) => {
                        h_data = fnv_mix(h_data, &[2]);
                        h_data = fnv_mix(h_data, &(s.len() as u64).to_le_bytes());
                        h_data = fnv_mix(h_data, s.as_bytes());
                    }
                    Cell::Missing => h_data = fnv_mix(h_data, &[3]),
                    Cell::ExtendedMissing(m) => {
                        h_data = fnv_mix(h_data, &[4, format!("{m:?}").len() as u8]);
                    }
                }
            }
        }
        let sig = format!(
            "{}:{}({:05}):{:010}:{:010}",
            ds.row_count(),
            cols.len(),
            h_names % 100_000,
            h_data % 10_000_000_000,
            (h_data.rotate_left(17) ^ h_names) % 10_000_000_000
        );
        if subcmd == "set" {
            if let Some((ref spath, rep)) = saving_path {
                let mut resolved = self.resolve_path(spath)?;
                if resolved.extension().is_none() {
                    resolved.set_extension("dtasig");
                }
                let display_name = resolved
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_else(|| spath.clone());
                if resolved.exists() && !rep {
                    return Err(crate::errors::rc_err(
                        602,
                        format!("file {display_name} already exists"),
                    ));
                }
                fs::write(&resolved, format!("{sig}\n"))
                    .map_err(|e| crate::errors::rc_err(603, format!("datasignature saving failed: {e}")))?;
                if !quiet && !self.options.quiet {
                    println!("  {sig}");
                    println!("  file {display_name} saved");
                }
                self.r_results
                    .insert("datasignature".to_string(), Cell::String(sig));
                return Ok(());
            } else if let Some(ds_mut) = self.dataset.as_mut() {
                let _ = ds_mut.set_characteristic(
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                    "_datasignature",
                    &sig,
                );
            }
            if !quiet && !self.options.quiet {
                println!("  {sig}       (data signature set)");
            }
            self.r_results
                .insert("datasignature".to_string(), Cell::String(sig));
            return Ok(());
        } else if subcmd == "confirm" {
            let stored = if let Some(ref upath) = using_path {
                let mut resolved = self.resolve_path(upath)?;
                if !resolved.exists() && resolved.extension().is_none() {
                    resolved.set_extension("dtasig");
                }
                fs::read_to_string(&resolved)
                    .map_err(|_| {
                        crate::errors::rc_err(601, format!("file {} not found", resolved.display()))
                    })?
                    .trim()
                    .to_string()
            } else {
                self.dataset
                    .as_ref()
                    .and_then(|d| {
                        d.characteristics
                            .iter()
                            .find(|c| {
                                c.target()
                                    == &dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                                    && c.name() == "_datasignature"
                            })
                            .map(|c| c.value().to_string())
                    })
                    .unwrap_or_default()
            };
            if stored.is_empty() || stored != sig {
                return Err(crate::errors::rc_err(9, "data have changed since signature was set"));
            }
            if !quiet && !self.options.quiet {
                println!("  (data unchanged since signature was set)");
            }
            self.r_results
                .insert("datasignature".to_string(), Cell::String(sig));
            return Ok(());
        }
        self.r_results
            .insert("datasignature".to_string(), Cell::String(sig.clone()));
        if !quiet && !self.options.quiet {
            println!("  {sig}");
        }
        Ok(())
    }
}

/// Find the innermost (leaf) `sum(...)` running-sum call in a Stata expression,
/// returning `(start_byte, end_byte, inner_expr)` while respecting quotes and identifier boundaries.
fn find_running_sum_call(expr: &str) -> Option<(usize, usize, String)> {
    let bytes = expr.as_bytes();
    let len = bytes.len();
    let mut i = 0usize;
    let mut in_quote = false;
    let mut found: Option<(usize, usize, String)> = None;
    while i < len {
        if bytes[i] == b'"' {
            in_quote = !in_quote;
            i += 1;
            continue;
        }
        if !in_quote && i + 4 <= len {
            let prev_ident = i > 0
                && (bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_');
            if !prev_ident
                && expr[i..i + 3].eq_ignore_ascii_case("sum")
                && bytes[i + 3] == b'('
            {
                let mut depth = 0usize;
                let mut q = false;
                let mut j = i + 3;
                while j < len {
                    if bytes[j] == b'"' {
                        q = !q;
                    } else if !q {
                        if bytes[j] == b'(' {
                            depth += 1;
                        } else if bytes[j] == b')' {
                            depth -= 1;
                            if depth == 0 {
                                let inner = expr[i + 4..j].trim().to_string();
                                found = Some((i, j + 1, inner));
                                break;
                            }
                        }
                    }
                    j += 1;
                }
            }
        }
        i += 1;
    }
    found
}

/// Classify panel balance (`"strongly balanced"`, `"weakly balanced"`, `"unbalanced"`)
/// and panel min/max matching Stata `[XT] xtset`.
fn compute_panel_balance(ds: &Dataset, pcol: usize, tcol: usize) -> (&'static str, f64, f64) {
    let mut by_panel: std::collections::BTreeMap<String, Vec<u64>> =
        std::collections::BTreeMap::new();
    let mut imin = f64::INFINITY;
    let mut imax = f64::NEG_INFINITY;
    for row in &ds.rows {
        let pkey = match &row[pcol] {
            Cell::Number(v) if v.is_finite() => {
                if *v < imin {
                    imin = *v;
                }
                if *v > imax {
                    imax = *v;
                }
                format!("N:{:016x}", if *v == 0.0 { 0u64 } else { v.to_bits() })
            }
            Cell::String(s) if !s.is_empty() => format!("S:{s}"),
            _ => continue,
        };
        let Some(tv) = row[tcol].as_number() else {
            continue;
        };
        let tbits = if tv == 0.0 { 0u64 } else { tv.to_bits() };
        by_panel.entry(pkey).or_default().push(tbits);
    }
    if by_panel.is_empty() {
        return ("unbalanced", imin, imax);
    }
    let mut iter = by_panel.values_mut();
    let first = iter.next().unwrap();
    first.sort_unstable();
    let first_len = first.len();
    let mut same_len = true;
    let mut same_times = true;
    for times in iter {
        times.sort_unstable();
        if times.len() != first_len {
            same_len = false;
            same_times = false;
            break;
        }
        if times.as_slice() != first.as_slice() {
            same_times = false;
        }
    }
    let bal = if same_times {
        "strongly balanced"
    } else if same_len {
        "weakly balanced"
    } else {
        "unbalanced"
    };
    (bal, imin, imax)
}

/// Map a Stata time display format (e.g., `%tm`, `%tq`, `%td`, `%tw`, `%th`, `%ty`)
/// to the single-character `r(unit1)` returned by `tsset` / `xtset`.
fn stata_time_unit_from_fmt(fmt: &str) -> &'static str {
    let f = fmt.trim().to_ascii_lowercase();
    if f.starts_with("%tm") {
        "m"
    } else if f.starts_with("%tq") {
        "q"
    } else if f.starts_with("%td") || f.starts_with("%d") {
        "d"
    } else if f.starts_with("%tw") {
        "w"
    } else if f.starts_with("%th") {
        "h"
    } else if f.starts_with("%ty") {
        "y"
    } else if f.starts_with("%tc") {
        "c"
    } else {
        "."
    }
}

fn is_valid_stata_varname(name: &str) -> bool {
    let mut chars = name.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !(first == '_' || first.is_alphabetic()) {
        return false;
    }
    chars.all(|c| c == '_' || c.is_alphanumeric())
}

impl Interpreter {
    /// `[R] xi [, prefix(stub) noomit] [terms] [: command]`
    pub(super) fn exec_xi(&mut self, rest: &str, has_colon_cmd: bool, quiet: bool) -> Result<Flow, String> {
        let (xi_part, prefix_cmd) = if has_colon_cmd {
            ("", Some(rest.trim()))
        } else if let Some(pos) = find_top_level_char(rest, ':') {
            (rest[..pos].trim(), Some(rest[pos + 1..].trim()))
        } else {
            (rest.trim(), None)
        };
        let (terms_part, opts_part) = split_comma(xi_part);
        let mut prefix = "_I".to_string();
        let mut noomit = false;
        if !opts_part.is_empty() {
            for tok in split_option_tokens(opts_part) {
                let t = tok.trim();
                let tl = t.to_ascii_lowercase();
                if tl == "noomit" {
                    noomit = true;
                } else if let Some(open) = t.find('(') {
                    if t.ends_with(')') {
                        let oname = t[..open].trim().to_ascii_lowercase();
                        let oval = t[open + 1..t.len() - 1].trim();
                        if oname.len() >= 4 && "prefix".starts_with(&oname) {
                            prefix = strip_quotes(oval).to_string();
                        } else {
                            return Err(rc_err(198, format!("option {oname} not allowed")));
                        }
                    }
                } else if !t.is_empty() {
                    return Err(rc_err(198, format!("option {t} not allowed")));
                }
            }
        }

        // Helper to expand a single `i.varname` token into generated indicator variable names.
        let expand_i_var = |ds: &mut Dataset, raw_var: &str| -> Result<Vec<String>, String> {
            let col = ds.column_index(raw_var)?;
            let var_name = ds.variables[col].name.clone();
            let is_str = matches!(
                ds.variables[col].storage_type,
                VariableType::FixedString(_) | VariableType::LongString
            );
            let n = ds.row_count();

            // Check `char varname[omit]` (and `_dta[omit]`).
            let char_omit = ds
                .characteristics
                .iter()
                .rev()
                .find(|c| {
                    c.name().eq_ignore_ascii_case("omit")
                        && matches!(
                            c.target(),
                            dta::stata::dta::characteristic::CharacteristicTarget::Variable(v)
                                if v == &var_name
                        )
                })
                .map(|c| c.value().trim().to_string());

            let stub: String = var_name.chars().take(12).collect();
            let drop_prefix = format!("{prefix}{stub}_");
            // Drop any existing indicator variables with the same prefix+stub_
            let existing: Vec<String> = ds
                .variables
                .iter()
                .filter(|v| v.name.starts_with(&drop_prefix))
                .map(|v| v.name.clone())
                .collect();
            for ex in &existing {
                let _ = ds.drop_variable(ex);
            }
            let col = ds.column_index(&var_name)?;

            let mut created = Vec::new();
            if is_str {
                let mut uniq: Vec<String> = Vec::new();
                for r in 0..n {
                    if let Cell::String(s) = &ds.rows[r][col] {
                        if !s.is_empty() && !uniq.contains(s) {
                            uniq.push(s.clone());
                        }
                    }
                }
                uniq.sort();
                let omit_idx = if noomit {
                    None
                } else if let Some(ref ov) = char_omit {
                    uniq.iter().position(|s| s == ov).or(Some(0))
                } else {
                    Some(0)
                };
                for (i, level) in uniq.iter().enumerate() {
                    if omit_idx == Some(i) {
                        continue;
                    }
                    let new_name = format!("{prefix}{stub}_{}", i + 1);
                    let mut vals = Vec::with_capacity(n);
                    for r in 0..n {
                        match &ds.rows[r][col] {
                            Cell::String(s) if !s.is_empty() => {
                                vals.push(Cell::Number(if s == level { 1.0 } else { 0.0 }));
                            }
                            _ => vals.push(Cell::Missing),
                        }
                    }
                    ds.add_variable(new_name.clone(), VariableType::Byte, vals)?;
                    if let Ok(nc) = ds.column_index(&new_name) {
                        ds.variables[nc].label = format!("{var_name}=={level}");
                    }
                    created.push(new_name);
                }
            } else {
                let mut uniq: Vec<f64> = Vec::new();
                for r in 0..n {
                    if let Some(v) = ds.rows[r][col].as_number() {
                        if !uniq.contains(&v) {
                            uniq.push(v);
                        }
                    }
                }
                uniq.sort_by(|a, b| a.total_cmp(b));
                let use_values = !uniq.is_empty()
                    && uniq.iter().all(|&v| v >= 0.0 && v.fract() == 0.0 && v <= 999_999.0);
                let omit_val = char_omit.as_deref().and_then(|s| s.parse::<f64>().ok());
                let omit_idx = if noomit {
                    None
                } else if let Some(ov) = omit_val {
                    uniq.iter().position(|&v| (v - ov).abs() < 1e-12).or(Some(0))
                } else {
                    Some(0)
                };
                for (i, &level) in uniq.iter().enumerate() {
                    if omit_idx == Some(i) {
                        continue;
                    }
                    let suffix = if use_values {
                        format!("{}", level as i64)
                    } else {
                        format!("{}", i + 1)
                    };
                    let new_name = format!("{prefix}{stub}_{suffix}");
                    let mut vals = Vec::with_capacity(n);
                    for r in 0..n {
                        match ds.rows[r][col].as_number() {
                            Some(v) => {
                                vals.push(Cell::Number(if (v - level).abs() < 1e-12 {
                                    1.0
                                } else {
                                    0.0
                                }));
                            }
                            None => vals.push(Cell::Missing),
                        }
                    }
                    ds.add_variable(new_name.clone(), VariableType::Byte, vals)?;
                    if let Ok(nc) = ds.column_index(&new_name) {
                        ds.variables[nc].label = format!("{var_name}=={}", format_stata_number(level));
                    }
                    created.push(new_name);
                }
            }
            Ok(created)
        };

        // Helper to expand `i.v1*i.v2` (or `i.v1*v2` / `v1*i.v2`) into main effects + Stata-named
        // interaction indicators (`{prefix}{v1_3}X{v2_3}_{suf1}_{suf2}`).
        let expand_star = |ds: &mut Dataset, tok: &str| -> Result<Vec<String>, String> {
            let parts: Vec<&str> = tok.split('*').collect();
            if parts.len() != 2 {
                return Ok(vec![tok.to_string()]);
            }
            let p0 = parts[0];
            let p1 = parts[1];
            let p0_is_i = p0.to_ascii_lowercase().starts_with("i.");
            let p1_is_i = p1.to_ascii_lowercase().starts_with("i.");
            if !p0_is_i && !p1_is_i {
                return Ok(vec![tok.to_string()]);
            }
            let v0_base = if p0_is_i { &p0[2..] } else { p0 };
            let v1_base = if p1_is_i { &p1[2..] } else { p1 };
            let v0_col = ds.column_index(v0_base)?;
            let v1_col = ds.column_index(v1_base)?;
            let v0_full = ds.variables[v0_col].name.clone();
            let v1_full = ds.variables[v1_col].name.clone();
            let vars0 = if p0_is_i {
                expand_i_var(ds, &v0_full)?
            } else {
                vec![v0_full.clone()]
            };
            let vars1 = if p1_is_i {
                expand_i_var(ds, &v1_full)?
            } else {
                vec![v1_full.clone()]
            };
            let stub0: String = v0_full.chars().take(3).collect();
            let stub1: String = v1_full.chars().take(3).collect();
            let inter_prefix = format!("{prefix}{stub0}X{stub1}_");
            let existing: Vec<String> = ds
                .variables
                .iter()
                .filter(|v| v.name.starts_with(&inter_prefix))
                .map(|v| v.name.clone())
                .collect();
            for ex in &existing {
                let _ = ds.drop_variable(ex);
            }
            let n = ds.row_count();
            let mut out = Vec::new();
            out.extend(vars0.iter().cloned());
            out.extend(vars1.iter().cloned());
            for v0 in &vars0 {
                let suf0 = if p0_is_i {
                    v0.rsplit('_').next().unwrap_or(v0)
                } else {
                    ""
                };
                for v1 in &vars1 {
                    let suf1 = if p1_is_i {
                        v1.rsplit('_').next().unwrap_or(v1)
                    } else {
                        ""
                    };
                    let inter_name = if p0_is_i && p1_is_i {
                        format!("{prefix}{stub0}X{stub1}_{suf0}_{suf1}")
                    } else if p0_is_i {
                        format!("{prefix}{stub0}X{stub1}_{suf0}")
                    } else {
                        format!("{prefix}{stub0}X{stub1}_{suf1}")
                    };
                    let inter_name: String = inter_name.chars().take(32).collect();
                    let c0 = ds.column_index(v0)?;
                    let c1 = ds.column_index(v1)?;
                    let mut vals = Vec::with_capacity(n);
                    for r in 0..n {
                        match (ds.rows[r][c0].as_number(), ds.rows[r][c1].as_number()) {
                            (Some(a), Some(b)) => vals.push(Cell::Number(a * b)),
                            _ => vals.push(Cell::Missing),
                        }
                    }
                    let _ = ds.drop_variable(&inter_name);
                    ds.add_variable(inter_name.clone(), VariableType::Double, vals)?;
                    out.push(inter_name);
                }
            }
            Ok(out)
        };

        if let Some(cmd_str) = prefix_cmd {
            // Expand `i.var` and `i.v1*i.v2` tokens in `cmd_str` before executing it.
            let mut out_tokens = Vec::new();
            for tok in cmd_str.split_whitespace() {
                let lower = tok.to_ascii_lowercase();
                if tok.contains('*') && (lower.starts_with("i.") || lower.contains("*i.")) {
                    let ds = self
                        .dataset
                        .as_mut()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let created = expand_star(ds, tok)?;
                    out_tokens.extend(created);
                } else if lower.starts_with("i.") && !tok.contains('*') && !tok.contains('|') {
                    let vname = &tok[2..];
                    let ds = self
                        .dataset
                        .as_mut()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let created = expand_i_var(ds, vname)?;
                    out_tokens.extend(created);
                } else {
                    out_tokens.push(tok.to_string());
                }
            }
            let expanded = out_tokens.join(" ");
            return self.exec_command_line(&expanded, quiet);
        }

        for tok in terms_part.split_whitespace() {
            let lower = tok.to_ascii_lowercase();
            if tok.contains('*') && (lower.starts_with("i.") || lower.contains("*i.")) {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let _ = expand_star(ds, tok)?;
            } else if lower.starts_with("i.") && !tok.contains('*') && !tok.contains('|') {
                let vname = &tok[2..];
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let _ = expand_i_var(ds, vname)?;
            }
        }
        Ok(Flow::Normal)
    }
}
