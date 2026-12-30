use super::state::{
    cells_equal, current_tc_seconds, flongsep_m0_path, flongsep_sub_path, is_ds_row_incomplete,
};
use super::*;
use crate::output::println;

fn extract_passive_replace_target(cmd: &str) -> Option<String> {
    let mut s = cmd.trim();
    loop {
        if let Some(colon_pos) = find_top_level_char(s, ':') {
            let prefix = s[..colon_pos].trim().to_ascii_lowercase();
            let pword = split_word(&prefix).0;
            if matches!(
                pword,
                "quietly" | "qui" | "quie" | "quiet" | "noisily" | "noi" | "capture" | "cap"
            ) {
                s = s[colon_pos + 1..].trim();
                continue;
            }
        }
        let (w, rest) = split_word(s);
        let wl = w.to_ascii_lowercase();
        if matches!(
            wl.as_str(),
            "quietly" | "qui" | "quie" | "quiet" | "noisily" | "noi" | "capture" | "cap"
        ) {
            s = rest.trim();
            continue;
        }
        if wl == "replace" || (wl.len() >= 3 && "replace".starts_with(&wl)) {
            let (vname, _) = split_word(rest.trim());
            let vclean = vname.split('=').next().unwrap_or("").trim().to_string();
            if !vclean.is_empty() {
                return Some(vclean);
            }
        }
        return None;
    }
}

impl Interpreter {
    pub(super) fn eval_expr_for_row(
        &self,
        ds: &Dataset,
        row: usize,
        expr: &str,
    ) -> Result<Cell, String> {
        let env = self.row_env(ds, row);
        crate::expression::evaluate(expr, &env)
    }

    pub(super) fn exec_mi_set(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after) = split_word(trimmed);
        // Handle `mi set M = #`, `mi set M += #`, `mi set M -= #`
        if first == "M" {
            return self.exec_mi_set_m_upper(after.trim(), quiet);
        }
        // Handle `mi set m -= (numlist)`
        if first == "m" {
            return self.exec_mi_set_m_lower(after.trim(), quiet);
        }
        let style = match first.to_ascii_lowercase().as_str() {
            "wide" => MiStyle::Wide,
            "mlong" => MiStyle::Mlong,
            "flong" => MiStyle::Flong,
            "flongsep" => {
                let (name_part, opts) = split_comma(after.trim());
                let name = strip_quotes(name_part.trim())
                    .strip_suffix(".dta")
                    .unwrap_or(strip_quotes(name_part.trim()))
                    .to_string();
                if name.is_empty() {
                    return Err(rc_err(198, "mi set flongsep requires a name"));
                }
                let mut replace = false;
                for o in split_option_tokens(opts) {
                    if o.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else {
                        return Err(rc_err(198, format!("option {o} not allowed")));
                    }
                }
                let m0p = flongsep_m0_path(&self.cwd, &name);
                if m0p.exists() && !replace {
                    return Err(rc_err(
                        602,
                        format!("file {} already exists", m0p.display()),
                    ));
                }
                MiStyle::Flongsep(name)
            }
            other => {
                return Err(rc_err(
                    198,
                    format!(
                    "mi set style '{other}' is not supported (use wide, mlong, flong, or flongsep)"
                ),
                ))
            }
        };
        if self.mi.is_set() {
            return Err(rc_err(
                198,
                "data already mi set; use mi convert to change style",
            ));
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n = ds.row_count();
        if ds.variable_index("_mi_miss").is_none() {
            ds.add_variable(
                "_mi_miss".to_string(),
                VariableType::Byte,
                vec![Cell::Number(0.0); n],
            )?;
        }
        if matches!(style, MiStyle::Mlong | MiStyle::Flong) && ds.variable_index("_mi_m").is_none()
        {
            ds.add_variable(
                "_mi_m".to_string(),
                VariableType::Long,
                vec![Cell::Number(0.0); n],
            )?;
        }
        if matches!(
            style,
            MiStyle::Mlong | MiStyle::Flong | MiStyle::Flongsep(_)
        ) && ds.variable_index("_mi_id").is_none()
        {
            let ids: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
            ds.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
        }
        self.mi.reset();
        self.mi.style = Some(style.clone());
        self.mi.m_count = 0;
        self.mi.n_orig = n;
        self.touch_mi_update();
        if let MiStyle::Flongsep(name) = style {
            self.save_flongsep_m0(&name)?;
            if !quiet {
                println!("(file {name}.dta created)");
            }
        }
        Ok(())
    }

    fn exec_mi_set_m_upper(&mut self, expr: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let cur_m = self.detect_mi_m_count();
        let trimmed = expr.trim();
        let target_m: usize = if let Some(rhs) = trimmed.strip_prefix("+=") {
            let add: usize = rhs
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid mi set M += {rhs}")))?;
            cur_m + add
        } else if let Some(rhs) = trimmed.strip_prefix("-=") {
            let sub: usize = rhs
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid mi set M -= {rhs}")))?;
            if sub > cur_m {
                return Err(rc_err(
                    198,
                    format!("cannot subtract {sub} from M = {cur_m}"),
                ));
            }
            cur_m - sub
        } else if let Some(rhs) = trimmed.strip_prefix('=') {
            rhs.trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid mi set M = {rhs}")))?
        } else {
            return Err(rc_err(
                198,
                format!("invalid mi set M syntax: mi set M {trimmed}"),
            ));
        };

        if target_m == cur_m {
            if !quiet {
                println!("(M = {cur_m})");
            }
            return Ok(());
        }

        if target_m > cur_m {
            let add_n = target_m - cur_m;
            let mut imp_pas = self.mi.imputed_vars.clone();
            for v in &self.mi.passive_vars {
                if !imp_pas.contains(v) {
                    imp_pas.push(v.clone());
                }
            }
            match style {
                MiStyle::Wide => {
                    let ds = self.dataset.as_mut().unwrap();
                    for m in (cur_m + 1)..=target_m {
                        for vname in &imp_pas {
                            if let Some(c) = ds.variable_index(vname) {
                                let stype = ds.variables[c].storage_type;
                                let vals: Vec<Cell> =
                                    ds.rows.iter().map(|r| r[c].clone()).collect();
                                ds.add_variable(format!("_{m}_{vname}"), stype, vals)?;
                            }
                        }
                    }
                }
                MiStyle::Flong | MiStyle::Mlong => {
                    let m0 = self.extract_mi_m0_dataset()?;
                    let ds = self.dataset.as_mut().unwrap();
                    let m_col = ds.column_index("_mi_m")?;
                    let miss_col = ds.column_index("_mi_miss")?;
                    for m in (cur_m + 1)..=target_m {
                        for r in &m0.rows {
                            if style == MiStyle::Mlong
                                && r[miss_col].as_number().unwrap_or(0.0) == 0.0
                            {
                                continue;
                            }
                            let mut nr = r.clone();
                            nr[m_col] = Cell::Number(m as f64);
                            nr[miss_col] = Cell::Missing;
                            ds.rows.push(nr);
                        }
                    }
                }
                MiStyle::Flongsep(ref name) => {
                    let m0 = self.extract_mi_m0_dataset()?;
                    for m in (cur_m + 1)..=target_m {
                        self.write_flongsep_sub(name, m, m0.clone())?;
                    }
                    self.mi.m_count = target_m;
                    self.touch_mi_update();
                    self.save_flongsep_m0(name)?;
                }
            }
            self.mi.m_count = target_m;
            if !matches!(style, MiStyle::Flongsep(_)) {
                self.touch_mi_update();
            }
            if !quiet {
                let word = if add_n == 1 {
                    "imputation"
                } else {
                    "imputations"
                };
                println!("({add_n} {word} added; M = {target_m})");
            }
        } else {
            let drop_n = cur_m - target_m;
            match style {
                MiStyle::Wide => {
                    let ds = self.dataset.as_mut().unwrap();
                    let drop_names: Vec<String> = ds
                        .variables
                        .iter()
                        .filter_map(|v| {
                            let (m, _) = parse_wide_var(&v.name)?;
                            if m > target_m {
                                Some(v.name.clone())
                            } else {
                                None
                            }
                        })
                        .collect();
                    for nm in drop_names {
                        let _ = ds.drop_variable(&nm);
                    }
                }
                MiStyle::Flong | MiStyle::Mlong => {
                    let ds = self.dataset.as_mut().unwrap();
                    let m_col = ds.column_index("_mi_m")?;
                    ds.rows.retain(|r| {
                        let mv = r[m_col].as_number().unwrap_or(0.0).round() as usize;
                        mv <= target_m
                    });
                }
                MiStyle::Flongsep(ref name) => {
                    for m in (target_m + 1)..=cur_m {
                        let p = flongsep_sub_path(&self.cwd, name, m);
                        let _ = std::fs::remove_file(p);
                    }
                    self.mi.m_count = target_m;
                    self.touch_mi_update();
                    self.save_flongsep_m0(name)?;
                }
            }
            self.mi.m_count = target_m;
            if !matches!(style, MiStyle::Flongsep(_)) {
                self.touch_mi_update();
            }
            if !quiet {
                let word = if drop_n == 1 {
                    "imputation"
                } else {
                    "imputations"
                };
                println!("({drop_n} {word} dropped; M = {target_m})");
            }
        }
        Ok(())
    }

    fn exec_mi_set_m_lower(&mut self, expr: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let cur_m = self.detect_mi_m_count();
        let rhs = expr
            .trim()
            .strip_prefix("-=")
            .ok_or_else(|| rc_err(198, format!("invalid mi set m syntax: mi set m {expr}")))?
            .trim();
        let inner = rhs
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .unwrap_or(rhs);
        let to_drop = parse_mi_numlist(inner, cur_m)?;
        if to_drop.contains(&0) {
            return Err(rc_err(198, "cannot drop m = 0"));
        }
        let keep: Vec<usize> = (1..=cur_m).filter(|m| !to_drop.contains(m)).collect();
        let new_m = keep.len();
        let mut remap: HashMap<usize, usize> = HashMap::new();
        for (idx, &old_m) in keep.iter().enumerate() {
            remap.insert(old_m, idx + 1);
        }
        match style {
            MiStyle::Wide => {
                let ds = self.dataset.as_mut().unwrap();
                let drop_names: Vec<String> = ds
                    .variables
                    .iter()
                    .filter_map(|v| {
                        let (m, _) = parse_wide_var(&v.name)?;
                        if to_drop.contains(&m) {
                            Some(v.name.clone())
                        } else {
                            None
                        }
                    })
                    .collect();
                for nm in drop_names {
                    let _ = ds.drop_variable(&nm);
                }
                // Rename surviving wide vars sequentially to _1_.._new_m_
                let renames: Vec<(usize, String)> = ds
                    .variables
                    .iter()
                    .enumerate()
                    .filter_map(|(c, v)| {
                        let (old_m, base) = parse_wide_var(&v.name)?;
                        let &nm = remap.get(&old_m)?;
                        if nm != old_m {
                            Some((c, format!("_{nm}_{base}")))
                        } else {
                            None
                        }
                    })
                    .collect();
                for (c, new_name) in renames {
                    ds.variables[c].name = new_name;
                }
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let ds = self.dataset.as_mut().unwrap();
                let m_col = ds.column_index("_mi_m")?;
                let mut new_rows = Vec::with_capacity(ds.row_count());
                for mut row in ds.rows.drain(..) {
                    let mv = row[m_col].as_number().unwrap_or(0.0).round() as usize;
                    if mv == 0 {
                        new_rows.push(row);
                    } else if let Some(&nm) = remap.get(&mv) {
                        row[m_col] = Cell::Number(nm as f64);
                        new_rows.push(row);
                    }
                }
                ds.rows = new_rows;
            }
            MiStyle::Flongsep(ref name) => {
                // Read surviving datasets into memory or stage via temp names
                let mut kept_ds = Vec::with_capacity(keep.len());
                for &old_m in &keep {
                    kept_ds.push(self.read_flongsep_sub(name, old_m)?);
                }
                for m in 1..=cur_m {
                    let p = flongsep_sub_path(&self.cwd, name, m);
                    let _ = std::fs::remove_file(p);
                }
                for (idx, ds_sub) in kept_ds.into_iter().enumerate() {
                    self.write_flongsep_sub(name, idx + 1, ds_sub)?;
                }
                self.mi.m_count = new_m;
                self.touch_mi_update();
                self.save_flongsep_m0(name)?;
            }
        }
        self.mi.m_count = new_m;
        if !matches!(style, MiStyle::Flongsep(_)) {
            self.touch_mi_update();
        }
        if !quiet {
            let n_drop = to_drop.len();
            let word = if n_drop == 1 {
                "imputation"
            } else {
                "imputations"
            };
            println!("({n_drop} {word} dropped; M = {new_m})");
        }
        Ok(())
    }

    pub(super) fn exec_mi_register(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let (kind_word, vars_str) = split_word(rest.trim());
        let kind = kind_word.to_ascii_lowercase();
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, vars_str.trim())?;
        let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        for name in &names {
            if is_mi_system_var(name) {
                return Err(rc_err(
                    198,
                    format!("may not register mi system variable {name}"),
                ));
            }
            if matches!(style, MiStyle::Wide) && is_wide_imp_var(name) {
                return Err(rc_err(
                    198,
                    format!("may not register wide variable {name}"),
                ));
            }
            if matches!(kind.as_str(), "imputed" | "imp" | "passive" | "pas") && name.len() > 29 {
                return Err(rc_err(
                    198,
                    format!(
                        "{name}: name too long (max 29 characters for imputed/passive variables)"
                    ),
                ));
            }
            if matches!(style, MiStyle::Flongsep(_)) && name.len() > 29 {
                return Err(rc_err(
                    198,
                    format!("{name}: name too long (max 29 characters in flongsep style)"),
                ));
            }
        }
        let m_count = self.detect_mi_m_count();
        match kind.as_str() {
            "imputed" | "imp" => {
                for name in &names {
                    if self.mi.regular_vars.contains(name) {
                        return Err(rc_err(198, format!("{name} already registered as regular")));
                    }
                    self.mi.passive_vars.retain(|v| v != name);
                    if !self.mi.imputed_vars.contains(name) {
                        self.mi.imputed_vars.push(name.clone());
                    }
                }
                let ds = self.dataset.as_mut().unwrap();
                if matches!(style, MiStyle::Wide) && m_count > 0 {
                    for name in &names {
                        if let Some(c) = ds.variable_index(name) {
                            let stype = ds.variables[c].storage_type;
                            let vals: Vec<Cell> = ds.rows.iter().map(|r| r[c].clone()).collect();
                            for m in 1..=m_count {
                                let wn = format!("_{m}_{name}");
                                if ds.variable_index(&wn).is_none() {
                                    ds.add_variable(wn, stype, vals.clone())?;
                                }
                            }
                        }
                    }
                }
                if let Some(miss_col) = ds.variable_index("_mi_miss") {
                    let m_col_opt = ds.variable_index("_mi_m");
                    let imp_cols: Vec<usize> = self
                        .mi
                        .imputed_vars
                        .iter()
                        .filter_map(|v| ds.variable_index(v))
                        .collect();
                    for row in &mut ds.rows {
                        if let Some(mc) = m_col_opt {
                            if row[mc].as_number().unwrap_or(0.0) != 0.0 {
                                continue;
                            }
                        }
                        if imp_cols.iter().any(|&c| is_soft_missing(&row[c])) {
                            row[miss_col] = Cell::Number(1.0);
                        }
                    }
                }
                self.touch_mi_update();
                if let MiStyle::Flongsep(ref name) = style {
                    self.save_flongsep_m0(name)?;
                }
                let _ = quiet;
                Ok(())
            }
            "passive" | "pas" => {
                for name in &names {
                    if self.mi.regular_vars.contains(name) {
                        return Err(rc_err(198, format!("{name} already registered as regular")));
                    }
                    self.mi.imputed_vars.retain(|v| v != name);
                    if !self.mi.passive_vars.contains(name) {
                        self.mi.passive_vars.push(name.clone());
                    }
                }
                let ds = self.dataset.as_mut().unwrap();
                if matches!(style, MiStyle::Wide) && m_count > 0 {
                    for name in &names {
                        if let Some(c) = ds.variable_index(name) {
                            let stype = ds.variables[c].storage_type;
                            let vals: Vec<Cell> = ds.rows.iter().map(|r| r[c].clone()).collect();
                            for m in 1..=m_count {
                                let wn = format!("_{m}_{name}");
                                if ds.variable_index(&wn).is_none() {
                                    ds.add_variable(wn, stype, vals.clone())?;
                                }
                            }
                        }
                    }
                }
                self.touch_mi_update();
                if let MiStyle::Flongsep(ref name) = style {
                    self.save_flongsep_m0(name)?;
                }
                Ok(())
            }
            "regular" | "reg" => {
                for name in &names {
                    if self.mi.imputed_vars.contains(name) || self.mi.passive_vars.contains(name) {
                        return Err(rc_err(
                            198,
                            format!("{name} already registered as imputed or passive"),
                        ));
                    }
                    if !self.mi.regular_vars.contains(name) {
                        self.mi.regular_vars.push(name.clone());
                    }
                }
                self.touch_mi_update();
                if let MiStyle::Flongsep(ref name) = style {
                    self.save_flongsep_m0(name)?;
                }
                Ok(())
            }
            other => Err(rc_err(198, format!("mi register '{other}' is invalid"))),
        }
    }

    pub(super) fn exec_mi_unregister(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, rest.trim())?;
        let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        for name in &names {
            self.mi.imputed_vars.retain(|v| v != name);
            self.mi.passive_vars.retain(|v| v != name);
            self.mi.regular_vars.retain(|v| v != name);
        }
        if matches!(style, MiStyle::Wide) {
            let ds = self.dataset.as_mut().unwrap();
            let drop_names: Vec<String> = ds
                .variables
                .iter()
                .filter_map(|v| {
                    let (_, base) = parse_wide_var(&v.name)?;
                    if names.iter().any(|n| n == base) {
                        Some(v.name.clone())
                    } else {
                        None
                    }
                })
                .collect();
            for nm in drop_names {
                let _ = ds.drop_variable(&nm);
            }
        }
        self.exec_mi_update(quiet)?;
        Ok(())
    }

    pub(super) fn exec_mi_query(&mut self, quiet: bool) -> Result<(), String> {
        self.r_results.clear();
        let Some(ref style) = self.mi.style else {
            if self.mi.is_flongsep_sub {
                let name = self.mi.flongsep_sub_name.clone().unwrap_or_default();
                let m_val = self.mi.flongsep_sub_m.unwrap_or(0);
                self.r_results
                    .insert("style".to_string(), Cell::String("flongsep sub".to_string()));
                self.r_results
                    .insert("name".to_string(), Cell::String(name.clone()));
                self.r_results
                    .insert("m".to_string(), Cell::Number(m_val as f64));
                if !quiet {
                    println!("data mi set flongsep sub {name}, m = {m_val}");
                }
                return Ok(());
            }
            self.r_results
                .insert("style".to_string(), Cell::String(String::new()));
            if !quiet {
                println!("(data not mi set)");
            }
            return Ok(());
        };
        let style_str = style.as_str().to_string();
        let m_count = self.detect_mi_m_count();
        let upd_secs = self
            .mi
            .last_update
            .map(|ts| (current_tc_seconds() - ts).max(0.0))
            .unwrap_or(0.0);
        self.r_results
            .insert("style".to_string(), Cell::String(style_str.clone()));
        self.r_results
            .insert("update".to_string(), Cell::Number(upd_secs));
        match style {
            MiStyle::Flongsep(name) => {
                self.r_results
                    .insert("name".to_string(), Cell::String(name.clone()));
                self.r_results
                    .insert("M".to_string(), Cell::Number(m_count as f64));
                self.r_results.insert("m".to_string(), Cell::Number(0.0));
                if !quiet {
                    println!("data mi set flongsep {name}, M = {m_count}");
                }
            }
            _ => {
                self.r_results
                    .insert("M".to_string(), Cell::Number(m_count as f64));
                self.r_results.insert(
                    "ivars".to_string(),
                    Cell::String(self.mi.imputed_vars.join(" ")),
                );
                if !quiet {
                    println!("data mi set {style_str}, M = {m_count}");
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_unset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts) = split_comma(rest);
        let mut asis = false;
        for o in split_option_tokens(opts) {
            if o.eq_ignore_ascii_case("asis") {
                asis = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let style = self.assert_mi_set()?;
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if !asis {
            // Per [MI] mi set: rename _mi_* -> mi_* and _{m}_{var} -> {var}_{m}
            let renames: Vec<(usize, String)> = ds
                .variables
                .iter()
                .enumerate()
                .filter_map(|(c, v)| {
                    if let Some(rest_mi) = v.name.strip_prefix("_mi_") {
                        Some((c, format!("mi_{rest_mi}")))
                    } else if matches!(style, MiStyle::Wide) {
                        let (m, base) = parse_wide_var(&v.name)?;
                        Some((c, format!("{base}_{m}")))
                    } else {
                        None
                    }
                })
                .collect();
            for (c, new_name) in renames {
                if ds.variable_index(&new_name).is_none() {
                    ds.variables[c].name = new_name;
                }
            }
        }
        Self::zap_mi_chars(ds);
        self.mi.reset();
        let _ = quiet;
        Ok(())
    }

    pub(super) fn exec_mi_describe(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut detail = false;
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("detail") || o.eq_ignore_ascii_case("det") {
                detail = true;
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let style = self.assert_mi_set()?;
        self.maybe_auto_update(noupdate, quiet)?;
        let style_str = style.as_str().to_string();
        let m_count = self.detect_mi_m_count();
        let ds_m0 = self.extract_mi_m0_dataset()?;
        let n_total = ds_m0.row_count();
        let imp_cols: Vec<usize> = self
            .mi
            .imputed_vars
            .iter()
            .filter_map(|v| ds_m0.variable_index(v))
            .collect();
        let n_incomplete = ds_m0
            .rows
            .iter()
            .filter(|r| is_ds_row_incomplete(&ds_m0, r, &imp_cols))
            .count();
        let n_complete = n_total.saturating_sub(n_incomplete);

        let mut ivar_soft0 = Vec::new();
        let mut ivar_hard0 = Vec::new();
        for v in &self.mi.imputed_vars {
            if let Some(c) = ds_m0.variable_index(v) {
                let s = ds_m0.rows.iter().filter(|r| is_soft_missing(&r[c])).count();
                let h = ds_m0.rows.iter().filter(|r| is_hard_missing(&r[c])).count();
                ivar_soft0.push(s);
                ivar_hard0.push(h);
            } else {
                ivar_soft0.push(0);
                ivar_hard0.push(0);
            }
        }

        let mut pvar_miss0 = Vec::new();
        for v in &self.mi.passive_vars {
            if let Some(c) = ds_m0.variable_index(v) {
                let cnt = ds_m0.rows.iter().filter(|r| r[c].is_missing()).count();
                pvar_miss0.push(cnt);
            } else {
                pvar_miss0.push(0);
            }
        }

        let mut ivar_detail: Vec<Vec<usize>> = vec![Vec::new(); self.mi.imputed_vars.len()];
        let mut pvar_detail: Vec<Vec<usize>> = vec![Vec::new(); self.mi.passive_vars.len()];
        let mut r_m_miss_ivars: Vec<String> = Vec::new();
        let mut r_m_miss_pvars: Vec<String> = Vec::new();
        if detail && m_count > 0 {
            for m in 1..=m_count {
                let comp = self.build_completed_dataset(m)?;
                let mut im_counts = Vec::new();
                for (vi, v) in self.mi.imputed_vars.iter().enumerate() {
                    let cnt = comp
                        .variable_index(v)
                        .map(|c| comp.rows.iter().filter(|r| is_soft_missing(&r[c])).count())
                        .unwrap_or(0);
                    ivar_detail[vi].push(cnt);
                    im_counts.push(cnt.to_string());
                }
                r_m_miss_ivars.push(im_counts.join(" "));
                let mut pm_counts = Vec::new();
                for (vi, v) in self.mi.passive_vars.iter().enumerate() {
                    let cnt = comp
                        .variable_index(v)
                        .map(|c| comp.rows.iter().filter(|r| is_soft_missing(&r[c])).count())
                        .unwrap_or(0);
                    pvar_detail[vi].push(cnt);
                    pm_counts.push(cnt.to_string());
                }
                r_m_miss_pvars.push(pm_counts.join(" "));
            }
        }

        let sys_vars: Vec<String> = self
            .dataset
            .as_ref()
            .map(|d| {
                d.variables
                    .iter()
                    .filter(|v| is_mi_system_var(&v.name))
                    .map(|v| v.name.clone())
                    .collect()
            })
            .unwrap_or_default();
        let unreg_vars: Vec<String> = ds_m0
            .variables
            .iter()
            .filter(|v| {
                !is_mi_system_var(&v.name)
                    && !is_wide_imp_var(&v.name)
                    && !self.mi.imputed_vars.contains(&v.name)
                    && !self.mi.passive_vars.contains(&v.name)
                    && !self.mi.regular_vars.contains(&v.name)
            })
            .map(|v| v.name.clone())
            .collect();

        let upd_secs = self
            .mi
            .last_update
            .map(|ts| (current_tc_seconds() - ts).max(0.0))
            .unwrap_or(0.0);

        self.r_results.clear();
        self.r_results
            .insert("style".to_string(), Cell::String(style_str.clone()));
        self.r_results
            .insert("update".to_string(), Cell::Number(upd_secs));
        self.r_results
            .insert("M".to_string(), Cell::Number(m_count as f64));
        self.r_results
            .insert("N".to_string(), Cell::Number(n_total as f64));
        self.r_results
            .insert("N_complete".to_string(), Cell::Number(n_complete as f64));
        self.r_results.insert(
            "N_incomplete".to_string(),
            Cell::Number(n_incomplete as f64),
        );
        self.r_results.insert(
            "ivars".to_string(),
            Cell::String(self.mi.imputed_vars.join(" ")),
        );
        self.r_results.insert(
            "0_miss_ivars".to_string(),
            Cell::String(
                ivar_soft0
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(" "),
            ),
        );
        self.r_results.insert(
            "0_hard_ivars".to_string(),
            Cell::String(
                ivar_hard0
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(" "),
            ),
        );
        self.r_results.insert(
            "pvars".to_string(),
            Cell::String(self.mi.passive_vars.join(" ")),
        );
        self.r_results.insert(
            "0_miss_pvars".to_string(),
            Cell::String(
                pvar_miss0
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(" "),
            ),
        );
        self.r_results.insert(
            "rvars".to_string(),
            Cell::String(self.mi.regular_vars.join(" ")),
        );
        if detail {
            for (m_idx, s) in r_m_miss_ivars.into_iter().enumerate() {
                self.r_results
                    .insert(format!("{}_miss_ivars", m_idx + 1), Cell::String(s));
            }
            for (m_idx, s) in r_m_miss_pvars.into_iter().enumerate() {
                self.r_results
                    .insert(format!("{}_miss_pvars", m_idx + 1), Cell::String(s));
            }
        }

        if !quiet {
            if let MiStyle::Flongsep(ref name) = style {
                println!("Style: flongsep {name}");
            } else {
                println!("Style: {style_str}");
            }
            println!("Observations:");
            println!("   Complete {:>10}", n_complete);
            println!(
                "   Incomplete {:>8}  (M = {} imputations)",
                n_incomplete, m_count
            );
            println!("   {:-<20}", "");
            println!("   Total {:>13}", n_total);
            println!("Variables:");
            let iv_strs: Vec<String> = self
                .mi
                .imputed_vars
                .iter()
                .enumerate()
                .map(|(i, v)| {
                    let base = if ivar_hard0[i] > 0 {
                        format!("{}+{}", ivar_soft0[i], ivar_hard0[i])
                    } else {
                        format!("{}", ivar_soft0[i])
                    };
                    if detail && m_count > 0 {
                        format!("{v}({base}; {})", format_rle_counts(&ivar_detail[i]))
                    } else {
                        format!("{v}({base})")
                    }
                })
                .collect();
            if iv_strs.is_empty() {
                println!("   Imputed: 0");
            } else {
                println!("   Imputed: {}; {}", iv_strs.len(), iv_strs.join(" "));
            }
            let pv_strs: Vec<String> = self
                .mi
                .passive_vars
                .iter()
                .enumerate()
                .map(|(i, v)| {
                    if detail && m_count > 0 {
                        format!(
                            "{v}({}; {})",
                            pvar_miss0[i],
                            format_rle_counts(&pvar_detail[i])
                        )
                    } else {
                        format!("{v}({})", pvar_miss0[i])
                    }
                })
                .collect();
            if pv_strs.is_empty() {
                println!("   Passive: 0");
            } else {
                println!("   Passive: {}; {}", pv_strs.len(), pv_strs.join(" "));
            }
            if self.mi.regular_vars.is_empty() {
                println!("   Regular: 0");
            } else {
                println!(
                    "   Regular: {}; {}",
                    self.mi.regular_vars.len(),
                    self.mi.regular_vars.join(" ")
                );
            }
            println!("   System:  {}; {}", sys_vars.len(), sys_vars.join(" "));
            if !unreg_vars.is_empty() {
                println!(
                    "   (there are {} unregistered variables; {})",
                    unreg_vars.len(),
                    unreg_vars.join(" ")
                );
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_convert(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noupdate = false;
        let mut clear = false;
        let mut replace = false;
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else if o.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let _ = clear;
        let (style_word, after) = split_word(main.trim());
        let target_style = match style_word.to_ascii_lowercase().as_str() {
            "wide" => MiStyle::Wide,
            "mlong" => MiStyle::Mlong,
            "flong" => MiStyle::Flong,
            "flongsep" => {
                let name = strip_quotes(after.trim())
                    .strip_suffix(".dta")
                    .unwrap_or(strip_quotes(after.trim()))
                    .to_string();
                if name.is_empty() {
                    return Err(rc_err(198, "mi convert flongsep requires a name"));
                }
                let m0p = flongsep_m0_path(&self.cwd, &name);
                if m0p.exists() && !replace {
                    return Err(rc_err(
                        602,
                        format!("file {} already exists", m0p.display()),
                    ));
                }
                MiStyle::Flongsep(name)
            }
            other => {
                return Err(rc_err(
                    198,
                    format!("mi convert style '{other}' is not supported"),
                ))
            }
        };

        self.maybe_auto_update(noupdate, quiet)?;
        let total_m = self.detect_mi_m_count();
        let m0 = self.extract_mi_m0_dataset()?;
        let mut completed: Vec<Dataset> = Vec::with_capacity(total_m);
        for m_num in 1..=total_m {
            completed.push(self.build_completed_dataset(m_num)?);
        }

        // Clean m0 of existing MI helper columns
        let mut base = m0;
        Self::strip_mi_vars_and_chars(&mut base);
        let n_base = base.row_count();
        let mut imp_and_pas = self.mi.imputed_vars.clone();
        for v in &self.mi.passive_vars {
            if !imp_and_pas.contains(v) {
                imp_and_pas.push(v.clone());
            }
        }
        let imp_cols: Vec<usize> = self
            .mi
            .imputed_vars
            .iter()
            .filter_map(|v| base.variable_index(v))
            .collect();
        let miss_flags: Vec<Cell> = base
            .rows
            .iter()
            .map(|r| {
                let is_m = is_ds_row_incomplete(&base, r, &imp_cols);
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
                self.dataset = Some(base);
                self.mi.style = Some(MiStyle::Wide);
                self.mi.m_count = total_m;
                self.touch_mi_update();
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let is_mlong = target_style == MiStyle::Mlong;
                base.add_variable(
                    "_mi_miss".to_string(),
                    VariableType::Byte,
                    miss_flags.clone(),
                )?;
                base.add_variable(
                    "_mi_m".to_string(),
                    VariableType::Long,
                    vec![Cell::Number(0.0); n_base],
                )?;
                let ids: Vec<Cell> = (1..=n_base).map(|i| Cell::Number(i as f64)).collect();
                base.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                let m_col = base.column_index("_mi_m")?;
                let id_col = base.column_index("_mi_id")?;
                let miss_col = base.column_index("_mi_miss")?;
                let base_var_names: Vec<String> =
                    base.variables.iter().map(|v| v.name.clone()).collect();
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for (r_idx, miss_flag) in miss_flags.iter().enumerate().take(n_base) {
                        if is_mlong && miss_flag.as_number().unwrap_or(0.0) == 0.0 {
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
                        new_row[miss_col] = Cell::Missing;
                        base.rows.push(new_row);
                    }
                }
                self.dataset = Some(base);
                self.mi.style = Some(target_style);
                self.mi.m_count = total_m;
                self.touch_mi_update();
            }
            MiStyle::Flongsep(ref name) => {
                base.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                let ids: Vec<Cell> = (1..=n_base).map(|i| Cell::Number(i as f64)).collect();
                base.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                let mut created = vec![format!("{name}.dta")];
                for (m_idx, mut comp) in completed.into_iter().enumerate() {
                    let m_num = m_idx + 1;
                    Self::strip_mi_vars_and_chars(&mut comp);
                    let ids_m: Vec<Cell> = (1..=comp.row_count())
                        .map(|i| Cell::Number(i as f64))
                        .collect();
                    comp.add_variable("_mi_id".to_string(), VariableType::Long, ids_m)?;
                    self.write_flongsep_sub(name, m_num, comp)?;
                    created.push(format!("_{m_num}_{name}.dta"));
                }
                self.dataset = Some(base);
                self.mi.style = Some(MiStyle::Flongsep(name.clone()));
                self.mi.m_count = total_m;
                self.touch_mi_update();
                self.save_flongsep_m0(name)?;
                if !quiet {
                    println!("(files {} created)", created.join(" "));
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_copy(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let newname = strip_quotes(main.trim()).to_string();
        if newname.is_empty() {
            return Err(rc_err(198, "mi copy requires a new name"));
        }
        if newname.ends_with(".dta") {
            return Err(rc_err(198, "newname may not be specified with .dta suffix"));
        }
        let style = self.assert_mi_set()?;
        let new_m0 = flongsep_m0_path(&self.cwd, &newname);
        if new_m0.exists() && !replace {
            return Err(rc_err(
                602,
                format!("file {} already exists", new_m0.display()),
            ));
        }
        match style {
            MiStyle::Flongsep(ref oldname) => {
                let oldname = oldname.clone();
                let m_count = self.detect_mi_m_count();
                // Ensure current flongsep m=0 is saved
                self.save_flongsep_m0(&oldname)?;
                for m in 1..=m_count {
                    let sub = self.read_flongsep_sub(&oldname, m)?;
                    self.write_flongsep_sub(&newname, m, sub)?;
                }
                self.mi.style = Some(MiStyle::Flongsep(newname.clone()));
                self.save_flongsep_m0(&newname)?;
                if !quiet {
                    println!("(copied {oldname} to {newname})");
                }
            }
            _ => {
                self.sync_mi_chars();
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no variables defined"))?;
                ds.to_dta(&new_m0)?;
                self.globals
                    .insert("S_FN".to_string(), new_m0.display().to_string());
                self.data_changed = false;
                if !quiet {
                    println!("file {}.dta saved", newname);
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_erase(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("clear") {
                clear = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let name = strip_quotes(main.trim())
            .strip_suffix(".dta")
            .unwrap_or(strip_quotes(main.trim()))
            .to_string();
        if name.is_empty() {
            return Err(rc_err(198, "mi erase requires a dataset name"));
        }
        // Check if currently loaded
        let cur_fs = self.mi.style.as_ref().and_then(|s| s.flongsep_name());
        if cur_fs == Some(name.as_str()) {
            if !clear {
                return Err(rc_err(
                    4,
                    format!("dataset {name} is in memory; specify clear"),
                ));
            }
            self.dataset = None;
            self.mi.reset();
        }
        let m0p = flongsep_m0_path(&self.cwd, &name);
        if !m0p.exists() {
            return Err(rc_err(601, format!("file {} not found", m0p.display())));
        }
        let mut erased = Vec::new();
        // Check _mi_M from m0 file to know how many subfiles exist
        let m_count = Dataset::from_dta(&m0p)
            .ok()
            .and_then(|ds| {
                super::state::get_ds_char(&ds, "_mi_M").and_then(|s| s.trim().parse::<usize>().ok())
            })
            .unwrap_or(0);
        std::fs::remove_file(&m0p).map_err(|e| format!("mi erase: {e}"))?;
        erased.push(format!("{name}.dta"));
        for m in 1..=m_count {
            let p = flongsep_sub_path(&self.cwd, &name, m);
            if p.exists() {
                std::fs::remove_file(&p).map_err(|e| format!("mi erase: {e}"))?;
                erased.push(format!("_{m}_{name}.dta"));
            }
        }
        // Also erase any extra sequentially numbered subfiles
        let mut extra = m_count + 1;
        loop {
            let p = flongsep_sub_path(&self.cwd, &name, extra);
            if !p.exists() {
                break;
            }
            let _ = std::fs::remove_file(&p);
            erased.push(format!("_{extra}_{name}.dta"));
            extra += 1;
        }
        if !quiet {
            println!("(files {} erased)", erased.join(" "));
        }
        Ok(())
    }

    pub(super) fn exec_mi_varying(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut unreg_only = false;
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("unregistered") || o.eq_ignore_ascii_case("unreg") {
                unreg_only = true;
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let style = self.assert_mi_set()?;
        self.maybe_auto_update(noupdate, quiet)?;
        let m_count = self.detect_mi_m_count();
        let m0 = self.extract_mi_m0_dataset()?;
        let n0 = m0.row_count();
        let imp_cols: Vec<usize> = self
            .mi
            .imputed_vars
            .iter()
            .filter_map(|v| m0.variable_index(v))
            .collect();
        let inc_mask: Vec<bool> = (0..n0)
            .map(|r| is_ds_row_incomplete(&m0, &m0.rows[r], &imp_cols))
            .collect();
        let check_vars: Vec<String> = if !main.trim().is_empty() {
            let cols = expand_varlist_columns(&m0, main.trim())?;
            cols.iter().map(|&c| m0.variables[c].name.clone()).collect()
        } else {
            m0.variables
                .iter()
                .filter(|v| !is_mi_system_var(&v.name) && !is_wide_imp_var(&v.name))
                .map(|v| v.name.clone())
                .collect()
        };

        let mut completed = Vec::with_capacity(m_count);
        for m in 1..=m_count {
            completed.push(self.build_completed_dataset(m)?);
        }

        let mut ivars_nonvar = Vec::new();
        let mut pvars_nonvar = Vec::new();
        let mut uvars_v = Vec::new();
        let mut uvars_sv = Vec::new();
        let mut uvars_ss = Vec::new();

        for vname in &check_vars {
            let Some(c0) = m0.variable_index(vname) else {
                continue;
            };
            let is_i = self.mi.imputed_vars.contains(vname);
            let is_p = self.mi.passive_vars.contains(vname);
            let is_r = self.mi.regular_vars.contains(vname);
            if unreg_only && (is_i || is_p || is_r) {
                continue;
            }
            let mut varies_inc = false;
            let mut varies_comp = false;
            let mut varies_comp_nonsoft = false;
            for comp in &completed {
                let Some(cm) = comp.variable_index(vname) else {
                    continue;
                };
                for r in 0..n0.min(comp.row_count()) {
                    if !cells_equal(&m0.rows[r][c0], &comp.rows[r][cm]) {
                        if inc_mask[r] {
                            varies_inc = true;
                        } else {
                            varies_comp = true;
                            if !is_soft_missing(&m0.rows[r][c0]) {
                                varies_comp_nonsoft = true;
                            }
                        }
                    }
                }
            }
            if is_i && !varies_inc && !varies_comp {
                ivars_nonvar.push(vname.clone());
            } else if is_p && !varies_inc && !varies_comp {
                pvars_nonvar.push(vname.clone());
            } else if !is_i && !is_p && !is_r {
                if varies_comp {
                    if !varies_comp_nonsoft {
                        uvars_sv.push(vname.clone());
                    } else {
                        uvars_ss.push(vname.clone());
                    }
                } else if varies_inc {
                    uvars_v.push(vname.clone());
                }
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("ivars".to_string(), Cell::String(ivars_nonvar.join(" ")));
        self.r_results
            .insert("pvars".to_string(), Cell::String(pvars_nonvar.join(" ")));
        self.r_results
            .insert("uvars_v".to_string(), Cell::String(uvars_v.join(" ")));
        self.r_results
            .insert("uvars_s_v".to_string(), Cell::String(uvars_sv.join(" ")));
        self.r_results
            .insert("uvars_s_s".to_string(), Cell::String(uvars_ss.join(" ")));

        if !quiet {
            let show = |v: &[String]| {
                if v.is_empty() {
                    "(none)".to_string()
                } else {
                    v.join(" ")
                }
            };
            println!("{:>30}   {}", "Possible problem", "Variable names");
            println!("{:-<60}", "");
            if !self.mi.imputed_vars.is_empty() && !unreg_only {
                println!("{:>30}:  {}", "imputed nonvarying", show(&ivars_nonvar));
            }
            if !self.mi.passive_vars.is_empty() && !unreg_only {
                println!("{:>30}:  {}", "passive nonvarying", show(&pvars_nonvar));
            }
            println!("{:>30}:  {}", "unregistered varying", show(&uvars_v));
            if matches!(style, MiStyle::Flong | MiStyle::Flongsep(_)) {
                println!(
                    "{:>30}:  {}",
                    "*unregistered super/varying",
                    show(&uvars_sv)
                );
                println!("{:>30}:  {}", "unregistered super varying", show(&uvars_ss));
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_extract(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let m_num: usize = main.trim().parse().map_err(|_| {
            rc_err(
                198,
                format!("mi extract requires an integer imputation number: {rest}"),
            )
        })?;
        let total_m = self.detect_mi_m_count();
        if m_num > total_m {
            return Err(rc_err(
                125,
                format!("imputation m={m_num} exceeds M={total_m}"),
            ));
        }
        let mut extracted = if m_num == 0 {
            self.extract_mi_m0_dataset()?
        } else {
            self.build_completed_dataset(m_num)?
        };
        Self::strip_mi_vars_and_chars(&mut extracted);
        self.dataset = Some(extracted);
        self.mi.reset();
        self.data_changed = true;
        let _ = quiet;
        Ok(())
    }

    pub(super) fn exec_mi_select(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let tok = main.trim();
        if tok.eq_ignore_ascii_case("init") {
            let _ = self.assert_mi_set()?;
            self.r_results.clear();
            self.r_results.insert(
                "priorcmd".to_string(),
                Cell::String("restore, preserve".to_string()),
            );
            let _ = quiet;
            return Ok(());
        }
        let m_num: usize = tok
            .parse()
            .map_err(|_| rc_err(198, format!("mi select invalid argument: {tok}")))?;
        let total_m = self.detect_mi_m_count();
        if m_num > total_m {
            return Err(rc_err(
                125,
                format!("imputation m={m_num} exceeds M={total_m}"),
            ));
        }
        let mut sel = if m_num == 0 {
            self.extract_mi_m0_dataset()?
        } else {
            self.build_completed_dataset(m_num)?
        };
        let n = sel.row_count();
        if sel.variable_index("_mi_id").is_none() {
            let ids: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
            sel.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
        }
        let drop_names: Vec<String> = sel
            .variables
            .iter()
            .filter(|v| v.name == "_mi_m" || v.name == "_mi_miss" || is_wide_imp_var(&v.name))
            .map(|v| v.name.clone())
            .collect();
        for name in drop_names {
            let _ = sel.drop_variable(&name);
        }
        Self::zap_mi_chars(&mut sel);
        self.dataset = Some(sel);
        self.mi.reset();
        Ok(())
    }

    pub(super) fn exec_mi_misstable(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let _ = self.assert_mi_set()?;
        let (main, options) = split_comma(rest.trim());
        let mut m_num = 0usize;
        let mut exmiss = false;
        let mut pass_opts = Vec::new();
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["m"]) {
                m_num = inner
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid m({inner})")))?;
            } else if o.eq_ignore_ascii_case("exmiss") || o.eq_ignore_ascii_case("exm") {
                exmiss = true;
            } else if o.eq_ignore_ascii_case("nopreserve") {
                // accepted
            } else {
                pass_opts.push(o);
            }
        }
        let (sub_word, _) = split_word(main.trim());
        let sub_lc = sub_word.to_ascii_lowercase();
        let is_sum = sub_lc.len() >= 2 && "summarize".starts_with(&sub_lc);
        if !exmiss && !is_sum {
            pass_opts.push("exok".to_string());
        }
        let ds_m = self.build_completed_dataset(m_num)?;
        let saved_ds = self.dataset.clone();
        self.dataset = Some(ds_m);
        let cmd_rest = if pass_opts.is_empty() {
            main.to_string()
        } else {
            format!("{}, {}", main, pass_opts.join(" "))
        };
        let res = self.exec_misstable(&cmd_rest, quiet);
        self.dataset = saved_ds;
        res
    }

    pub(super) fn exec_mi_passive(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let (opts_part, cmd) = if let Some(colon_pos) = find_top_level_char(rest, ':') {
            let (_, opts) = split_comma(&rest[..colon_pos]);
            (opts.to_string(), rest[colon_pos + 1..].trim())
        } else {
            (String::new(), rest.trim())
        };
        let mut noupdate = false;
        for o in split_option_tokens(&opts_part) {
            if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        if let Some(vclean) = extract_passive_replace_target(cmd) {
            if is_mi_system_var(&vclean) || (style == MiStyle::Wide && is_wide_imp_var(&vclean)) {
                return Err(rc_err(
                    198,
                    format!("variable {vclean} is an MI system variable; cannot use mi passive: replace"),
                ));
            }
            if self.mi.imputed_vars.contains(&vclean) || self.mi.regular_vars.contains(&vclean) {
                return Err(rc_err(
                    198,
                    format!("variable {vclean} is registered as imputed or regular; cannot use mi passive: replace"),
                ));
            }
        }
        let total_m = self.detect_mi_m_count();

        match style {
            MiStyle::Wide => {
                let before_vars: Vec<String> = self
                    .dataset
                    .as_ref()
                    .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                    .unwrap_or_default();
                if !quiet {
                    println!("m=0:");
                }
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
                let targets: Vec<String> = if !new_vars.is_empty() {
                    new_vars
                } else if let Some(vclean) = extract_passive_replace_target(cmd) {
                    if self.mi.imputed_vars.contains(&vclean)
                        || self.mi.regular_vars.contains(&vclean)
                    {
                        return Err(rc_err(
                            198,
                            format!("variable {vclean} is registered as imputed or regular; cannot use mi passive: replace"),
                        ));
                    }
                    if !self.mi.passive_vars.contains(&vclean) {
                        self.mi.passive_vars.push(vclean.clone());
                    }
                    vec![vclean]
                } else {
                    Vec::new()
                };
                if total_m > 0 {
                    let saved_ds = self.dataset.clone();
                    let mut per_m_cols: Vec<(usize, String, VariableType, Vec<Cell>)> = Vec::new();
                    for m_num in 1..=total_m {
                        self.dataset = saved_ds.clone();
                        let mut comp = self.build_completed_dataset(m_num)?;
                        // Drop new targets so generate/egen can recreate them; leave for replace
                        if targets.iter().any(|t| !before_vars.contains(t)) {
                            for t in &targets {
                                let _ = comp.drop_variable(t);
                            }
                        }
                        self.dataset = Some(comp);
                        if !quiet {
                            println!("m={m_num}:");
                        }
                        if let Err(e) = self.exec_command(cmd, quiet) {
                            self.dataset = saved_ds;
                            return Err(e);
                        }
                        if let Some(ds_m) = &self.dataset {
                            for t in &targets {
                                if let Some(col) = ds_m.variable_index(t) {
                                    let stype = ds_m.variables[col].storage_type;
                                    let vals: Vec<Cell> =
                                        ds_m.rows.iter().map(|r| r[col].clone()).collect();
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
                }
                self.touch_mi_update();
                Ok(())
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let is_mlong = style == MiStyle::Mlong;
                let before_vars: Vec<String> = self
                    .dataset
                    .as_ref()
                    .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                    .unwrap_or_default();
                let mut m0 = self.extract_mi_m0_dataset()?;
                let saved_ds = self.dataset.clone();
                self.dataset = Some(m0);
                if !quiet {
                    println!("m=0:");
                }
                if let Err(e) = self.exec_command(cmd, quiet) {
                    self.dataset = saved_ds;
                    return Err(e);
                }
                m0 = self.dataset.take().unwrap();
                let after_vars: Vec<String> = m0.variables.iter().map(|v| v.name.clone()).collect();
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
                let targets: Vec<String> = if !new_vars.is_empty() {
                    new_vars.clone()
                } else if let Some(vclean) = extract_passive_replace_target(cmd) {
                    if self.mi.imputed_vars.contains(&vclean)
                        || self.mi.regular_vars.contains(&vclean)
                    {
                        self.dataset = saved_ds;
                        return Err(rc_err(
                            198,
                            format!("variable {vclean} is registered as imputed or regular; cannot use mi passive: replace"),
                        ));
                    }
                    if !self.mi.passive_vars.contains(&vclean) {
                        self.mi.passive_vars.push(vclean.clone());
                    }
                    vec![vclean]
                } else {
                    Vec::new()
                };
                // Run on each completed m=1..M and write back into long dataset
                let mut completed_updates: Vec<(usize, Dataset)> = Vec::with_capacity(total_m);
                for m_num in 1..=total_m {
                    self.dataset = saved_ds.clone();
                    let mut comp = self.build_completed_dataset(m_num)?;
                    for t in &new_vars {
                        let _ = comp.drop_variable(t);
                    }
                    self.dataset = Some(comp);
                    if !quiet {
                        println!("m={m_num}:");
                    }
                    if let Err(e) = self.exec_command(cmd, quiet) {
                        self.dataset = saved_ds;
                        return Err(e);
                    }
                    completed_updates.push((m_num, self.dataset.take().unwrap()));
                }
                let mut long_ds = saved_ds.unwrap();
                // Add new columns to long_ds
                for nv in &new_vars {
                    if long_ds.variable_index(nv).is_none() {
                        let mc = m0.column_index(nv)?;
                        let stype = m0.variables[mc].storage_type;
                        long_ds.add_variable(
                            nv.clone(),
                            stype,
                            vec![Cell::Missing; long_ds.row_count()],
                        )?;
                    }
                }
                let m_col = long_ds.column_index("_mi_m")?;
                let id_col = long_ds.column_index("_mi_id")?;
                let miss_col = long_ds.column_index("_mi_miss")?;
                // Copy m=0 target values
                let m0_id_col = m0.column_index("_mi_id")?;
                let mut m0_by_id: HashMap<i64, usize> = HashMap::new();
                for r in 0..m0.row_count() {
                    let id = m0.rows[r][m0_id_col].as_number().unwrap_or(0.0).round() as i64;
                    m0_by_id.insert(id, r);
                }
                let mut comp_maps: HashMap<usize, (Dataset, HashMap<i64, usize>)> = HashMap::new();
                for (m_num, cds) in completed_updates {
                    let cid = cds.column_index("_mi_id")?;
                    let mut mp = HashMap::new();
                    for r in 0..cds.row_count() {
                        let id = cds.rows[r][cid].as_number().unwrap_or(0.0).round() as i64;
                        mp.insert(id, r);
                    }
                    comp_maps.insert(m_num, (cds, mp));
                }
                for r in 0..long_ds.row_count() {
                    let mv = long_ds.rows[r][m_col].as_number().unwrap_or(0.0).round() as usize;
                    let id = long_ds.rows[r][id_col].as_number().unwrap_or(0.0).round() as i64;
                    if mv == 0 {
                        if let Some(&r0) = m0_by_id.get(&id) {
                            for t in &targets {
                                if let (Some(dc), Some(sc)) =
                                    (long_ds.variable_index(t), m0.variable_index(t))
                                {
                                    long_ds.rows[r][dc] = m0.rows[r0][sc].clone();
                                }
                            }
                        }
                    } else if let Some((cds, mp)) = comp_maps.get(&mv) {
                        if is_mlong {
                            let is_inc = m0_by_id
                                .get(&id)
                                .map(|&r0| m0.rows[r0][miss_col].as_number().unwrap_or(0.0) == 1.0)
                                .unwrap_or(true);
                            if !is_inc {
                                continue;
                            }
                        }
                        if let Some(&cr) = mp.get(&id) {
                            for t in &targets {
                                if let (Some(dc), Some(sc)) =
                                    (long_ds.variable_index(t), cds.variable_index(t))
                                {
                                    long_ds.rows[r][dc] = cds.rows[cr][sc].clone();
                                }
                            }
                        }
                    }
                }
                self.dataset = Some(long_ds);
                self.touch_mi_update();
                Ok(())
            }
            MiStyle::Flongsep(ref name) => {
                let name = name.clone();
                let before_vars: Vec<String> = self
                    .dataset
                    .as_ref()
                    .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                    .unwrap_or_default();
                if !quiet {
                    println!("m=0:");
                }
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
                let saved_m0 = self.dataset.clone();
                if let Some(vclean) = extract_passive_replace_target(cmd) {
                    if new_vars.is_empty() {
                        if self.mi.imputed_vars.contains(&vclean)
                            || self.mi.regular_vars.contains(&vclean)
                        {
                            return Err(rc_err(
                                198,
                                format!("variable {vclean} is registered as imputed or regular; cannot use mi passive: replace"),
                            ));
                        }
                        if !self.mi.passive_vars.contains(&vclean) {
                            self.mi.passive_vars.push(vclean);
                        }
                    }
                }
                for m_num in 1..=total_m {
                    let sub = self.read_flongsep_sub(&name, m_num)?;
                    self.dataset = Some(sub);
                    if !quiet {
                        println!("m={m_num}:");
                    }
                    if let Err(e) = self.exec_command(cmd, quiet) {
                        self.dataset = saved_m0;
                        return Err(e);
                    }
                    let updated_sub = self.dataset.take().unwrap();
                    self.write_flongsep_sub(&name, m_num, updated_sub)?;
                }
                self.dataset = saved_m0;
                self.touch_mi_update();
                self.save_flongsep_m0(&name)?;
                Ok(())
            }
        }
    }

    pub(super) fn exec_mi_rename(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let toks = split_names(main.trim());
        if toks.len() != 2 {
            return Err(rc_err(198, "mi rename requires oldname and newname"));
        }
        let (oldname, newname) = (&toks[0], &toks[1]);
        let style = self.assert_mi_set()?;
        self.maybe_auto_update(noupdate, quiet)?;
        if is_mi_system_var(oldname) || is_mi_system_var(newname) {
            return Err(rc_err(198, "may not rename mi system variables"));
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let col = ds.column_index(oldname)?;
        if ds.variable_index(newname).is_some() {
            return Err(rc_err(110, format!("variable {newname} already defined")));
        }
        ds.variables[col].name = newname.clone();
        if matches!(style, MiStyle::Wide) {
            let renames: Vec<(usize, String)> = ds
                .variables
                .iter()
                .enumerate()
                .filter_map(|(c, v)| {
                    let (m, base) = parse_wide_var(&v.name)?;
                    if base == oldname {
                        Some((c, format!("_{m}_{newname}")))
                    } else {
                        None
                    }
                })
                .collect();
            for (c, wn) in renames {
                ds.variables[c].name = wn;
            }
        } else if let MiStyle::Flongsep(ref name) = style {
            let name = name.clone();
            let m_count = self.detect_mi_m_count();
            for m in 1..=m_count {
                let mut sub = self.read_flongsep_sub(&name, m)?;
                if let Some(sc) = sub.variable_index(oldname) {
                    sub.variables[sc].name = newname.clone();
                    self.write_flongsep_sub(&name, m, sub)?;
                }
            }
        }
        for list in [
            &mut self.mi.imputed_vars,
            &mut self.mi.passive_vars,
            &mut self.mi.regular_vars,
        ] {
            for v in list.iter_mut() {
                if v == oldname {
                    *v = newname.clone();
                }
            }
        }
        self.touch_mi_update();
        if let MiStyle::Flongsep(ref name) = style {
            self.save_flongsep_m0(name)?;
        }
        Ok(())
    }

    pub(super) fn exec_mi_replace0(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let using_pos = find_using_keyword(main)
            .ok_or_else(|| rc_err(198, "mi replace0 requires 'using filename'"))?;
        let fname_raw = strip_quotes(main[using_pos + 5..].trim());
        let mut path = self.resolve_path(fname_raw)?;
        if path.extension().is_none() {
            path.set_extension("dta");
        }
        let mut id_vars = Vec::new();
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["id"]) {
                id_vars = split_names(&inner);
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        if id_vars.is_empty() {
            return Err(rc_err(198, "mi replace0 requires option id(varlist)"));
        }
        // Current dataset in memory is the modified m=0 data
        let mut new_m0 = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        Self::strip_mi_vars_and_chars(&mut new_m0);

        // Load original MI dataset from disk
        let orig_ds = Dataset::from_dta(&path)?;
        let saved_mi = self.mi.clone();
        self.hydrate_mi_from_characteristics(&orig_ds);
        let orig_style = self.mi.style.clone().unwrap_or(MiStyle::Wide);
        let orig_m = self.detect_mi_m_count();
        let saved_cur = self.dataset.clone();
        self.dataset = Some(orig_ds);
        let orig_m0 = self.extract_mi_m0_dataset()?;
        let mut completed = Vec::with_capacity(orig_m);
        for m in 1..=orig_m {
            completed.push(self.build_completed_dataset(m)?);
        }
        let _ = saved_cur;
        let _ = saved_mi;

        let key_of = |ds: &Dataset, r: usize| -> Result<String, String> {
            let mut parts = Vec::with_capacity(id_vars.len());
            for v in &id_vars {
                let c = ds.column_index(v)?;
                parts.push(format!("{:?}", ds.rows[r][c]));
            }
            Ok(parts.join("\x1f"))
        };

        // Map original m=0 id -> row index
        let mut orig_map: HashMap<String, usize> = HashMap::new();
        for r in 0..orig_m0.row_count() {
            orig_map.insert(key_of(&orig_m0, r)?, r);
        }

        // Build new completed datasets aligned to new_m0
        let n_new = new_m0.row_count();
        let mut new_completed: Vec<Dataset> = Vec::with_capacity(orig_m);
        for comp in &completed {
            let mut nc = new_m0.clone();
            for nr in 0..n_new {
                let k = key_of(&new_m0, nr)?;
                if let Some(&or) = orig_map.get(&k) {
                    if or < comp.row_count() {
                        for v in &self.mi.imputed_vars {
                            if let (Some(dc), Some(sc), Some(oc)) = (
                                nc.variable_index(v),
                                comp.variable_index(v),
                                new_m0.variable_index(v),
                            ) {
                                if is_soft_missing(&new_m0.rows[nr][oc]) {
                                    nc.rows[nr][dc] = comp.rows[or][sc].clone();
                                }
                            }
                        }
                        for v in &self.mi.passive_vars {
                            if let (Some(dc), Some(sc)) =
                                (nc.variable_index(v), comp.variable_index(v))
                            {
                                nc.rows[nr][dc] = comp.rows[or][sc].clone();
                            }
                        }
                    }
                }
            }
            new_completed.push(nc);
        }

        // Filter registered vars to those still in new_m0
        self.mi
            .imputed_vars
            .retain(|v| new_m0.variable_index(v).is_some());
        self.mi
            .passive_vars
            .retain(|v| new_m0.variable_index(v).is_some());
        self.mi
            .regular_vars
            .retain(|v| new_m0.variable_index(v).is_some());

        // Reconstruct in original style
        let imp_cols: Vec<usize> = self
            .mi
            .imputed_vars
            .iter()
            .filter_map(|v| new_m0.variable_index(v))
            .collect();
        let miss_flags: Vec<Cell> = new_m0
            .rows
            .iter()
            .map(|r| {
                Cell::Number(if is_ds_row_incomplete(&new_m0, r, &imp_cols) {
                    1.0
                } else {
                    0.0
                })
            })
            .collect();
        let mut imp_pas = self.mi.imputed_vars.clone();
        for v in &self.mi.passive_vars {
            if !imp_pas.contains(v) {
                imp_pas.push(v.clone());
            }
        }

        match orig_style {
            MiStyle::Wide => {
                new_m0.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                for (m_idx, comp) in new_completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for vname in &imp_pas {
                        if let Some(c) = comp.variable_index(vname) {
                            let stype = comp.variables[c].storage_type;
                            let vals: Vec<Cell> = comp.rows.iter().map(|r| r[c].clone()).collect();
                            new_m0.add_variable(format!("_{m_num}_{vname}"), stype, vals)?;
                        }
                    }
                }
                self.dataset = Some(new_m0);
                self.mi.style = Some(MiStyle::Wide);
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let is_mlong = orig_style == MiStyle::Mlong;
                new_m0.add_variable(
                    "_mi_miss".to_string(),
                    VariableType::Byte,
                    miss_flags.clone(),
                )?;
                new_m0.add_variable(
                    "_mi_m".to_string(),
                    VariableType::Long,
                    vec![Cell::Number(0.0); n_new],
                )?;
                let ids: Vec<Cell> = (1..=n_new).map(|i| Cell::Number(i as f64)).collect();
                new_m0.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                let m_col = new_m0.column_index("_mi_m")?;
                let id_col = new_m0.column_index("_mi_id")?;
                let miss_col = new_m0.column_index("_mi_miss")?;
                let base_vars: Vec<String> =
                    new_m0.variables.iter().map(|v| v.name.clone()).collect();
                for (m_idx, comp) in new_completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for (r_idx, mf) in miss_flags.iter().enumerate() {
                        if is_mlong && mf.as_number().unwrap_or(0.0) == 0.0 {
                            continue;
                        }
                        let mut row = vec![Cell::Missing; base_vars.len()];
                        for (dc, vn) in base_vars.iter().enumerate() {
                            if let Some(sc) = comp.variable_index(vn) {
                                row[dc] = comp.rows[r_idx][sc].clone();
                            }
                        }
                        row[m_col] = Cell::Number(m_num as f64);
                        row[id_col] = Cell::Number((r_idx + 1) as f64);
                        row[miss_col] = Cell::Missing;
                        new_m0.rows.push(row);
                    }
                }
                self.dataset = Some(new_m0);
                self.mi.style = Some(orig_style);
            }
            MiStyle::Flongsep(ref name) => {
                new_m0.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                let ids: Vec<Cell> = (1..=n_new).map(|i| Cell::Number(i as f64)).collect();
                new_m0.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                for (m_idx, comp) in new_completed.into_iter().enumerate() {
                    self.write_flongsep_sub(name, m_idx + 1, comp)?;
                }
                self.dataset = Some(new_m0);
                self.mi.style = Some(MiStyle::Flongsep(name.clone()));
                self.save_flongsep_m0(name)?;
            }
        }
        self.mi.m_count = orig_m;
        self.touch_mi_update();
        let _ = quiet;
        Ok(())
    }

    pub(super) fn exec_mi_reset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let (main, options) = split_comma(rest.trim());
        let (lhs_exp, qualifiers) = split_qualifiers(main.trim())?;
        let (varlist_str, rhs_exp) = if let Some(eq_pos) = lhs_exp.find('=') {
            (
                lhs_exp[..eq_pos].trim(),
                Some(lhs_exp[eq_pos + 1..].trim().to_string()),
            )
        } else {
            (lhs_exp.trim(), None)
        };
        let total_m = self.detect_mi_m_count();
        let mut m_list: Vec<usize> = (1..=total_m).collect();
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["m"]) {
                m_list = parse_mi_numlist(&inner, total_m)?;
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let m0 = self.extract_mi_m0_dataset()?;
        let cols = expand_varlist_columns(&m0, varlist_str)?;
        let target_vars: Vec<String> = cols.iter().map(|&c| m0.variables[c].name.clone()).collect();
        let mut reset_count = 0usize;
        let imp_cols: Vec<usize> = self
            .mi
            .imputed_vars
            .iter()
            .filter_map(|v| m0.variable_index(v))
            .collect();

        match style {
            MiStyle::Wide => {
                let mut ds = self.dataset.clone().unwrap();
                for &m in &m_list {
                    let comp = self.build_completed_dataset(m)?;
                    let mask = self.selected_mask(&comp, &qualifiers)?;
                    for vname in &target_vars {
                        let is_i = self.mi.imputed_vars.contains(vname);
                        let Some(c0) = m0.variable_index(vname) else {
                            continue;
                        };
                        let wn = format!("_{m}_{vname}");
                        let Some(wc) = ds.variable_index(&wn) else {
                            continue;
                        };
                        for r in 0..m0.row_count() {
                            if !mask[r] {
                                continue;
                            }
                            let eligible = if is_i {
                                is_soft_missing(&m0.rows[r][c0])
                            } else {
                                is_ds_row_incomplete(&m0, &m0.rows[r], &imp_cols)
                            };
                            if !eligible {
                                continue;
                            }
                            let new_val = if let Some(ref expr) = rhs_exp {
                                self.eval_expr_for_row(&comp, r, expr)?
                            } else {
                                m0.rows[r][c0].clone()
                            };
                            if !cells_equal(&ds.rows[r][wc], &new_val) {
                                ds.rows[r][wc] = new_val;
                                reset_count += 1;
                            }
                        }
                    }
                }
                self.dataset = Some(ds);
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let mut ds = self.dataset.clone().unwrap();
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let m0_id_col = m0.column_index("_mi_id")?;
                let mut m0_by_id: HashMap<i64, usize> = HashMap::new();
                for r in 0..m0.row_count() {
                    let id = m0.rows[r][m0_id_col].as_number().unwrap_or(0.0).round() as i64;
                    m0_by_id.insert(id, r);
                }
                for &m in &m_list {
                    let comp = self.build_completed_dataset(m)?;
                    let mask = self.selected_mask(&comp, &qualifiers)?;
                    let comp_id_col = comp.column_index("_mi_id")?;
                    let mut comp_by_id: HashMap<i64, usize> = HashMap::new();
                    for r in 0..comp.row_count() {
                        let id =
                            comp.rows[r][comp_id_col].as_number().unwrap_or(0.0).round() as i64;
                        comp_by_id.insert(id, r);
                    }
                    for r in 0..ds.row_count() {
                        if ds.rows[r][m_col].as_number().unwrap_or(0.0).round() as usize != m {
                            continue;
                        }
                        let id = ds.rows[r][id_col].as_number().unwrap_or(0.0).round() as i64;
                        let (Some(&r0), Some(&rc)) = (m0_by_id.get(&id), comp_by_id.get(&id))
                        else {
                            continue;
                        };
                        if !mask[rc] {
                            continue;
                        }
                        for vname in &target_vars {
                            let is_i = self.mi.imputed_vars.contains(vname);
                            let (Some(c0), Some(dc)) =
                                (m0.variable_index(vname), ds.variable_index(vname))
                            else {
                                continue;
                            };
                            let eligible = if is_i {
                                is_soft_missing(&m0.rows[r0][c0])
                            } else {
                                is_ds_row_incomplete(&m0, &m0.rows[r0], &imp_cols)
                            };
                            if !eligible {
                                continue;
                            }
                            let new_val = if let Some(ref expr) = rhs_exp {
                                self.eval_expr_for_row(&comp, rc, expr)?
                            } else {
                                m0.rows[r0][c0].clone()
                            };
                            if !cells_equal(&ds.rows[r][dc], &new_val) {
                                ds.rows[r][dc] = new_val;
                                reset_count += 1;
                            }
                        }
                    }
                }
                self.dataset = Some(ds);
            }
            MiStyle::Flongsep(ref name) => {
                let name = name.clone();
                let m0_id_col = m0.column_index("_mi_id")?;
                let mut m0_by_id: HashMap<i64, usize> = HashMap::new();
                for r in 0..m0.row_count() {
                    let id = m0.rows[r][m0_id_col].as_number().unwrap_or(0.0).round() as i64;
                    m0_by_id.insert(id, r);
                }
                for &m in &m_list {
                    let mut sub = self.read_flongsep_sub(&name, m)?;
                    let mask = self.selected_mask(&sub, &qualifiers)?;
                    let sub_id_col = sub.column_index("_mi_id")?;
                    for r in 0..sub.row_count() {
                        if !mask[r] {
                            continue;
                        }
                        let id = sub.rows[r][sub_id_col].as_number().unwrap_or(0.0).round() as i64;
                        let Some(&r0) = m0_by_id.get(&id) else {
                            continue;
                        };
                        for vname in &target_vars {
                            let is_i = self.mi.imputed_vars.contains(vname);
                            let (Some(c0), Some(sc)) =
                                (m0.variable_index(vname), sub.variable_index(vname))
                            else {
                                continue;
                            };
                            let eligible = if is_i {
                                is_soft_missing(&m0.rows[r0][c0])
                            } else {
                                is_ds_row_incomplete(&m0, &m0.rows[r0], &imp_cols)
                            };
                            if !eligible {
                                continue;
                            }
                            let new_val = if let Some(ref expr) = rhs_exp {
                                self.eval_expr_for_row(&sub, r, expr)?
                            } else {
                                m0.rows[r0][c0].clone()
                            };
                            if !cells_equal(&sub.rows[r][sc], &new_val) {
                                sub.rows[r][sc] = new_val;
                                reset_count += 1;
                            }
                        }
                    }
                    self.write_flongsep_sub(&name, m, sub)?;
                }
            }
        }
        self.touch_mi_update();
        if let MiStyle::Flongsep(ref name) = style {
            self.save_flongsep_m0(name)?;
        }
        if !quiet {
            let word = if reset_count == 1 { "value" } else { "values" };
            println!("({reset_count} {word} reset)");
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
        let style = self.assert_mi_set()?;
        let total_m = self.detect_mi_m_count();
        let m_list: Vec<usize> = if numlist_str.is_empty() {
            (0..=total_m).collect()
        } else {
            parse_mi_numlist(numlist_str, total_m)?
        };
        let saved_ds = self.dataset.clone();
        let saved_mi = self.mi.clone();
        let mut modified_ds: Vec<(usize, Dataset)> = Vec::new();
        let mut any_changed = false;
        for m_num in m_list {
            self.dataset = saved_ds.clone();
            self.mi = saved_mi.clone();
            let ds_m = self.build_completed_dataset(m_num)?;
            let before_vars: Vec<String> = ds_m.variables.iter().map(|v| v.name.clone()).collect();
            let before_rows = ds_m.rows.clone();
            self.dataset = Some(ds_m);
            if !quiet {
                println!("m={m_num} data:");
            }
            for subcmd in cmds_str.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                if !quiet {
                    println!("-> {subcmd}");
                }
                if let Err(err) = self.exec_command(subcmd, quiet) {
                    self.dataset = saved_ds;
                    self.mi = saved_mi;
                    return Err(err);
                }
            }
            if let Some(updated) = self.dataset.take() {
                let after_vars: Vec<String> =
                    updated.variables.iter().map(|v| v.name.clone()).collect();
                let changed = after_vars != before_vars
                    || updated.row_count() != before_rows.len()
                    || updated.rows.iter().zip(&before_rows).any(|(r1, r2)| {
                        r1.len() != r2.len() || r1.iter().zip(r2).any(|(a, b)| !cells_equal(a, b))
                    });
                if changed {
                    any_changed = true;
                }
                if let MiStyle::Flongsep(ref name) = style {
                    if m_num > 0 && changed {
                        self.write_flongsep_sub(name, m_num, updated.clone())?;
                    }
                }
                modified_ds.push((m_num, updated));
            }
        }
        self.mi = saved_mi;
        if !any_changed {
            self.dataset = saved_ds;
            return Ok(());
        }
        match style {
            MiStyle::Flongsep(ref name) => {
                // Persist m=0 if it was modified
                if let Some((_, m0_ds)) = modified_ds.into_iter().find(|(m, _)| *m == 0) {
                    self.dataset = Some(m0_ds);
                    self.save_flongsep_m0(name)?;
                } else {
                    self.dataset = saved_ds;
                }
            }
            MiStyle::Wide => {
                let mut ds = saved_ds.unwrap();
                for (m_num, upd) in modified_ds {
                    if m_num == 0 {
                        // Sync modified/added non-MI variables into m=0
                        for (uc, uv) in upd.variables.iter().enumerate() {
                            if is_mi_system_var(&uv.name) || is_wide_imp_var(&uv.name) {
                                continue;
                            }
                            if let Some(dc) = ds.variable_index(&uv.name) {
                                for r in 0..ds.row_count().min(upd.row_count()) {
                                    ds.rows[r][dc] = upd.rows[r][uc].clone();
                                }
                            } else {
                                let vals: Vec<Cell> =
                                    upd.rows.iter().map(|r| r[uc].clone()).collect();
                                ds.add_variable(uv.name.clone(), uv.storage_type, vals)?;
                            }
                        }
                    } else {
                        for (uc, uv) in upd.variables.iter().enumerate() {
                            if is_mi_system_var(&uv.name) || is_wide_imp_var(&uv.name) {
                                continue;
                            }
                            if self.mi.imputed_vars.contains(&uv.name)
                                || self.mi.passive_vars.contains(&uv.name)
                            {
                                let wn = format!("_{m_num}_{}", uv.name);
                                if let Some(wc) = ds.variable_index(&wn) {
                                    for r in 0..ds.row_count().min(upd.row_count()) {
                                        ds.rows[r][wc] = upd.rows[r][uc].clone();
                                    }
                                }
                            }
                        }
                    }
                }
                self.dataset = Some(ds);
                self.touch_mi_update();
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let mut ds = saved_ds.unwrap();
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                for (m_num, upd) in modified_ds {
                    let Some(uid_col) = upd.variable_index("_mi_id") else {
                        continue;
                    };
                    let mut upd_by_id: HashMap<i64, usize> = HashMap::new();
                    for r in 0..upd.row_count() {
                        let id = upd.rows[r][uid_col].as_number().unwrap_or(0.0).round() as i64;
                        upd_by_id.insert(id, r);
                    }
                    // Add any newly created variables
                    for uv in &upd.variables {
                        if is_mi_system_var(&uv.name) {
                            continue;
                        }
                        if ds.variable_index(&uv.name).is_none() {
                            ds.add_variable(
                                uv.name.clone(),
                                uv.storage_type,
                                vec![Cell::Missing; ds.row_count()],
                            )?;
                        }
                    }
                    for r in 0..ds.row_count() {
                        let mv = ds.rows[r][m_col].as_number().unwrap_or(0.0).round() as usize;
                        if mv != m_num {
                            continue;
                        }
                        let id = ds.rows[r][id_col].as_number().unwrap_or(0.0).round() as i64;
                        let Some(&ur) = upd_by_id.get(&id) else {
                            continue;
                        };
                        for (uc, uv) in upd.variables.iter().enumerate() {
                            if is_mi_system_var(&uv.name) {
                                continue;
                            }
                            if let Some(dc) = ds.variable_index(&uv.name) {
                                ds.rows[r][dc] = upd.rows[ur][uc].clone();
                            }
                        }
                    }
                }
                self.dataset = Some(ds);
                self.touch_mi_update();
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_xxxset(
        &mut self,
        cmd_name: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let total_m = self.detect_mi_m_count();
        let full_cmd = if rest.trim().is_empty() {
            cmd_name.to_string()
        } else {
            format!("{cmd_name} {}", rest.trim())
        };
        let saved_ds = self.dataset.clone();
        let m0 = self.extract_mi_m0_dataset()?;
        let before_vars: Vec<String> = m0.variables.iter().map(|v| v.name.clone()).collect();
        self.dataset = Some(m0);
        let res = self.exec_command(&full_cmd, quiet);
        if let Err(e) = res {
            self.dataset = saved_ds;
            return Err(e);
        }
        let updated_m0 = self.dataset.take().unwrap();
        let new_vars: Vec<String> = updated_m0
            .variables
            .iter()
            .filter(|v| !before_vars.contains(&v.name))
            .map(|v| v.name.clone())
            .collect();
        // Copy dataset characteristics set by XXXset back onto the MI dataset (and flongsep subfiles)
        let mut ds = saved_ds.unwrap();
        for ch in &updated_m0.characteristics {
            if !ch.name().starts_with("_mi_") {
                let _ = ds.set_characteristic(ch.target().clone(), ch.name(), ch.value());
            }
        }
        // Copy any newly created set-command variables (e.g. _st, _d, _t, _t0 from stset) into m=0..M
        for nv in &new_vars {
            let mc = updated_m0.column_index(nv)?;
            let stype = updated_m0.variables[mc].storage_type;
            if ds.variable_index(nv).is_none() {
                ds.add_variable(nv.clone(), stype, vec![Cell::Missing; ds.row_count()])?;
            }
            let dc = ds.column_index(nv)?;
            if let Some(m_col) = ds.variable_index("_mi_m") {
                if let Some(id_col) = ds.variable_index("_mi_id") {
                    let m0_id = updated_m0.column_index("_mi_id")?;
                    let mut mp = HashMap::new();
                    for r in 0..updated_m0.row_count() {
                        mp.insert(
                            updated_m0.rows[r][m0_id].as_number().unwrap_or(0.0).round() as i64,
                            r,
                        );
                    }
                    for r in 0..ds.row_count() {
                        let id = ds.rows[r][id_col].as_number().unwrap_or(0.0).round() as i64;
                        if let Some(&r0) = mp.get(&id) {
                            ds.rows[r][dc] = updated_m0.rows[r0][mc].clone();
                        }
                        let _ = ds.rows[r][m_col];
                    }
                }
            } else {
                for r in 0..ds.row_count().min(updated_m0.row_count()) {
                    ds.rows[r][dc] = updated_m0.rows[r][mc].clone();
                }
            }
        }
        // Also propagate characteristics and new vars to flongsep subfiles
        if let MiStyle::Flongsep(ref name) = style {
            for m in 1..=total_m {
                let mut sub = self.read_flongsep_sub(name, m)?;
                for ch in &updated_m0.characteristics {
                    if !ch.name().starts_with("_mi_") {
                        let _ = sub.set_characteristic(ch.target().clone(), ch.name(), ch.value());
                    }
                }
                for nv in &new_vars {
                    let mc = updated_m0.column_index(nv)?;
                    let stype = updated_m0.variables[mc].storage_type;
                    if sub.variable_index(nv).is_none() {
                        let vals: Vec<Cell> = (0..sub.row_count())
                            .map(|r| {
                                updated_m0
                                    .rows
                                    .get(r)
                                    .map(|rw| rw[mc].clone())
                                    .unwrap_or(Cell::Missing)
                            })
                            .collect();
                        sub.add_variable(nv.clone(), stype, vals)?;
                    }
                }
                self.write_flongsep_sub(name, m, sub)?;
            }
        }
        self.dataset = Some(ds);
        self.touch_mi_update();
        if let MiStyle::Flongsep(ref name) = style {
            self.save_flongsep_m0(name)?;
        }
        Ok(())
    }
}
