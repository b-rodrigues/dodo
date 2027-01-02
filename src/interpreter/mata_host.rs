//! Bridge between the Mata engine (`crate::mata`) and the Stata interpreter.

use dta::stata::missing_value::MissingValue;
use dta::stata::dta::variable_type::VariableType;

use super::*;
use crate::mata::{ext_missing, is_miss, Mat, SMat, MISSING};

/// Adapter handing the interpreter to the Mata engine as its `Host`.
pub(super) struct MataHost<'a> {
    pub interp: &'a mut Interpreter,
    pub quiet: bool,
}

fn cell_num(c: &Cell) -> Option<f64> {
    match c {
        Cell::Number(x) => Some(*x),
        Cell::Missing => Some(MISSING),
        Cell::ExtendedMissing(mv) => Some(ext_missing(mv.code())),
        Cell::String(_) => None,
    }
}

fn num_cell(x: f64) -> Cell {
    if !is_miss(x) {
        return Cell::Number(x);
    }
    let code = ((x.to_bits().wrapping_sub(0x7fe0_0000_0000_0000)) >> 40) as u8;
    if x.is_nan() || code == 0 || code > 26 {
        return Cell::Missing;
    }
    match MissingValue::try_from(0x65u8 + code) {
        Ok(mv) => Cell::from_missing_value(mv),
        Err(_) => Cell::Missing,
    }
}

impl<'a> MataHost<'a> {
    fn ds(&self) -> Result<&Dataset, String> {
        self.interp
            .dataset
            .as_ref()
            .ok_or_else(|| crate::errors::rc_err(3498, "no data in memory"))
    }

    fn row_list(&self, rows: Option<&[usize]>, select: Option<&str>) -> Result<Vec<usize>, String> {
        let ds = self.ds()?;
        let n = ds.row_count();
        let mut out: Vec<usize> = match rows {
            Some(r) => {
                for &i in r {
                    if i >= n {
                        return Err(crate::errors::rc_err(3300, "observation number out of range"));
                    }
                }
                r.to_vec()
            }
            None => (0..n).collect(),
        };
        if let Some(sv) = select {
            let col = ds.column_index(sv)?;
            out.retain(|&i| match &ds.rows[i][col] {
                Cell::Number(x) => *x != 0.0,
                _ => false,
            });
        }
        Ok(out)
    }
}

impl<'a> crate::mata::Host for MataHost<'a> {
    fn quiet(&self) -> bool {
        self.quiet
    }
    fn write_output(&mut self, text: &str) {
        if !self.quiet {
            crate::output::emit_str(text);
        }
    }
    fn matrix(&self, name: &str) -> Option<StataMatrix> {
        resolve_matrix(
            name,
            &self.interp.matrices,
            &self.interp.r_matrices,
            &self.interp.e_matrices,
            self.interp.last_regression.as_ref(),
        )
    }
    fn set_matrix(&mut self, name: &str, m: StataMatrix) {
        if let Some(inner) = name.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
            self.interp.e_matrices.insert(inner.to_string(), m);
        } else if let Some(inner) = name.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
            self.interp.r_matrices.insert(inner.to_string(), m);
        } else {
            self.interp.matrices.insert(name.to_string(), m);
        }
    }
    fn remove_matrix(&mut self, name: &str) {
        if let Some(inner) = name.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
            self.interp.e_matrices.remove(inner);
        } else if let Some(inner) = name.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
            self.interp.r_matrices.remove(inner);
        } else {
            self.interp.matrices.remove(name);
        }
    }
    fn clear_results(&mut self, class: char) {
        match class {
            'r' => {
                // Stata `[M-5] st_rclear()` clears current `r()` results without
                // wiping an enclosing `rclass` program's staged `return()` values.
                self.interp.r_results.clear();
                self.interp.r_matrices.clear();
            }
            'e' => {
                self.interp.e_results.clear();
                self.interp.e_matrices.clear();
                self.interp.last_regression = None;
                self.interp.last_lasso = None;
            }
            's' => {
                self.interp.s_results.clear();
            }
            _ => {}
        }
    }
    fn c_value(&self, name: &str) -> Result<crate::mata::Value, String> {
        let env = self.interp.scalar_env();
        let expr = format!("c({name})");
        match evaluate(&expr, &env)? {
            Cell::String(s) => Ok(crate::mata::Value::string(s)),
            Cell::Number(x) => Ok(crate::mata::Value::scalar(x)),
            Cell::Missing => Ok(crate::mata::Value::scalar(MISSING)),
            Cell::ExtendedMissing(mv) => Ok(crate::mata::Value::scalar(ext_missing(mv.code()))),
        }
    }
    fn frame_exists(&self, name: &str) -> bool {
        name == self.interp.current_frame || self.interp.frames.contains_key(name)
    }
    fn frame_current(&self) -> String {
        self.interp.current_frame.clone()
    }
    fn frame_change(&mut self, name: &str) -> Result<(), String> {
        self.interp.exec_frame_change(name)
    }
    fn frame_create(&mut self, name: &str) -> Result<(), String> {
        let name = name.trim();
        if name.is_empty() {
            return Err(crate::errors::rc_err(198, "st_framecreate(): frame name required"));
        }
        if name == self.interp.current_frame || self.interp.frames.contains_key(name) {
            return Err(crate::errors::rc_err(110, format!("frame {name} already defined")));
        }
        self.interp.frames.insert(name.to_string(), None);
        Ok(())
    }
    fn frame_drop(&mut self, name: &str) -> Result<(), String> {
        let name = name.trim();
        if name == self.interp.current_frame {
            return Err(crate::errors::rc_err(198, "cannot drop current frame"));
        }
        if self.interp.frames.remove(name).is_none() {
            return Err(crate::errors::rc_err(111, format!("frame {name} not found")));
        }
        Ok(())
    }
    fn drop_obs_in(&mut self, rows_1based: &[usize]) -> Result<(), String> {
        let Some(ds) = self.interp.dataset.as_mut() else {
            return Ok(());
        };
        let drop_set: std::collections::HashSet<usize> = rows_1based.iter().copied().collect();
        let mut kept = Vec::with_capacity(ds.rows.len());
        for (i, row) in ds.rows.drain(..).enumerate() {
            if !drop_set.contains(&(i + 1)) {
                kept.push(row);
            }
        }
        ds.rows = kept;
        Ok(())
    }
    fn value_label_entries(&self, name: &str) -> Vec<(f64, String)> {
        let Some(ds) = self.interp.dataset.as_ref() else {
            return Vec::new();
        };
        let Some(set) = ds.value_labels.iter().find(|s| s.name() == name) else {
            return Vec::new();
        };
        set.entries()
            .iter()
            .map(|e| (e.value() as f64, e.label().to_string()))
            .collect()
    }
    fn scalar(&self, name: &str) -> Option<f64> {
        if let Some(inner) = name.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
            return self.interp.r_results.get(inner).and_then(cell_num);
        }
        if let Some(inner) = name.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
            return self.interp.e_results.get(inner).and_then(cell_num);
        }
        self.interp.scalars.get(name).and_then(cell_num)
    }
    fn set_scalar(&mut self, name: &str, v: f64) {
        let cell = num_cell(v);
        if let Some(inner) = name.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
            self.interp.r_results.insert(inner.to_string(), cell);
        } else if let Some(inner) = name.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
            self.interp.e_results.insert(inner.to_string(), cell);
        } else {
            self.interp.scalars.insert(name.to_string(), cell);
        }
    }
    fn local(&self, name: &str) -> Option<String> {
        self.interp.locals.get(name).cloned()
    }
    fn set_local(&mut self, name: &str, v: &str) {
        self.interp.locals.insert(name.to_string(), v.to_string());
    }
    fn global_macro(&self, name: &str) -> Option<String> {
        let cell_str = |c: &Cell| match c {
            Cell::String(s) => s.clone(),
            other => format_cell_for_display(other),
        };
        if let Some(inner) = name.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
            return self.interp.r_results.get(inner).map(cell_str);
        }
        if let Some(inner) = name.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
            return self.interp.e_results.get(inner).map(cell_str);
        }
        if let Some(inner) = name.strip_prefix("s(").and_then(|s| s.strip_suffix(')')) {
            return self.interp.s_results.get(inner).map(cell_str);
        }
        // Stata [M-5] st_global(): `target[cname]` accesses dataset/variable characteristics.
        if let (Some(lb), Some(rb)) = (name.find('['), name.rfind(']')) {
            if rb > lb && rb + 1 == name.len() {
                let target_raw = name[..lb].trim();
                let cname = name[lb + 1..rb].trim();
                if let Some(ds) = &self.interp.dataset {
                    let is_dta = target_raw.eq_ignore_ascii_case("_dta");
                    let resolved_var = if is_dta {
                        None
                    } else {
                        Some(
                            ds.column_index(target_raw)
                                .map(|i| ds.variables[i].name.clone())
                                .unwrap_or_else(|_| target_raw.to_string()),
                        )
                    };
                    if cname.is_empty() {
                        let names: Vec<&str> = ds
                            .characteristics
                            .iter()
                            .filter(|c| match (is_dta, c.target()) {
                                (
                                    true,
                                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                                ) => true,
                                (
                                    false,
                                    dta::stata::dta::characteristic::CharacteristicTarget::Variable(
                                        v,
                                    ),
                                ) => resolved_var.as_deref() == Some(v.as_str()),
                                _ => false,
                            })
                            .map(|c| c.name())
                            .collect();
                        return Some(names.join(" "));
                    }
                    let val = ds
                        .characteristics
                        .iter()
                        .find(|c| {
                            c.name() == cname
                                && match (is_dta, c.target()) {
                                    (
                                        true,
                                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                                    ) => true,
                                    (
                                        false,
                                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(
                                            v,
                                        ),
                                    ) => resolved_var.as_deref() == Some(v.as_str()),
                                    _ => false,
                                }
                        })
                        .map(|c| c.value().to_string())
                        .unwrap_or_default();
                    return Some(val);
                }
                return Some(String::new());
            }
        }
        self.interp.globals.get(name).cloned()
    }
    fn set_global_macro(&mut self, name: &str, v: &str) {
        if let Some(inner) = name.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
            self.interp.r_results.insert(inner.to_string(), Cell::String(v.to_string()));
        } else if let Some(inner) = name.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
            self.interp.e_results.insert(inner.to_string(), Cell::String(v.to_string()));
        } else if let Some(inner) = name.strip_prefix("s(").and_then(|s| s.strip_suffix(')')) {
            self.interp.s_results.insert(inner.to_string(), Cell::String(v.to_string()));
        } else if let (Some(lb), Some(rb)) = (name.find('['), name.rfind(']')) {
            if rb > lb && rb + 1 == name.len() {
                let target_raw = name[..lb].trim();
                let cname = name[lb + 1..rb].trim();
                if let Some(ds) = self.interp.dataset.as_mut() {
                    let target = if target_raw.eq_ignore_ascii_case("_dta") {
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                    } else {
                        let resolved = ds
                            .column_index(target_raw)
                            .map(|i| ds.variables[i].name.clone())
                            .unwrap_or_else(|_| target_raw.to_string());
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(resolved)
                    };
                    let _ = ds.set_characteristic(target, cname, v);
                }
            }
        } else {
            self.interp.globals.insert(name.to_string(), v.to_string());
        }
    }
    fn temp_filename(&mut self) -> String {
        self.interp.temp_counter += 1;
        let base_tmp = if self.interp.options.sandbox {
            self.interp.cwd.clone()
        } else {
            std::env::temp_dir()
        };
        let path = base_tmp.join(format!(
            "dodo-mtmp-{}-{}.tmp",
            std::process::id(),
            self.interp.temp_counter
        ));
        let s = path.display().to_string();
        self.interp.temp_files.push(path);
        s
    }
    fn temp_name(&mut self) -> String {
        self.interp.temp_counter += 1;
        format!("__{:06}", self.interp.temp_counter)
    }
    fn resolve_path(&self, raw: &str) -> Result<std::path::PathBuf, String> {
        self.interp.resolve_path(raw)
    }
    fn chdir(&mut self, raw: &str) -> Result<(), String> {
        let p = self.interp.resolve_path(raw)?;
        if p.is_dir() {
            self.interp.cwd =
                crate::interpreter::strip_windows_verbatim_prefix(fs::canonicalize(&p).unwrap_or(p));
            Ok(())
        } else {
            Err(crate::errors::rc_err(170, format!("unable to chdir to {}", p.display())))
        }
    }
    fn find_file(&self, name: &str) -> Option<String> {
        if let Ok(p) = self.interp.resolve_path(name) {
            if p.is_file() {
                return Some(p.display().to_string());
            }
        }
        let first = name.chars().next().map(|c| c.to_ascii_lowercase().to_string());
        for dir in &self.interp.options.adopath {
            let c1 = dir.join(name);
            if c1.is_file() {
                return Some(c1.display().to_string());
            }
            if let Some(ref f) = first {
                let c2 = dir.join(f).join(name);
                if c2.is_file() {
                    return Some(c2.display().to_string());
                }
            }
        }
        None
    }
    fn run_stata(&mut self, cmd: &str, engine: &mut crate::mata::Mata) -> Result<(), String> {
        // Put the live Mata engine back into the interpreter so nested
        // `stata("... mata: ...")` calls share globals, classes, and functions.
        let taken = std::mem::replace(engine, crate::mata::Mata::new());
        let prev = self.interp.mata.replace(taken);
        let res = self.interp.exec_snippet(cmd).map(|_| ());
        if let Some(updated) = self.interp.mata.take() {
            *engine = updated;
        }
        self.interp.mata = prev;
        res
    }
    fn uniform(&mut self) -> f64 {
        let bits = self.interp.rng_state.borrow_mut().next_u64();
        (bits >> 11) as f64 / ((1u64 << 53) as f64)
    }
    fn uniform_int(&mut self, lo: i64, hi: i64) -> Option<f64> {
        self.interp.rng_state.borrow_mut().uniform_int(lo, hi)
    }
    fn rng_seed_get(&self) -> String {
        self.interp.rng_state.borrow().to_state_string()
    }
    fn rng_seed_set(&mut self, seed: &str) -> Result<(), String> {
        self.interp.rng_state.borrow_mut().set_from_str(seed)
    }
    fn varlist(&self, spec: &str) -> Result<Vec<String>, String> {
        let ds = self.ds()?;
        let trimmed = spec.trim();
        if trimmed.is_empty() {
            return Ok(Vec::new());
        }
        // Preserve repeated variable names across tokens (e.g. `st_data(., "y id id t")`),
        // matching Stata `[M-5] st_data()`.
        let mut out = Vec::new();
        for tok in trimmed.split_whitespace() {
            if let Some((_, _, base)) = crate::dataset::parse_ts_op(tok) {
                if ds.column_index(base).is_ok() {
                    out.push(tok.to_string());
                    continue;
                }
            }
            if let Some((op, base)) = tok.split_once('.') {
                if !op.is_empty() && !base.is_empty() && !base.contains('.') {
                    let ol = op.to_ascii_lowercase();
                    let num_part = ol
                        .strip_suffix("bn")
                        .or_else(|| ol.strip_suffix('b'))
                        .or_else(|| ol.strip_suffix('o'))
                        .unwrap_or(ol.as_str());
                    if (ol == "c" || ol == "o" || num_part.parse::<f64>().is_ok())
                        && ds.column_index(base).is_ok()
                    {
                        out.push(tok.to_string());
                        continue;
                    }
                }
            }
            let cols = expand_varlist_columns(ds, tok)?;
            for c in cols {
                out.push(ds.variables[c].name.clone());
            }
        }
        Ok(out)
    }
    fn st_data(
        &self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
    ) -> Result<Mat, String> {
        let ds = self.ds()?;
        let list = self.row_list(rows, select)?;
        enum ColSpec {
            Plain(usize),
            Indicator(usize, f64),
            Ts(char, usize, usize),
            Zero,
        }
        let mut specs = Vec::with_capacity(vars.len());
        for v in vars {
            if let Ok(c) = ds.column_index(v) {
                specs.push(ColSpec::Plain(c));
                continue;
            }
            if let Some((op, order, base)) = crate::dataset::parse_ts_op(v) {
                if let Ok(c) = ds.column_index(base) {
                    specs.push(ColSpec::Ts(op, order, c));
                    continue;
                }
            }
            if let Some((op, base)) = v.split_once('.') {
                let ol = op.to_ascii_lowercase();
                if ol == "c" {
                    specs.push(ColSpec::Plain(ds.column_index(base)?));
                    continue;
                }
                if ol == "o" || ol.ends_with('o') || (ol.ends_with('b') && !ol.ends_with("bn")) {
                    let _ = ds.column_index(base)?;
                    specs.push(ColSpec::Zero);
                    continue;
                }
                let num_part = ol.strip_suffix("bn").unwrap_or(ol.as_str());
                if let Ok(level) = num_part.parse::<f64>() {
                    specs.push(ColSpec::Indicator(ds.column_index(base)?, level));
                    continue;
                }
            }
            specs.push(ColSpec::Plain(ds.column_index(v)?));
        }
        let mut d = Vec::with_capacity(list.len() * specs.len());
        for &i in &list {
            for spec in &specs {
                match *spec {
                    ColSpec::Plain(c) => {
                        d.push(cell_num(&ds.rows[i][c]).ok_or_else(|| {
                            crate::errors::rc_err(
                                3254,
                                format!("{}: variable is string; use st_sdata()", ds.variables[c].name),
                            )
                        })?);
                    }
                    ColSpec::Indicator(c, level) => {
                        let v = cell_num(&ds.rows[i][c]).ok_or_else(|| {
                            crate::errors::rc_err(
                                3254,
                                format!("{}: variable is string; use st_sdata()", ds.variables[c].name),
                            )
                        })?;
                        if crate::mata::is_miss(v) {
                            d.push(f64::NAN);
                        } else if (v - level).abs() == 0.0 {
                            d.push(1.0);
                        } else {
                            d.push(0.0);
                        }
                    }
                    ColSpec::Ts(op, order, c) => {
                        let cell = crate::dataset::eval_ts_op(
                            ds,
                            i,
                            self.interp.panel_var.as_deref(),
                            self.interp.time_var.as_deref(),
                            c,
                            op,
                            order,
                        )?;
                        d.push(cell_num(&cell).unwrap_or(MISSING));
                    }
                    ColSpec::Zero => d.push(0.0),
                }
            }
        }
        Ok(Mat { r: list.len(), c: specs.len(), d })
    }
    fn st_sdata(
        &self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
    ) -> Result<SMat, String> {
        let ds = self.ds()?;
        let list = self.row_list(rows, select)?;
        let cols: Vec<usize> = vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let mut d = Vec::with_capacity(list.len() * cols.len());
        for &i in &list {
            for &c in &cols {
                d.push(match &ds.rows[i][c] {
                    Cell::String(s) => s.clone(),
                    other => format_cell_for_display(other),
                });
            }
        }
        Ok(SMat { r: list.len(), c: cols.len(), d })
    }
    fn st_store(
        &mut self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
        m: &Mat,
    ) -> Result<(), String> {
        let list = self.row_list(rows, select)?;
        if m.r != list.len() && !(m.r == 1 && m.c == 1) {
            return Err(crate::errors::rc_err(3200, "st_store(): matrix rows do not match observations"));
        }
        if m.c != vars.len() && !(m.c == 1 && m.r == 1) {
            return Err(crate::errors::rc_err(3200, "st_store(): matrix columns do not match variables"));
        }
        let ds = self.interp.dataset.as_mut().ok_or("no data in memory")?;
        let cols: Vec<usize> = vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        for (k, &i) in list.iter().enumerate() {
            for (l, &c) in cols.iter().enumerate() {
                let x = if m.d.len() == 1 { m.d[0] } else { m.at(k, l) };
                let ty = ds.variables[c].storage_type;
                ds.rows[i][c] = crate::dataset::coerce_cell(num_cell(x), ty);
            }
        }
        Ok(())
    }
    fn st_sstore(
        &mut self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
        m: &SMat,
    ) -> Result<(), String> {
        let list = self.row_list(rows, select)?;
        if m.r != list.len() && m.d.len() != 1 {
            return Err(crate::errors::rc_err(3200, "st_sstore(): rows do not match observations"));
        }
        let ds = self.interp.dataset.as_mut().ok_or("no data in memory")?;
        let cols: Vec<usize> = vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        for (k, &i) in list.iter().enumerate() {
            for (l, &c) in cols.iter().enumerate() {
                let s = if m.d.len() == 1 { m.d[0].clone() } else { m.d[k * m.c + l].clone() };
                ds.rows[i][c] = Cell::String(s);
            }
        }
        Ok(())
    }
    fn add_var(&mut self, ty: &str, name: &str) -> Result<usize, String> {
        let vt = storage_type_from_name(Some(ty))?;
        let ds = self.interp.dataset.get_or_insert_with(|| Dataset {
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
        let fill = if matches!(vt, VariableType::FixedString(_)) { Cell::String(String::new()) } else { Cell::Missing };
        let n = ds.row_count();
        ds.add_variable(name.to_string(), vt, vec![fill; n])?;
        Ok(ds.variables.len() - 1)
    }
    fn drop_vars(&mut self, names: &[String]) -> Result<(), String> {
        let Some(ds) = self.interp.dataset.as_mut() else {
            return Ok(());
        };
        let mut seen = std::collections::HashSet::new();
        for name in names {
            if seen.insert(name.as_str()) && ds.variable_index(name).is_some() {
                ds.drop_variable(name)?;
            }
        }
        Ok(())
    }
    fn nobs(&self) -> usize {
        self.interp.dataset.as_ref().map(|d| d.row_count()).unwrap_or(0)
    }
    fn nvars(&self) -> usize {
        self.interp.dataset.as_ref().map(|d| d.variables.len()).unwrap_or(0)
    }
    fn var_name(&self, idx: usize) -> Option<String> {
        self.interp
            .dataset
            .as_ref()
            .and_then(|d| d.variables.get(idx.checked_sub(1)?).map(|v| v.name.clone()))
    }
    fn var_is_string(&self, name: &str) -> Option<bool> {
        let ds = self.interp.dataset.as_ref()?;
        let c = ds.variable_index(name)?;
        Some(is_string_type(ds.variables[c].storage_type))
    }
    fn var_type(&self, name: &str) -> Option<String> {
        let ds = self.interp.dataset.as_ref()?;
        let c = ds.variable_index(name)?;
        Some(match ds.variables[c].storage_type {
            VariableType::Byte => "byte".to_string(),
            VariableType::Int => "int".to_string(),
            VariableType::Long => "long".to_string(),
            VariableType::Float => "float".to_string(),
            VariableType::Double => "double".to_string(),
            VariableType::FixedString(n) => format!("str{n}"),
            VariableType::LongString => "strL".to_string(),
        })
    }
    fn var_format(&self, name: &str) -> Option<String> {
        let ds = self.interp.dataset.as_ref()?;
        let c = ds.variable_index(name)?;
        Some(ds.variables[c].format.clone())
    }
    fn set_var_format(&mut self, name: &str, fmt: &str) {
        if let Some(ds) = self.interp.dataset.as_mut() {
            if let Some(c) = ds.variable_index(name) {
                ds.variables[c].format = fmt.to_string();
            }
        }
    }
    fn var_label(&self, name: &str) -> Option<String> {
        let ds = self.interp.dataset.as_ref()?;
        let c = ds.variable_index(name)?;
        Some(ds.variables[c].label.clone())
    }
    fn set_var_label(&mut self, name: &str, lbl: &str) {
        if let Some(ds) = self.interp.dataset.as_mut() {
            if let Some(c) = ds.variable_index(name) {
                ds.variables[c].label = lbl.to_string();
            }
        }
    }
    fn var_value_label(&self, name: &str) -> Option<String> {
        let ds = self.interp.dataset.as_ref()?;
        let c = ds.variable_index(name)?;
        Some(ds.variables[c].value_label.clone())
    }
    fn set_var_value_label(&mut self, name: &str, lbl: &str) {
        if let Some(ds) = self.interp.dataset.as_mut() {
            if let Some(c) = ds.variable_index(name) {
                ds.variables[c].value_label = lbl.to_string();
            }
        }
    }
    fn vl_exists(&self, name: &str) -> bool {
        self.interp
            .dataset
            .as_ref()
            .is_some_and(|ds| ds.value_labels.iter().any(|vl| vl.name() == name))
    }
    fn vl_modify(&mut self, name: &str, pairs: &[(i32, String)]) {
        if let Some(ds) = self.interp.dataset.as_mut() {
            ds.define_value_label(name, pairs, true);
        }
    }
    fn vl_drop(&mut self, name: &str) {
        if let Some(ds) = self.interp.dataset.as_mut() {
            ds.drop_value_label(name);
        }
    }
    fn add_obs(&mut self, n: usize) -> Result<(), String> {
        if n == 0 {
            return Ok(());
        }
        let cur = self.nobs();
        self.interp.exec_set(&format!("obs {}", cur + n))
    }
    fn drop_obs_mask(&mut self, drop: &[bool]) -> Result<(), String> {
        if let Some(ds) = self.interp.dataset.as_mut() {
            let mut idx = 0usize;
            ds.rows.retain(|_| {
                let d = drop.get(idx).copied().unwrap_or(false);
                idx += 1;
                !d
            });
            self.interp.data_changed = true;
        }
        Ok(())
    }
    fn macro_expand(&mut self, s: &str) -> String {
        self.interp.expand_macros(s)
    }
    fn st_dir(&self, scope: &str, category: &str, pattern: &str) -> Vec<String> {
        let sc = scope.trim().to_ascii_lowercase();
        let cat = category.trim().to_ascii_lowercase();
        let pat = if pattern.is_empty() { "*" } else { pattern };
        let mut names: Vec<String> = match (sc.as_str(), cat.as_str()) {
            ("local", "macro") => self.interp.locals.keys().cloned().collect(),
            ("global", "macro") => self.interp.globals.keys().cloned().collect(),
            ("global", "numscalar") => self.interp.scalars.keys().cloned().collect(),
            ("global", "matrix") => self.interp.matrices.keys().cloned().collect(),
            ("r()", "macro") => self
                .interp
                .r_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::String(_)))
                .map(|(k, _)| k.clone())
                .collect(),
            ("r()", "numscalar") => self
                .interp
                .r_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::Number(_)))
                .map(|(k, _)| k.clone())
                .collect(),
            ("r()", "matrix") => self.interp.r_matrices.keys().cloned().collect(),
            ("e()", "macro") => self
                .interp
                .e_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::String(_)))
                .map(|(k, _)| k.clone())
                .collect(),
            ("e()", "numscalar") => self
                .interp
                .e_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::Number(_)))
                .map(|(k, _)| k.clone())
                .collect(),
            ("e()", "matrix") => self.interp.e_matrices.keys().cloned().collect(),
            ("s()", "macro") => self.interp.s_results.keys().cloned().collect(),
            _ => Vec::new(),
        };
        names.retain(|n| wildcard_match(pat, n));
        names.sort();
        names
    }
}

impl Interpreter {
    pub(super) fn call_mata_function(
        &mut self,
        fcn: &str,
        vals: Vec<crate::mata::Value>,
        quiet: bool,
    ) -> Result<crate::mata::Value, String> {
        let mut engine = match self.mata.take() {
            Some(m) => m,
            None => return Err(rc_err(3499, "Mata is not available")),
        };
        let result = {
            let mut host = MataHost { interp: self, quiet };
            engine.call_function_value(fcn, vals, &mut host)
        };
        self.mata = Some(engine);
        result
    }

    /// Run Mata source (a `mata:` block or one-liner) through the Mata engine.
    pub(super) fn run_mata_source(&mut self, src: &str, quiet: bool) -> Result<(), String> {
        let mut engine = match self.mata.take() {
            Some(m) => m,
            None => return Err("Mata: nested Mata calls from stata() are not supported".to_string()),
        };
        let ado_ns = self
            .active_ado_ns
            .last()
            .cloned()
            .flatten()
            .or_else(|| self.loading_ado.clone());
        let saved_ns = engine.set_ado_ns(ado_ns);
        let result = {
            let mut host = MataHost { interp: self, quiet };
            engine.run_source(src, &mut host)
        };
        engine.set_ado_ns(saved_ns);
        self.mata = Some(engine);
        result
    }
}
