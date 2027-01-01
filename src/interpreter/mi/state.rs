use super::*;
use crate::output::println;

use dta::stata::dta::characteristic::CharacteristicTarget;
use std::path::PathBuf;
use std::time::{SystemTime, UNIX_EPOCH};

pub(super) fn current_tc_seconds() -> f64 {
    // Stata %tc epoch is 01jan1960 00:00:00; Unix epoch is 01jan1970 00:00:00.
    // Difference is 3653 days = 315_619_200 seconds.
    let unix_secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs_f64())
        .unwrap_or(0.0);
    unix_secs + 315_619_200.0
}

pub(super) fn flongsep_m0_path(cwd: &std::path::Path, name: &str) -> PathBuf {
    let base = name.strip_suffix(".dta").unwrap_or(name);
    cwd.join(format!("{base}.dta"))
}

pub(super) fn flongsep_sub_path(cwd: &std::path::Path, name: &str, m: usize) -> PathBuf {
    let base = name.strip_suffix(".dta").unwrap_or(name);
    let p = PathBuf::from(base);
    let file_name = p.file_name().and_then(|s| s.to_str()).unwrap_or(base);
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            return cwd.join(parent).join(format!("_{m}_{file_name}.dta"));
        }
    }
    cwd.join(format!("_{m}_{file_name}.dta"))
}

pub(super) fn get_ds_char(ds: &Dataset, name: &str) -> Option<String> {
    ds.characteristics
        .iter()
        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name)
        .map(|c| c.value().to_string())
}

pub(super) fn cells_equal(a: &Cell, b: &Cell) -> bool {
    match (a, b) {
        (Cell::Missing, Cell::Missing) => true,
        (Cell::ExtendedMissing(x), Cell::ExtendedMissing(y)) => x == y,
        (Cell::Number(x), Cell::Number(y)) => {
            if x.is_nan() && y.is_nan() {
                true
            } else {
                x == y
            }
        }
        (Cell::String(x), Cell::String(y)) => x == y,
        _ => false,
    }
}

pub(super) fn is_ds_row_incomplete(ds: &Dataset, row: &[Cell], imp_cols: &[usize]) -> bool {
    imp_cols.iter().any(|&c| {
        row.get(c).is_some_and(is_soft_missing) && ds.variables.get(c).is_some()
    })
}

impl Interpreter {
    pub(super) fn assert_mi_set(&self) -> Result<MiStyle, String> {
        self.mi
            .style
            .clone()
            .ok_or_else(|| rc_err(119, "data not mi set; use -mi set- to set the data"))
    }

    /// Hydrate `self.mi` from `_dta[_mi_*]` characteristics on a freshly loaded or restored dataset.
    pub(crate) fn hydrate_mi_from_characteristics(&mut self, ds: &Dataset) {
        self.mi.reset();
        let marker = get_ds_char(ds, "_mi_marker");
        if marker.as_deref().map(str::trim) == Some("_mi_ds_1") {
            let style_str = get_ds_char(ds, "_mi_style").unwrap_or_default();
            let style_lc = style_str.trim().to_ascii_lowercase();
            if style_lc == "flongsep sub" {
                self.mi.is_flongsep_sub = true;
                self.mi.flongsep_sub_name =
                    get_ds_char(ds, "_mi_name").map(|s| s.trim().to_string());
                self.mi.flongsep_sub_m =
                    get_ds_char(ds, "_mi_m").and_then(|s| s.trim().parse::<usize>().ok());
                return;
            }
            let style = match style_lc.as_str() {
                "wide" => Some(MiStyle::Wide),
                "mlong" => Some(MiStyle::Mlong),
                "flong" => Some(MiStyle::Flong),
                "flongsep" => {
                    let nm = get_ds_char(ds, "_mi_name")
                        .map(|s| s.trim().to_string())
                        .unwrap_or_default();
                    Some(MiStyle::Flongsep(nm))
                }
                _ => None,
            };
            self.mi.style = style;
            self.mi.m_count = get_ds_char(ds, "_mi_M")
                .and_then(|s| s.trim().parse::<usize>().ok())
                .unwrap_or(0);
            self.mi.n_orig = get_ds_char(ds, "_mi_N")
                .and_then(|s| s.trim().parse::<usize>().ok())
                .unwrap_or_else(|| {
                    if let Some(mc) = ds.variable_index("_mi_m") {
                        ds.rows
                            .iter()
                            .filter(|r| r[mc].as_number().unwrap_or(-1.0) == 0.0)
                            .count()
                    } else {
                        ds.row_count()
                    }
                });
            self.mi.imputed_vars = get_ds_char(ds, "_mi_ivars")
                .map(|s| split_names(&s))
                .unwrap_or_default();
            self.mi.passive_vars = get_ds_char(ds, "_mi_pvars")
                .map(|s| split_names(&s))
                .unwrap_or_default();
            self.mi.regular_vars = get_ds_char(ds, "_mi_rvars")
                .map(|s| split_names(&s))
                .unwrap_or_default();
            self.mi.last_update =
                get_ds_char(ds, "_mi_update").and_then(|s| s.trim().parse::<f64>().ok());
            self.mi.expr_marker = get_ds_char(ds, "_mi_expr");
            return;
        }

        // Fallback compatibility for synthetic pre-imputed flong `.dta` files
        // containing `_mi_m` and `_mi_id` without `_dta[_mi_marker]`.
        if let Some(mc) = ds.variable_index("_mi_m") {
            if ds.variable_index("_mi_id").is_some() {
                let max_m = ds
                    .rows
                    .iter()
                    .filter_map(|r| r[mc].as_number())
                    .fold(0.0_f64, f64::max) as usize;
                let n0 = ds
                    .rows
                    .iter()
                    .filter(|r| r[mc].as_number().unwrap_or(-1.0) == 0.0)
                    .count();
                self.mi.style = Some(MiStyle::Flong);
                self.mi.m_count = max_m;
                self.mi.n_orig = n0;
            }
        }
    }

    /// Remove all `_dta[_mi_*]` characteristics from `ds`.
    pub(super) fn zap_mi_chars(ds: &mut Dataset) {
        ds.characteristics.retain(|c| {
            !(matches!(c.target(), CharacteristicTarget::Dataset) && c.name().starts_with("_mi_"))
        });
    }

    /// Synchronize `self.mi` into `_dta[_mi_*]` characteristics of `self.dataset`.
    pub(crate) fn sync_mi_chars(&mut self) {
        let Some(ref style) = self.mi.style else {
            if let Some(ds) = self.dataset.as_mut() {
                Self::zap_mi_chars(ds);
            }
            return;
        };
        let style_str = style.as_str().to_string();
        let fs_name = style.flongsep_name().map(str::to_string);
        let m_count = self.mi.m_count;
        let ivars = self.mi.imputed_vars.join(" ");
        let pvars = self.mi.passive_vars.join(" ");
        let rvars = self.mi.regular_vars.join(" ");
        let upd = self.mi.last_update;

        let Some(ds) = self.dataset.as_mut() else {
            return;
        };
        let n_orig = if let Some(mc) = ds.variable_index("_mi_m") {
            ds.rows
                .iter()
                .filter(|r| r[mc].as_number().unwrap_or(-1.0) == 0.0)
                .count()
        } else {
            ds.row_count()
        };
        let n_marginal = if style_str == "mlong" {
            if let Some(miss_c) = ds.variable_index("_mi_miss") {
                if let Some(mc) = ds.variable_index("_mi_m") {
                    ds.rows
                        .iter()
                        .filter(|r| {
                            r[mc].as_number().unwrap_or(-1.0) == 0.0
                                && r[miss_c].as_number().unwrap_or(0.0) == 1.0
                        })
                        .count()
                } else {
                    0
                }
            } else {
                0
            }
        } else {
            0
        };
        self.mi.n_orig = n_orig;

        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_marker", "_mi_ds_1");
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_style", &style_str);
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_M", &m_count.to_string());
        if matches!(style_str.as_str(), "mlong" | "flong" | "flongsep") {
            let _ =
                ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_N", &n_orig.to_string());
        } else {
            let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_N", "");
        }
        if style_str == "mlong" {
            let _ = ds.set_characteristic(
                CharacteristicTarget::Dataset,
                "_mi_n",
                &n_marginal.to_string(),
            );
        } else {
            let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_n", "");
        }
        if let Some(name) = fs_name {
            let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_name", &name);
        } else {
            let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_name", "");
        }
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_ivars", &ivars);
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_pvars", &pvars);
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_rvars", &rvars);
        if let Some(ts) = upd {
            let _ = ds.set_characteristic(
                CharacteristicTarget::Dataset,
                "_mi_update",
                &format!("{ts:.0}"),
            );
        }
    }

    pub(super) fn touch_mi_update(&mut self) {
        self.mi.last_update = Some(current_tc_seconds());
        self.sync_mi_chars();
    }

    pub(super) fn write_flongsep_sub(
        &self,
        name: &str,
        m: usize,
        mut ds: Dataset,
    ) -> Result<(), String> {
        // Ensure flongsep sub has no _mi_miss or _mi_m columns, only _mi_id
        let _ = ds.drop_variable("_mi_miss");
        let _ = ds.drop_variable("_mi_m");
        if ds.variable_index("_mi_id").is_none() {
            let n = ds.row_count();
            let ids: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
            ds.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
        }
        Self::zap_mi_chars(&mut ds);
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_marker", "_mi_ds_1");
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_style", "flongsep sub");
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_name", name);
        let _ = ds.set_characteristic(CharacteristicTarget::Dataset, "_mi_m", &m.to_string());
        let path = flongsep_sub_path(&self.cwd, name, m);
        ds.to_dta(&path)
    }

    pub(super) fn read_flongsep_sub(&self, name: &str, m: usize) -> Result<Dataset, String> {
        let path = flongsep_sub_path(&self.cwd, name, m);
        if !path.exists() {
            return Err(rc_err(
                601,
                format!("flongsep file {} not found", path.display()),
            ));
        }
        Dataset::from_dta(&path)
    }

    pub(super) fn save_flongsep_m0(&mut self, name: &str) -> Result<(), String> {
        self.sync_mi_chars();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let path = flongsep_m0_path(&self.cwd, name);
        ds.to_dta(&path)?;
        self.globals
            .insert("S_FN".to_string(), path.display().to_string());
        self.data_changed = false;
        Ok(())
    }

    pub(super) fn extract_mi_m0_dataset(&self) -> Result<Dataset, String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if let Some(m_col) = ds.variable_index("_mi_m") {
            let mut m0 = ds.clone();
            m0.rows
                .retain(|r| r[m_col].as_number().unwrap_or(0.0) == 0.0);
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
            if matches!(self.mi.style, Some(MiStyle::Wide)) {
                let max_m = ds
                    .variables
                    .iter()
                    .filter_map(|v| parse_wide_var(&v.name).map(|(m, _)| m))
                    .max()
                    .unwrap_or(0);
                return max_m;
            }
        }
        0
    }

    pub(super) fn build_completed_dataset(&self, m_num: usize) -> Result<Dataset, String> {
        if m_num == 0 {
            return self.extract_mi_m0_dataset();
        }
        let build_m0_order = |ds: &Dataset| -> HashMap<i64, usize> {
            let mut order = HashMap::new();
            let Some(id_col) = ds.variable_index("_mi_id") else {
                return order;
            };
            let m_col_opt = ds.variable_index("_mi_m");
            let mut pos = 0usize;
            for r in &ds.rows {
                if let Some(mc) = m_col_opt {
                    if r[mc].as_number().unwrap_or(-1.0) != 0.0 {
                        continue;
                    }
                }
                if let Some(id_v) = r[id_col].as_number() {
                    order.insert(id_v.round() as i64, pos);
                    pos += 1;
                }
            }
            order
        };
        if let Some(MiStyle::Flongsep(ref name)) = self.mi.style {
            let mut sub = self.read_flongsep_sub(name, m_num)?;
            if let Some(id_col) = sub.variable_index("_mi_id") {
                let m0_order = self
                    .dataset
                    .as_ref()
                    .map(build_m0_order)
                    .unwrap_or_default();
                sub.rows.sort_by(|a, b| {
                    let fa = a[id_col].as_number().unwrap_or(f64::INFINITY);
                    let fb = b[id_col].as_number().unwrap_or(f64::INFINITY);
                    let ka = if fa.is_finite() {
                        m0_order.get(&(fa.round() as i64)).copied().unwrap_or(usize::MAX)
                    } else {
                        usize::MAX
                    };
                    let kb = if fb.is_finite() {
                        m0_order.get(&(fb.round() as i64)).copied().unwrap_or(usize::MAX)
                    } else {
                        usize::MAX
                    };
                    ka.cmp(&kb).then_with(|| fa.total_cmp(&fb))
                });
            }
            return Ok(sub);
        }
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
            }
            if let Some(id_col) = ds.variable_index("_mi_id") {
                let m0_order = build_m0_order(ds);
                m_rows.sort_by(|a, b| {
                    let fa = a[id_col].as_number().unwrap_or(f64::INFINITY);
                    let fb = b[id_col].as_number().unwrap_or(f64::INFINITY);
                    let ka = if fa.is_finite() {
                        m0_order.get(&(fa.round() as i64)).copied().unwrap_or(usize::MAX)
                    } else {
                        usize::MAX
                    };
                    let kb = if fb.is_finite() {
                        m0_order.get(&(fb.round() as i64)).copied().unwrap_or(usize::MAX)
                    } else {
                        usize::MAX
                    };
                    ka.cmp(&kb).then_with(|| fa.total_cmp(&fb))
                });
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

    pub(super) fn strip_mi_vars_and_chars(ds: &mut Dataset) {
        let drop_names: Vec<String> = ds
            .variables
            .iter()
            .filter(|v| is_mi_system_var(&v.name) || is_wide_imp_var(&v.name))
            .map(|v| v.name.clone())
            .collect();
        for name in drop_names {
            let _ = ds.drop_variable(&name);
        }
        Self::zap_mi_chars(ds);
    }

    /// Perform `mi update`: verify and repair consistency across m=0..M.
    pub(super) fn exec_mi_update(&mut self, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let m_count = self.detect_mi_m_count();

        // Check registered variables still exist in m=0
        let ds_ref = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mut dropped_ivars = Vec::new();
        let mut dropped_pvars = Vec::new();
        let mut dropped_rvars = Vec::new();
        for v in &self.mi.imputed_vars {
            if ds_ref.variable_index(v).is_none() {
                dropped_ivars.push(v.clone());
            }
        }
        for v in &self.mi.passive_vars {
            if ds_ref.variable_index(v).is_none() {
                dropped_pvars.push(v.clone());
            }
        }
        for v in &self.mi.regular_vars {
            if ds_ref.variable_index(v).is_none() {
                dropped_rvars.push(v.clone());
            }
        }
        if !dropped_ivars.is_empty() {
            self.mi.imputed_vars.retain(|v| !dropped_ivars.contains(v));
            if !quiet {
                for v in &dropped_ivars {
                    println!("(imputed variable {v} unregistered because not in m=0)");
                }
            }
        }
        if !dropped_pvars.is_empty() {
            self.mi.passive_vars.retain(|v| !dropped_pvars.contains(v));
            if !quiet {
                for v in &dropped_pvars {
                    println!("(passive variable {v} unregistered because not in m=0)");
                }
            }
        }
        if !dropped_rvars.is_empty() {
            self.mi.regular_vars.retain(|v| !dropped_rvars.contains(v));
            if !quiet {
                for v in &dropped_rvars {
                    println!("(regular variable {v} unregistered because not in m=0)");
                }
            }
        }

        match style {
            MiStyle::Wide => {
                let ds = self.dataset.as_mut().unwrap();
                let n = ds.row_count();
                if ds.variable_index("_mi_miss").is_none() {
                    ds.add_variable(
                        "_mi_miss".to_string(),
                        VariableType::Byte,
                        vec![Cell::Number(0.0); n],
                    )?;
                }
                let miss_col = ds.column_index("_mi_miss")?;
                let imp_cols: Vec<usize> = self
                    .mi
                    .imputed_vars
                    .iter()
                    .filter_map(|v| ds.variable_index(v))
                    .collect();
                let mut now_complete = 0usize;
                let mut now_incomplete = 0usize;
                for r in 0..n {
                    let old_miss = ds.rows[r][miss_col].as_number().unwrap_or(0.0) != 0.0;
                    let new_miss = is_ds_row_incomplete(ds, &ds.rows[r], &imp_cols);
                    if old_miss && !new_miss {
                        now_complete += 1;
                    } else if !old_miss && new_miss {
                        now_incomplete += 1;
                    }
                    ds.rows[r][miss_col] = Cell::Number(if new_miss { 1.0 } else { 0.0 });
                }
                // Drop orphaned wide vars for unregistered/dropped vars
                let mut imp_pas = self.mi.imputed_vars.clone();
                for v in &self.mi.passive_vars {
                    if !imp_pas.contains(v) {
                        imp_pas.push(v.clone());
                    }
                }
                let to_drop: Vec<String> = ds
                    .variables
                    .iter()
                    .filter_map(|v| {
                        let (m, base) = parse_wide_var(&v.name)?;
                        if m > m_count || !imp_pas.iter().any(|p| p == base) {
                            Some(v.name.clone())
                        } else {
                            None
                        }
                    })
                    .collect();
                for nm in &to_drop {
                    let _ = ds.drop_variable(nm);
                }
                // Ensure every ivar/pvar has _1_.._M_ and nonmissing m=0 imputed / complete m=0 passive are synced
                let mut fixed_vals = 0usize;
                for m in 1..=m_count {
                    for vname in &imp_pas {
                        let Some(src_c) = ds.variable_index(vname) else {
                            continue;
                        };
                        let wide_name = format!("_{m}_{vname}");
                        let is_ivar = self.mi.imputed_vars.contains(vname);
                        if ds.variable_index(&wide_name).is_none() {
                            let stype = ds.variables[src_c].storage_type;
                            let vals: Vec<Cell> =
                                ds.rows.iter().map(|r| r[src_c].clone()).collect();
                            ds.add_variable(wide_name, stype, vals)?;
                            continue;
                        }
                        let dst_c = ds.column_index(&wide_name)?;
                        for r in 0..n {
                            let should_sync = if is_ivar {
                                !is_soft_missing(&ds.rows[r][src_c])
                            } else {
                                ds.rows[r][miss_col].as_number().unwrap_or(0.0) == 0.0
                            };
                            if should_sync && !cells_equal(&ds.rows[r][dst_c], &ds.rows[r][src_c]) {
                                ds.rows[r][dst_c] = ds.rows[r][src_c].clone();
                                fixed_vals += 1;
                            }
                        }
                    }
                }
                if !quiet {
                    if now_complete > 0 {
                        println!("({now_complete} m=0 obs now marked as complete)");
                    }
                    if now_incomplete > 0 {
                        println!("({now_incomplete} m=0 obs now marked as incomplete)");
                    }
                    if fixed_vals > 0 {
                        println!("({fixed_vals} values updated in m>0 to match m=0)");
                    }
                }
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let is_mlong = style == MiStyle::Mlong;
                let ds = self.dataset.as_mut().unwrap();
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let miss_col = ds.column_index("_mi_miss")?;
                let imp_cols: Vec<usize> = self
                    .mi
                    .imputed_vars
                    .iter()
                    .filter_map(|v| ds.variable_index(v))
                    .collect();
                let pas_cols: Vec<usize> = self
                    .mi
                    .passive_vars
                    .iter()
                    .filter_map(|v| ds.variable_index(v))
                    .collect();
                let reg_cols: Vec<usize> = self
                    .mi
                    .regular_vars
                    .iter()
                    .filter_map(|v| ds.variable_index(v))
                    .collect();

                // Gather m=0 rows and update _mi_miss / _mi_id if needed
                let mut m0_idxs: Vec<usize> = Vec::new();
                let mut now_complete = 0usize;
                let mut now_incomplete = 0usize;
                let mut m0_by_id: HashMap<i64, usize> = HashMap::new();
                let mut max_id = 0i64;
                for r in 0..ds.row_count() {
                    if ds.rows[r][m_col].as_number().unwrap_or(-1.0) == 0.0 {
                        m0_idxs.push(r);
                        let id = ds.rows[r][id_col].as_number().unwrap_or(0.0).round() as i64;
                        if id > 0 {
                            m0_by_id.insert(id, r);
                            if id > max_id {
                                max_id = id;
                            }
                        }
                        let old_miss = ds.rows[r][miss_col].as_number().unwrap_or(0.0) != 0.0;
                        let new_miss = is_ds_row_incomplete(ds, &ds.rows[r], &imp_cols);
                        if old_miss && !new_miss {
                            now_complete += 1;
                        } else if !old_miss && new_miss {
                            now_incomplete += 1;
                        }
                        ds.rows[r][miss_col] = Cell::Number(if new_miss { 1.0 } else { 0.0 });
                    }
                }

                // Assign IDs if missing or duplicate
                let id_updated = m0_by_id.len() != m0_idxs.len();
                if id_updated {
                    m0_by_id.clear();
                    for (idx, &r) in m0_idxs.iter().enumerate() {
                        let new_id = (idx + 1) as i64;
                        ds.rows[r][id_col] = Cell::Number(new_id as f64);
                        m0_by_id.insert(new_id, r);
                    }
                }

                // Filter orphaned m>0 rows (and complete m>0 rows for mlong)
                let before_len = ds.row_count();
                let mut kept = Vec::with_capacity(before_len);
                let mut dropped_obs = 0usize;
                let mut fixed_vals = 0usize;
                let mut m_present: HashMap<(usize, i64), ()> = HashMap::new();
                for r in 0..before_len {
                    let mv = ds.rows[r][m_col].as_number().unwrap_or(-1.0).round() as i64;
                    if mv == 0 {
                        kept.push(ds.rows[r].clone());
                        continue;
                    }
                    if mv < 0 || (mv as usize) > m_count {
                        dropped_obs += 1;
                        continue;
                    }
                    let id = ds.rows[r][id_col].as_number().unwrap_or(-1.0).round() as i64;
                    let Some(&m0_r) = m0_by_id.get(&id) else {
                        dropped_obs += 1;
                        continue;
                    };
                    let is_inc = ds.rows[m0_r][miss_col].as_number().unwrap_or(0.0) == 1.0;
                    if is_mlong && !is_inc {
                        dropped_obs += 1;
                        continue;
                    }
                    let mut row = ds.rows[r].clone();
                    row[miss_col] = Cell::Missing;
                    // Sync regular vars
                    for &c in &reg_cols {
                        if !cells_equal(&row[c], &ds.rows[m0_r][c]) {
                            row[c] = ds.rows[m0_r][c].clone();
                            fixed_vals += 1;
                        }
                    }
                    // Sync non-soft-missing imputed vars
                    for &c in &imp_cols {
                        if !is_soft_missing(&ds.rows[m0_r][c])
                            && !cells_equal(&row[c], &ds.rows[m0_r][c])
                        {
                            row[c] = ds.rows[m0_r][c].clone();
                            fixed_vals += 1;
                        }
                    }
                    // Sync complete-obs passive vars
                    if !is_inc {
                        for &c in &pas_cols {
                            if !cells_equal(&row[c], &ds.rows[m0_r][c]) {
                                row[c] = ds.rows[m0_r][c].clone();
                                fixed_vals += 1;
                            }
                        }
                    }
                    m_present.insert((mv as usize, id), ());
                    kept.push(row);
                }

                // Add missing m>0 rows for incomplete obs (mlong) or all obs (flong)
                let mut added_obs = 0usize;
                for m in 1..=m_count {
                    for &m0_r in &m0_idxs {
                        let id = ds.rows[m0_r][id_col].as_number().unwrap_or(0.0).round() as i64;
                        let is_inc = ds.rows[m0_r][miss_col].as_number().unwrap_or(0.0) == 1.0;
                        if is_mlong && !is_inc {
                            continue;
                        }
                        if !m_present.contains_key(&(m, id)) {
                            let mut new_row = ds.rows[m0_r].clone();
                            new_row[m_col] = Cell::Number(m as f64);
                            new_row[miss_col] = Cell::Missing;
                            kept.push(new_row);
                            added_obs += 1;
                        }
                    }
                }
                ds.rows = kept;

                if !quiet {
                    if id_updated {
                        println!(
                            "(system variable _mi_id updated because of changed number of obs)"
                        );
                    }
                    if dropped_obs > 0 {
                        println!("({dropped_obs} m>0 obs dropped because of dropped obs in m=0)");
                    }
                    if added_obs > 0 {
                        println!("({added_obs} m>0 obs added to match m=0)");
                    }
                    if now_complete > 0 {
                        println!("({now_complete} m=0 obs now marked as complete)");
                    }
                    if now_incomplete > 0 {
                        println!("({now_incomplete} m=0 obs now marked as incomplete)");
                    }
                    if fixed_vals > 0 {
                        println!("({fixed_vals} values updated in m>0 to match m=0)");
                    }
                }
            }
            MiStyle::Flongsep(ref name) => {
                let name = name.clone();
                let mut m0 = self.dataset.as_ref().unwrap().clone();
                let n = m0.row_count();
                if m0.variable_index("_mi_miss").is_none() {
                    m0.add_variable(
                        "_mi_miss".to_string(),
                        VariableType::Byte,
                        vec![Cell::Number(0.0); n],
                    )?;
                }
                if m0.variable_index("_mi_id").is_none() {
                    let ids: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
                    m0.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                }
                let miss_col = m0.column_index("_mi_miss")?;
                let id_col = m0.column_index("_mi_id")?;
                let imp_cols: Vec<usize> = self
                    .mi
                    .imputed_vars
                    .iter()
                    .filter_map(|v| m0.variable_index(v))
                    .collect();
                let mut now_complete = 0usize;
                let mut now_incomplete = 0usize;
                let mut m0_by_id: HashMap<i64, usize> = HashMap::new();
                for r in 0..n {
                    let old_miss = m0.rows[r][miss_col].as_number().unwrap_or(0.0) != 0.0;
                    let new_miss = is_ds_row_incomplete(&m0, &m0.rows[r], &imp_cols);
                    if old_miss && !new_miss {
                        now_complete += 1;
                    } else if !old_miss && new_miss {
                        now_incomplete += 1;
                    }
                    m0.rows[r][miss_col] = Cell::Number(if new_miss { 1.0 } else { 0.0 });
                    let id = m0.rows[r][id_col].as_number().unwrap_or(0.0).round() as i64;
                    if id > 0 {
                        m0_by_id.insert(id, r);
                    }
                }
                let mut dropped_total = 0usize;
                let mut fixed_total = 0usize;
                let m0_vars: Vec<String> = m0
                    .variables
                    .iter()
                    .filter(|v| v.name != "_mi_miss")
                    .map(|v| v.name.clone())
                    .collect();
                for m in 1..=m_count {
                    let mut sub = self.read_flongsep_sub(&name, m)?;
                    // Drop variables not in m=0
                    let extra_vars: Vec<String> = sub
                        .variables
                        .iter()
                        .filter(|v| !m0_vars.contains(&v.name))
                        .map(|v| v.name.clone())
                        .collect();
                    for ev in &extra_vars {
                        let _ = sub.drop_variable(ev);
                        if !quiet {
                            println!("(variable {ev} dropped in m>0)");
                        }
                    }
                    let sub_id_col = sub.column_index("_mi_id")?;
                    // Add variables present in m=0 but missing in sub
                    let mut sub_by_id: HashMap<i64, usize> = HashMap::new();
                    let mut kept_rows = Vec::new();
                    for r in 0..sub.row_count() {
                        let id = sub.rows[r][sub_id_col].as_number().unwrap_or(-1.0).round() as i64;
                        if m0_by_id.contains_key(&id) {
                            sub_by_id.insert(id, kept_rows.len());
                            kept_rows.push(sub.rows[r].clone());
                        } else {
                            dropped_total += 1;
                        }
                    }
                    sub.rows = kept_rows;
                    // Add missing rows for IDs in m=0 not in sub
                    for r0 in 0..n {
                        let id = m0.rows[r0][id_col].as_number().unwrap_or(0.0).round() as i64;
                        if let std::collections::hash_map::Entry::Vacant(e) = sub_by_id.entry(id) {
                            let mut nr = vec![Cell::Missing; sub.variables.len()];
                            for (sc, sv) in sub.variables.iter().enumerate() {
                                if let Some(mc) = m0.variable_index(&sv.name) {
                                    nr[sc] = m0.rows[r0][mc].clone();
                                }
                            }
                            e.insert(sub.rows.len());
                            sub.rows.push(nr);
                        }
                    }
                    // Add new columns from m=0
                    for vname in &m0_vars {
                        if sub.variable_index(vname).is_none() {
                            let mc = m0.column_index(vname)?;
                            let stype = m0.variables[mc].storage_type;
                            let vals: Vec<Cell> = (0..sub.row_count())
                                .map(|sr| {
                                    let id =
                                        sub.rows[sr][sub_id_col].as_number().unwrap_or(0.0).round()
                                            as i64;
                                    m0_by_id
                                        .get(&id)
                                        .map(|&r0| m0.rows[r0][mc].clone())
                                        .unwrap_or(Cell::Missing)
                                })
                                .collect();
                            sub.add_variable(vname.clone(), stype, vals)?;
                        }
                    }
                    // Sync regular, nonmissing imputed, complete passive
                    for sr in 0..sub.row_count() {
                        let id = sub.rows[sr][sub_id_col].as_number().unwrap_or(0.0).round() as i64;
                        let Some(&r0) = m0_by_id.get(&id) else {
                            continue;
                        };
                        let is_inc = m0.rows[r0][miss_col].as_number().unwrap_or(0.0) == 1.0;
                        for vname in &self.mi.regular_vars {
                            if let (Some(sc), Some(mc)) =
                                (sub.variable_index(vname), m0.variable_index(vname))
                            {
                                if !cells_equal(&sub.rows[sr][sc], &m0.rows[r0][mc]) {
                                    sub.rows[sr][sc] = m0.rows[r0][mc].clone();
                                    fixed_total += 1;
                                }
                            }
                        }
                        for vname in &self.mi.imputed_vars {
                            if let (Some(sc), Some(mc)) =
                                (sub.variable_index(vname), m0.variable_index(vname))
                            {
                                if !is_soft_missing(&m0.rows[r0][mc])
                                    && !cells_equal(&sub.rows[sr][sc], &m0.rows[r0][mc])
                                {
                                    sub.rows[sr][sc] = m0.rows[r0][mc].clone();
                                    fixed_total += 1;
                                }
                            }
                        }
                        if !is_inc {
                            for vname in &self.mi.passive_vars {
                                if let (Some(sc), Some(mc)) =
                                    (sub.variable_index(vname), m0.variable_index(vname))
                                {
                                    if !cells_equal(&sub.rows[sr][sc], &m0.rows[r0][mc]) {
                                        sub.rows[sr][sc] = m0.rows[r0][mc].clone();
                                        fixed_total += 1;
                                    }
                                }
                            }
                        }
                    }
                    self.write_flongsep_sub(&name, m, sub)?;
                }
                self.dataset = Some(m0);
                if !quiet {
                    if dropped_total > 0 {
                        println!("({dropped_total} m>0 obs dropped because of dropped obs in m=0)");
                    }
                    if now_complete > 0 {
                        println!("({now_complete} m=0 obs now marked as complete)");
                    }
                    if now_incomplete > 0 {
                        println!("({now_incomplete} m=0 obs now marked as incomplete)");
                    }
                    if fixed_total > 0 {
                        println!("({fixed_total} values updated in m>0 to match m=0)");
                    }
                }
            }
        }
        self.touch_mi_update();
        if let Some(MiStyle::Flongsep(name)) = self.mi.style.clone() {
            self.save_flongsep_m0(&name)?;
        }
        Ok(())
    }

    pub(super) fn maybe_auto_update(&mut self, noupdate: bool, quiet: bool) -> Result<(), String> {
        if !noupdate {
            self.exec_mi_update(quiet)?;
        }
        Ok(())
    }
}
