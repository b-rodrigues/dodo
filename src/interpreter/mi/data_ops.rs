use super::state::is_ds_row_incomplete;
use super::*;
use crate::output::println;

/// Expand a braced filename list like `ds{1-5}imp` or `ds{a,b,c}` into concrete names.
pub(super) fn expand_using_filelist(raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        let t = strip_quotes(tok);
        if let (Some(l), Some(r)) = (t.find('{'), t.find('}')) {
            if l < r {
                let prefix = &t[..l];
                let inner = &t[l + 1..r];
                let suffix = &t[r + 1..];
                if inner.contains(',') {
                    for part in inner.split(',') {
                        out.push(format!("{prefix}{}{suffix}", part.trim()));
                    }
                    continue;
                } else if let Some((a_s, b_s)) = inner.split_once('-') {
                    if let (Ok(a), Ok(b)) =
                        (a_s.trim().parse::<usize>(), b_s.trim().parse::<usize>())
                    {
                        if a <= b {
                            for v in a..=b {
                                out.push(format!("{prefix}{v}{suffix}"));
                            }
                        } else {
                            for v in (b..=a).rev() {
                                out.push(format!("{prefix}{v}{suffix}"));
                            }
                        }
                        continue;
                    }
                }
            }
        }
        out.push(t.to_string());
    }
    Ok(out)
}

impl Interpreter {
    /// Extract `(style, m0, Vec<completed_m>)` with MI helper columns stripped from `m0` and each `completed_m`.
    pub(super) fn unpack_mi_parts(
        &self,
    ) -> Result<
        (
            MiStyle,
            Dataset,
            Vec<Dataset>,
            Vec<String>,
            Vec<String>,
            Vec<String>,
        ),
        String,
    > {
        let style = self.assert_mi_set()?;
        let m_count = self.detect_mi_m_count();
        let mut m0 = self.extract_mi_m0_dataset()?;
        Self::strip_mi_vars_and_chars(&mut m0);
        let mut completed = Vec::with_capacity(m_count);
        for m in 1..=m_count {
            let mut cm = self.build_completed_dataset(m)?;
            Self::strip_mi_vars_and_chars(&mut cm);
            completed.push(cm);
        }
        Ok((
            style,
            m0,
            completed,
            self.mi.imputed_vars.clone(),
            self.mi.passive_vars.clone(),
            self.mi.regular_vars.clone(),
        ))
    }

    /// Rebuild dataset in memory (and flongsep subfiles on disk) from stripped `(m0, completed)`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn repack_mi_parts(
        &mut self,
        style: MiStyle,
        mut m0: Dataset,
        completed: Vec<Dataset>,
        ivars: Vec<String>,
        pvars: Vec<String>,
        rvars: Vec<String>,
        quiet: bool,
    ) -> Result<(), String> {
        let m_count = completed.len();
        let n0 = m0.row_count();
        let ivars: Vec<String> = ivars
            .into_iter()
            .filter(|v| m0.variable_index(v).is_some())
            .collect();
        let pvars: Vec<String> = pvars
            .into_iter()
            .filter(|v| m0.variable_index(v).is_some() && !ivars.contains(v))
            .collect();
        let rvars: Vec<String> = rvars
            .into_iter()
            .filter(|v| m0.variable_index(v).is_some() && !ivars.contains(v) && !pvars.contains(v))
            .collect();
        let imp_cols: Vec<usize> = ivars.iter().filter_map(|v| m0.variable_index(v)).collect();
        let miss_flags: Vec<Cell> = m0
            .rows
            .iter()
            .map(|r| {
                Cell::Number(if is_ds_row_incomplete(&m0, r, &imp_cols) {
                    1.0
                } else {
                    0.0
                })
            })
            .collect();
        let mut imp_pas = ivars.clone();
        for v in &pvars {
            if !imp_pas.contains(v) {
                imp_pas.push(v.clone());
            }
        }

        match style {
            MiStyle::Wide => {
                m0.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for vname in &imp_pas {
                        if let Some(c) = comp.variable_index(vname) {
                            let stype = comp.variables[c].storage_type;
                            let vals: Vec<Cell> = comp.rows.iter().map(|r| r[c].clone()).collect();
                            m0.add_variable(format!("_{m_num}_{vname}"), stype, vals)?;
                        }
                    }
                }
                self.dataset = Some(m0);
                self.mi.style = Some(MiStyle::Wide);
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let is_mlong = style == MiStyle::Mlong;
                m0.add_variable(
                    "_mi_miss".to_string(),
                    VariableType::Byte,
                    miss_flags.clone(),
                )?;
                m0.add_variable(
                    "_mi_m".to_string(),
                    VariableType::Long,
                    vec![Cell::Number(0.0); n0],
                )?;
                let ids: Vec<Cell> = (1..=n0).map(|i| Cell::Number(i as f64)).collect();
                m0.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                let m_col = m0.column_index("_mi_m")?;
                let id_col = m0.column_index("_mi_id")?;
                let miss_col = m0.column_index("_mi_miss")?;
                let base_vars: Vec<String> = m0.variables.iter().map(|v| v.name.clone()).collect();
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for (r_idx, mf) in miss_flags.iter().enumerate().take(n0) {
                        if is_mlong && mf.as_number().unwrap_or(0.0) == 0.0 {
                            continue;
                        }
                        let mut nr = vec![Cell::Missing; base_vars.len()];
                        for (dc, vn) in base_vars.iter().enumerate() {
                            if let Some(sc) = comp.variable_index(vn) {
                                if r_idx < comp.row_count() {
                                    nr[dc] = comp.rows[r_idx][sc].clone();
                                }
                            }
                        }
                        nr[m_col] = Cell::Number(m_num as f64);
                        nr[id_col] = Cell::Number((r_idx + 1) as f64);
                        nr[miss_col] = Cell::Missing;
                        m0.rows.push(nr);
                    }
                }
                self.dataset = Some(m0);
                self.mi.style = Some(style);
            }
            MiStyle::Flongsep(ref name) => {
                m0.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                let ids: Vec<Cell> = (1..=n0).map(|i| Cell::Number(i as f64)).collect();
                m0.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                for (m_idx, comp) in completed.into_iter().enumerate() {
                    self.write_flongsep_sub(name, m_idx + 1, comp)?;
                }
                self.dataset = Some(m0);
                self.mi.style = Some(MiStyle::Flongsep(name.clone()));
            }
        }
        self.mi.m_count = m_count;
        self.mi.n_orig = n0;
        self.mi.imputed_vars = ivars;
        self.mi.passive_vars = pvars;
        self.mi.regular_vars = rvars;
        self.touch_mi_update();
        if let Some(MiStyle::Flongsep(name)) = self.mi.style.clone() {
            self.save_flongsep_m0(&name)?;
        }
        let _ = quiet;
        Ok(())
    }

    fn load_using_mi_parts(
        &mut self,
        fname_raw: &str,
    ) -> Result<
        (
            bool,
            Dataset,
            Vec<Dataset>,
            Vec<String>,
            Vec<String>,
            Vec<String>,
        ),
        String,
    > {
        let mut path = self.resolve_path(strip_quotes(fname_raw.trim()))?;
        if path.extension().is_none() {
            path.set_extension("dta");
        }
        if !path.exists() {
            return Err(rc_err(601, format!("file {} not found", path.display())));
        }
        let saved_ds = self.dataset.clone();
        let saved_mi = self.mi.clone();
        let uds = Dataset::from_dta(&path)?;
        self.hydrate_mi_from_characteristics(&uds);
        let is_mi = self.mi.is_set();
        self.dataset = Some(uds);
        let res = if is_mi {
            self.unpack_mi_parts()
                .map(|(_, m0, comps, iv, pv, rv)| (true, m0, comps, iv, pv, rv))
        } else {
            let mut m0 = self.dataset.take().unwrap();
            Self::strip_mi_vars_and_chars(&mut m0);
            Ok((false, m0, Vec::new(), Vec::new(), Vec::new(), Vec::new()))
        };
        self.dataset = saved_ds;
        self.mi = saved_mi;
        res
    }

    fn key_string(ds: &Dataset, r: usize, key_vars: &[String]) -> Result<String, String> {
        let mut parts = Vec::with_capacity(key_vars.len());
        for v in key_vars {
            let c = ds.column_index(v)?;
            parts.push(match &ds.rows[r][c] {
                Cell::Number(x) => format!("N:{x:.15e}"),
                Cell::String(s) => format!("S:{s}"),
                Cell::Missing => "M:.".to_string(),
                Cell::ExtendedMissing(ch) => format!("E:{ch}"),
            });
        }
        Ok(parts.join("\x1f"))
    }

    pub(super) fn exec_mi_add(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let using_pos = find_using_keyword(main)
            .ok_or_else(|| rc_err(198, "mi add requires 'using filename'"))?;
        let key_vars = split_names(main[..using_pos].trim());
        if key_vars.is_empty() {
            return Err(rc_err(198, "mi add requires match varlist"));
        }
        let fname = main[using_pos + 5..].trim();
        let mut assert_master = false;
        let mut assert_match = false;
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["assert"]) {
                let a = inner.trim().to_ascii_lowercase();
                if a == "master" {
                    assert_master = true;
                } else if a == "match" {
                    assert_match = true;
                } else {
                    return Err(rc_err(198, format!("invalid assert({inner})")));
                }
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let (style, m0, mut completed, ivars, pvars, rvars) = self.unpack_mi_parts()?;
        for kv in &key_vars {
            if ivars.contains(kv) || pvars.contains(kv) {
                return Err(rc_err(
                    198,
                    format!("match variable '{kv}' cannot be registered as imputed or passive"),
                ));
            }
        }
        let (u_is_mi, u_m0, u_comps, _, _, _) = self.load_using_mi_parts(fname)?;
        if !u_is_mi {
            return Err(rc_err(119, "using dataset is not mi set"));
        }

        let mut master_keys: HashMap<String, usize> = HashMap::new();
        for r in 0..m0.row_count() {
            let k = Self::key_string(&m0, r, &key_vars)?;
            if master_keys.insert(k.clone(), r).is_some() {
                return Err(rc_err(
                    459,
                    format!("mi add: match variable(s) do not uniquely identify observations in master ({k})"),
                ));
            }
        }
        let mut using_keys: HashMap<String, usize> = HashMap::new();
        for r in 0..u_m0.row_count() {
            let k = Self::key_string(&u_m0, r, &key_vars)?;
            if using_keys.insert(k.clone(), r).is_some() {
                return Err(rc_err(
                    459,
                    format!("mi add: match variable(s) do not uniquely identify observations in using ({k})"),
                ));
            }
        }
        let unmatched_m = master_keys
            .keys()
            .filter(|k| !using_keys.contains_key(*k))
            .count();
        let unmatched_u = using_keys
            .keys()
            .filter(|k| !master_keys.contains_key(*k))
            .count();
        if assert_master && unmatched_m > 0 {
            return Err(rc_err(
                459,
                format!("mi add: {unmatched_m} unmatched master observations"),
            ));
        }
        if assert_match && (unmatched_m > 0 || unmatched_u > 0) {
            return Err(rc_err(
                459,
                format!(
                    "mi add: {unmatched_m} unmatched master and {unmatched_u} unmatched using observations"
                ),
            ));
        }

        let mut imputed_f = Vec::new();
        let mut imputed_nf = Vec::new();
        for v in &ivars {
            if u_m0.variable_index(v).is_some() {
                imputed_f.push(v.clone());
            } else {
                imputed_nf.push(v.clone());
            }
        }
        let added_m = u_comps.len();
        for ucomp in u_comps {
            let mut new_c = m0.clone();
            for r in 0..m0.row_count() {
                let k = Self::key_string(&m0, r, &key_vars)?;
                if let Some(&ur) = using_keys.get(&k) {
                    if ur < ucomp.row_count() {
                        for v in ivars.iter().chain(pvars.iter()) {
                            if let (Some(dc), Some(sc)) =
                                (new_c.variable_index(v), ucomp.variable_index(v))
                            {
                                new_c.rows[r][dc] = ucomp.rows[ur][sc].clone();
                            }
                        }
                    }
                }
            }
            completed.push(new_c);
        }
        let total_m = completed.len();
        self.repack_mi_parts(style, m0, completed, ivars, pvars, rvars, quiet)?;

        self.r_results.clear();
        self.r_results
            .insert("m".to_string(), Cell::Number(added_m as f64));
        self.r_results
            .insert("unmatched_m".to_string(), Cell::Number(unmatched_m as f64));
        self.r_results
            .insert("unmatched_u".to_string(), Cell::Number(unmatched_u as f64));
        self.r_results
            .insert("imputed_f".to_string(), Cell::String(imputed_f.join(" ")));
        self.r_results
            .insert("imputed_nf".to_string(), Cell::String(imputed_nf.join(" ")));

        if !quiet {
            println!("({added_m} imputations added; M={total_m})");
            for v in &imputed_nf {
                println!("(imputed variable {v} not found in using data)");
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_append(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let using_pos = find_using_keyword(main)
            .ok_or_else(|| rc_err(198, "mi append requires 'using filename'"))?;
        let fname = main[using_pos + 5..].trim();
        let mut gen_var: Option<String> = None;
        let mut pass_opts = Vec::new();
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else if o.eq_ignore_ascii_case("nolabel")
                || o.eq_ignore_ascii_case("nonotes")
                || o.eq_ignore_ascii_case("force")
            {
                pass_opts.push(o);
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let (style, m0, m_comps, mut ivars, mut pvars, mut rvars) = self.unpack_mi_parts()?;
        let (u_is_mi, u_m0, u_comps, u_ivars, u_pvars, u_rvars) =
            self.load_using_mi_parts(fname)?;
        let n_master = m0.row_count();
        let n_using = u_m0.row_count();
        let m_master = m_comps.len();
        let m_using = if u_is_mi { u_comps.len() } else { 0 };
        let m_result = m_master.max(m_using);

        // Merge registrations: imputed > passive > regular
        for v in u_ivars {
            pvars.retain(|x| x != &v);
            rvars.retain(|x| x != &v);
            if !ivars.contains(&v) {
                ivars.push(v);
            }
        }
        for v in u_pvars {
            if !ivars.contains(&v) {
                rvars.retain(|x| x != &v);
                if !pvars.contains(&v) {
                    pvars.push(v);
                }
            }
        }
        for v in u_rvars {
            if !ivars.contains(&v) && !pvars.contains(&v) && !rvars.contains(&v) {
                rvars.push(v);
            }
        }

        let old_vars: Vec<String> = m0.variables.iter().map(|v| v.name.clone()).collect();
        let append_pair =
            |interp: &mut Interpreter, a: Dataset, b: Dataset| -> Result<Dataset, String> {
                let tmp = std::env::temp_dir().join(format!(
                    "dodo_mi_app_{}_{}.dta",
                    std::process::id(),
                    std::time::SystemTime::now()
                        .duration_since(std::time::UNIX_EPOCH)
                        .map(|d| d.as_nanos())
                        .unwrap_or(0)
                ));
                b.to_dta(&tmp)?;
                interp.dataset = Some(a);
                let mut opts = pass_opts.clone();
                if let Some(ref gv) = gen_var {
                    opts.push(format!("generate({gv})"));
                }
                let cmd = if opts.is_empty() {
                    format!("append using \"{}\"", tmp.display())
                } else {
                    format!("append using \"{}\", {}", tmp.display(), opts.join(" "))
                };
                let res = interp.exec_command(&cmd, true);
                let _ = std::fs::remove_file(&tmp);
                res?;
                Ok(interp.dataset.take().unwrap())
            };

        let saved_ds = self.dataset.clone();
        let append_res = (|| -> Result<(Dataset, Vec<Dataset>), String> {
            let nm0 = append_pair(self, m0.clone(), u_m0.clone())?;
            let mut ncomps = Vec::with_capacity(m_result);
            for idx in 0..m_result {
                let left = m_comps.get(idx).cloned().unwrap_or_else(|| m0.clone());
                let right = u_comps.get(idx).cloned().unwrap_or_else(|| u_m0.clone());
                ncomps.push(append_pair(self, left, right)?);
            }
            Ok((nm0, ncomps))
        })();
        self.dataset = saved_ds;
        let (new_m0, new_comps) = append_res?;

        let newvars: Vec<String> = new_m0
            .variables
            .iter()
            .filter(|v| !old_vars.contains(&v.name))
            .map(|v| v.name.clone())
            .collect();

        self.repack_mi_parts(style, new_m0, new_comps, ivars, pvars, rvars, quiet)?;
        self.r_results.clear();
        self.r_results
            .insert("N_master".to_string(), Cell::Number(n_master as f64));
        self.r_results
            .insert("N_using".to_string(), Cell::Number(n_using as f64));
        self.r_results
            .insert("M_master".to_string(), Cell::Number(m_master as f64));
        self.r_results
            .insert("M_using".to_string(), Cell::Number(m_using as f64));
        self.r_results
            .insert("newvars".to_string(), Cell::String(newvars.join(" ")));
        Ok(())
    }

    pub(super) fn exec_mi_merge(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (mtype, after_mtype) = split_word(main.trim());
        let using_pos = find_using_keyword(after_mtype)
            .ok_or_else(|| rc_err(198, "mi merge requires 'using filename'"))?;
        let key_str = after_mtype[..using_pos].trim();
        let fname = after_mtype[using_pos + 5..].trim();
        let mut gen_var: Option<String> = None;
        let mut pass_opts = Vec::new();
        let mut noupdate = false;
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else if o.eq_ignore_ascii_case("noreport")
                || o.eq_ignore_ascii_case("nolabel")
                || o.eq_ignore_ascii_case("nonotes")
                || o.eq_ignore_ascii_case("force")
                || o.to_ascii_lowercase().starts_with("assert(")
                || o.to_ascii_lowercase().starts_with("keep(")
            {
                pass_opts.push(o);
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let (style, m0, m_comps, mut ivars, mut pvars, mut rvars) = self.unpack_mi_parts()?;
        let (u_is_mi, u_m0, u_comps, u_ivars, u_pvars, u_rvars) =
            self.load_using_mi_parts(fname)?;
        for kv in split_names(key_str) {
            if ivars.contains(&kv)
                || pvars.contains(&kv)
                || u_ivars.contains(&kv)
                || u_pvars.contains(&kv)
            {
                return Err(rc_err(
                    198,
                    format!("merge key variable '{kv}' cannot be registered as imputed or passive"),
                ));
            }
        }
        let n_master = m0.row_count();
        let n_using = u_m0.row_count();
        let m_master = m_comps.len();
        let m_using = if u_is_mi { u_comps.len() } else { 0 };
        let m_result = m_master.max(m_using);

        // Register unique-to-using variables as in using
        for v in &u_ivars {
            if m0.variable_index(v).is_none() && !ivars.contains(v) {
                ivars.push(v.clone());
            }
        }
        for v in &u_pvars {
            if m0.variable_index(v).is_none() && !pvars.contains(v) && !ivars.contains(v) {
                pvars.push(v.clone());
            }
        }
        for v in &u_rvars {
            if m0.variable_index(v).is_none()
                && !rvars.contains(v)
                && !ivars.contains(v)
                && !pvars.contains(v)
            {
                rvars.push(v.clone());
            }
        }

        let old_vars: Vec<String> = m0.variables.iter().map(|v| v.name.clone()).collect();
        let merge_pair = |interp: &mut Interpreter,
                          a: Dataset,
                          b: Dataset,
                          q: bool|
         -> Result<Dataset, String> {
            let tmp = std::env::temp_dir().join(format!(
                "dodo_mi_mrg_{}_{}.dta",
                std::process::id(),
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|d| d.as_nanos())
                    .unwrap_or(0)
            ));
            b.to_dta(&tmp)?;
            interp.dataset = Some(a);
            let mut opts = pass_opts.clone();
            if let Some(ref gv) = gen_var {
                opts.push(format!("generate({gv})"));
            } else {
                opts.push("nogenerate".to_string());
            }
            let cmd = format!(
                "merge {mtype} {key_str} using \"{}\", {}",
                tmp.display(),
                opts.join(" ")
            );
            let res = interp.exec_command(&cmd, q);
            let _ = std::fs::remove_file(&tmp);
            res?;
            Ok(interp.dataset.take().unwrap())
        };

        let saved_ds = self.dataset.clone();
        let merge_res = (|| -> Result<(Dataset, Vec<Dataset>), String> {
            let nm0 = merge_pair(self, m0.clone(), u_m0.clone(), quiet)?;
            let mut ncomps = Vec::with_capacity(m_result);
            for idx in 0..m_result {
                let left = m_comps.get(idx).cloned().unwrap_or_else(|| m0.clone());
                let right = u_comps.get(idx).cloned().unwrap_or_else(|| u_m0.clone());
                ncomps.push(merge_pair(self, left, right, true)?);
            }
            Ok((nm0, ncomps))
        })();
        self.dataset = saved_ds;
        let (new_m0, new_comps) = merge_res?;

        let n_result = new_m0.row_count();
        let newvars: Vec<String> = new_m0
            .variables
            .iter()
            .filter(|v| !old_vars.contains(&v.name))
            .map(|v| v.name.clone())
            .collect();
        self.repack_mi_parts(style, new_m0, new_comps, ivars, pvars, rvars, quiet)?;
        self.r_results.clear();
        self.r_results
            .insert("N_master".to_string(), Cell::Number(n_master as f64));
        self.r_results
            .insert("N_using".to_string(), Cell::Number(n_using as f64));
        self.r_results
            .insert("N_result".to_string(), Cell::Number(n_result as f64));
        self.r_results
            .insert("M_master".to_string(), Cell::Number(m_master as f64));
        self.r_results
            .insert("M_using".to_string(), Cell::Number(m_using as f64));
        self.r_results
            .insert("M_result".to_string(), Cell::Number(m_result as f64));
        self.r_results
            .insert("newvars".to_string(), Cell::String(newvars.join(" ")));
        Ok(())
    }

    pub(super) fn exec_mi_expand(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut noupdate = false;
        let mut pass_opts = Vec::new();
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                pass_opts.push(o);
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let (style, m0, m_comps, ivars, pvars, rvars) = self.unpack_mi_parts()?;
        let (exp_str, qualifiers) = split_qualifiers(main.trim())?;
        let exp_clean = exp_str.trim().strip_prefix('=').unwrap_or(exp_str.trim());
        // Compute expansion counts from m=0 so all m use identical duplication counts
        let mask = self.selected_mask(&m0, &qualifiers)?;
        let mut counts = Vec::with_capacity(m0.row_count());
        for r in 0..m0.row_count() {
            if !mask[r] {
                counts.push(1usize);
                continue;
            }
            let val = self.eval_expr_for_row(&m0, r, exp_clean)?;
            let n = val.as_number().map(|x| x.round() as i64).unwrap_or(1);
            counts.push(if n < 1 { 1 } else { n as usize });
        }
        let mut gen_var: Option<String> = None;
        for o in &pass_opts {
            if let Some(inner) = parse_paren_option(o, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            }
        }
        let apply_expand = |mut ds: Dataset| -> Result<Dataset, String> {
            let orig_len = ds.row_count();
            let mut new_rows = Vec::with_capacity(orig_len);
            let mut flags = Vec::with_capacity(orig_len);
            // Originals first (matching Stata expand)
            for r in 0..orig_len {
                new_rows.push(ds.rows[r].clone());
                flags.push(Cell::Number(0.0));
            }
            // Then appended duplicate copies
            for (r, &cnt) in counts.iter().enumerate() {
                if r >= orig_len {
                    break;
                }
                for _copy_idx in 1..cnt {
                    new_rows.push(ds.rows[r].clone());
                    flags.push(Cell::Number(1.0));
                }
            }
            ds.rows = new_rows;
            if let Some(ref gv) = gen_var {
                ds.add_variable(gv.clone(), VariableType::Byte, flags)?;
            }
            Ok(ds)
        };
        let orig_n = m0.row_count();
        let new_m0 = apply_expand(m0)?;
        let added = new_m0.row_count().saturating_sub(orig_n);
        let mut new_comps = Vec::with_capacity(m_comps.len());
        for cm in m_comps {
            new_comps.push(apply_expand(cm)?);
        }
        self.repack_mi_parts(style, new_m0, new_comps, ivars, pvars, rvars, quiet)?;
        if !quiet {
            println!("({added} observations created)");
        }
        Ok(())
    }

    pub(super) fn exec_mi_reshape(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut noupdate = false;
        let mut pass_opts = Vec::new();
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else {
                pass_opts.push(o);
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let (style, m0, m_comps, mut ivars, mut pvars, mut rvars) = self.unpack_mi_parts()?;
        let (dir_word, stubs_str) = split_word(main.trim());
        let stubs = split_names(stubs_str.trim());
        let dir_lc = dir_word.to_ascii_lowercase();
        let reshape_cmd = if pass_opts.is_empty() {
            format!("reshape {main}")
        } else {
            format!("reshape {main}, {}", pass_opts.join(" "))
        };
        let j_var = pass_opts
            .iter()
            .find_map(|o| parse_paren_option(o, &["j"]))
            .map(|inner| split_word(split_comma(&inner).0.trim()).0.to_string())
            .filter(|s| !s.is_empty());
        let old_var_names: std::collections::HashSet<String> =
            m0.variables.iter().map(|v| v.name.clone()).collect();
        let format_j_vals = |ds: &Dataset, jv: &str| -> Vec<String> {
            let Some(jc) = ds.variable_index(jv) else {
                return Vec::new();
            };
            let mut out = Vec::new();
            for row in &ds.rows {
                let s = match &row[jc] {
                    Cell::Number(x) => {
                        if (x.fract()).abs() < 1e-12 && x.is_finite() {
                            format!("{}", *x as i64)
                        } else {
                            format!("{x}")
                        }
                    }
                    Cell::String(st) => st.clone(),
                    _ => continue,
                };
                if !out.contains(&s) {
                    out.push(s);
                }
            }
            out
        };
        let j_vals_wide = j_var
            .as_deref()
            .filter(|_| dir_lc == "wide")
            .map(|jv| format_j_vals(&m0, jv))
            .unwrap_or_default();

        let saved_ds = self.dataset.clone();
        self.dataset = Some(m0);
        if let Err(e) = self.exec_command(&reshape_cmd, quiet) {
            self.dataset = saved_ds;
            return Err(e);
        }
        let new_m0 = self.dataset.take().unwrap();
        let mut new_comps = Vec::with_capacity(m_comps.len());
        for cm in m_comps {
            self.dataset = Some(cm);
            if let Err(e) = self.exec_command(&reshape_cmd, true) {
                self.dataset = saved_ds;
                return Err(e);
            }
            new_comps.push(self.dataset.take().unwrap());
        }
        self.dataset = saved_ds;

        let new_var_names: std::collections::HashSet<String> =
            new_m0.variables.iter().map(|v| v.name.clone()).collect();
        let j_vals_long = j_var
            .as_deref()
            .filter(|_| dir_lc == "long")
            .map(|jv| format_j_vals(&new_m0, jv))
            .unwrap_or_default();

        // Remap variable registrations for reshaped stub variables using exact j-value suffixes
        if dir_lc == "wide" {
            for stub in &stubs {
                let base_name = stub.replace('@', "");
                let target_names: Vec<String> = j_vals_wide
                    .iter()
                    .map(|jv| {
                        if stub.contains('@') {
                            stub.replace('@', jv)
                        } else {
                            format!("{stub}{jv}")
                        }
                    })
                    .filter(|cand| new_var_names.contains(cand) && !old_var_names.contains(cand))
                    .collect();
                if ivars.contains(&base_name) {
                    ivars.retain(|x| x != &base_name);
                    for tn in target_names {
                        pvars.retain(|x| x != &tn);
                        rvars.retain(|x| x != &tn);
                        if !ivars.contains(&tn) {
                            ivars.push(tn);
                        }
                    }
                } else if pvars.contains(&base_name) {
                    pvars.retain(|x| x != &base_name);
                    for tn in target_names {
                        ivars.retain(|x| x != &tn);
                        rvars.retain(|x| x != &tn);
                        if !pvars.contains(&tn) {
                            pvars.push(tn);
                        }
                    }
                } else if rvars.contains(&base_name) {
                    rvars.retain(|x| x != &base_name);
                    for tn in target_names {
                        ivars.retain(|x| x != &tn);
                        pvars.retain(|x| x != &tn);
                        if !rvars.contains(&tn) {
                            rvars.push(tn);
                        }
                    }
                }
            }
        } else if dir_lc == "long" {
            for stub in &stubs {
                let base_name = stub.replace('@', "");
                let src_names: Vec<String> = j_vals_long
                    .iter()
                    .map(|jv| {
                        if stub.contains('@') {
                            stub.replace('@', jv)
                        } else {
                            format!("{stub}{jv}")
                        }
                    })
                    .filter(|cand| old_var_names.contains(cand) && !new_var_names.contains(cand))
                    .collect();
                let any_i = src_names.iter().any(|x| ivars.contains(x));
                let any_p = src_names.iter().any(|x| pvars.contains(x));
                let any_r = src_names.iter().any(|x| rvars.contains(x));
                if any_i {
                    ivars.retain(|x| !src_names.contains(x));
                    pvars.retain(|x| !src_names.contains(x));
                    rvars.retain(|x| !src_names.contains(x));
                    if !ivars.contains(&base_name) {
                        ivars.push(base_name);
                    }
                } else if any_p {
                    pvars.retain(|x| !src_names.contains(x));
                    rvars.retain(|x| !src_names.contains(x));
                    if !pvars.contains(&base_name) {
                        pvars.push(base_name);
                    }
                } else if any_r {
                    rvars.retain(|x| !src_names.contains(x));
                    if !rvars.contains(&base_name) {
                        rvars.push(base_name);
                    }
                }
            }
        }

        self.repack_mi_parts(style, new_m0, new_comps, ivars, pvars, rvars, quiet)
    }

    pub(super) fn exec_mi_stsplit_or_join(
        &mut self,
        cmd_name: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut noupdate = false;
        let mut pass_opts = Vec::new();
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("noupdate") || o.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else if o.eq_ignore_ascii_case("nopreserve") {
                // accepted
            } else {
                pass_opts.push(o);
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let (style, m0, m_comps, ivars, pvars, rvars) = self.unpack_mi_parts()?;

        if cmd_name == "stjoin" {
            let id_var = super::state::get_ds_char(&m0, "st_id");
            let mut censored_vals = vec![0.0];
            for o in &pass_opts {
                if let Some(inner) = parse_paren_option(o, &["censored", "cens"]) {
                    censored_vals = inner
                        .split_whitespace()
                        .filter_map(|t| t.parse::<f64>().ok())
                        .collect();
                }
            }
            let do_stjoin = |mut ds: Dataset| -> Result<(Dataset, usize), String> {
                let t_c = ds.column_index("_t")?;
                let t0_c = ds.column_index("_t0")?;
                let d_c = ds.column_index("_d")?;
                let id_c = id_var.as_deref().and_then(|n| ds.variable_index(n));
                let Some(id_c) = id_c else {
                    return Ok((ds, 0));
                };
                // Sort by (id, _t0, _t)
                ds.rows.sort_by(|a, b| {
                    let ka = a[id_c].as_number().unwrap_or(f64::INFINITY);
                    let kb = b[id_c].as_number().unwrap_or(f64::INFINITY);
                    ka.total_cmp(&kb)
                        .then_with(|| {
                            a[t0_c]
                                .as_number()
                                .unwrap_or(0.0)
                                .total_cmp(&b[t0_c].as_number().unwrap_or(0.0))
                        })
                        .then_with(|| {
                            a[t_c]
                                .as_number()
                                .unwrap_or(0.0)
                                .total_cmp(&b[t_c].as_number().unwrap_or(0.0))
                        })
                });
                let before = ds.row_count();
                let mut merged: Vec<Vec<Cell>> = Vec::with_capacity(before);
                for row in ds.rows.drain(..) {
                    let can_join = if let Some(prev) = merged.last() {
                        let same_id = super::state::cells_equal(&prev[id_c], &row[id_c]);
                        let prev_t = prev[t_c].as_number().unwrap_or(f64::NAN);
                        let cur_t0 = row[t0_c].as_number().unwrap_or(f64::NAN);
                        let prev_d = prev[d_c].as_number().unwrap_or(f64::NAN);
                        let prev_cens = censored_vals.iter().any(|&cv| (cv - prev_d).abs() < 1e-9);
                        same_id && prev_cens && (prev_t - cur_t0).abs() < 1e-9
                    } else {
                        false
                    };
                    if can_join {
                        let prev = merged.last_mut().unwrap();
                        prev[t_c] = row[t_c].clone();
                        prev[d_c] = row[d_c].clone();
                    } else {
                        merged.push(row);
                    }
                }
                let joined = before.saturating_sub(merged.len());
                ds.rows = merged;
                Ok((ds, joined))
            };
            let (new_m0, joined) = do_stjoin(m0)?;
            let mut new_comps = Vec::with_capacity(m_comps.len());
            for cm in m_comps {
                let (nc, _) = do_stjoin(cm)?;
                new_comps.push(nc);
            }
            self.repack_mi_parts(style, new_m0, new_comps, ivars, pvars, rvars, quiet)?;
            if !quiet {
                println!("({joined} observations eliminated)");
            }
            return Ok(());
        }

        let full_cmd = if pass_opts.is_empty() {
            format!("{cmd_name} {}", main.trim())
        } else {
            format!("{cmd_name} {}, {}", main.trim(), pass_opts.join(" "))
        };
        let saved_ds = self.dataset.clone();
        self.dataset = Some(m0);
        if let Err(e) = self.exec_command(&full_cmd, quiet) {
            self.dataset = saved_ds;
            return Err(e);
        }
        let new_m0 = self.dataset.take().unwrap();
        let mut new_comps = Vec::with_capacity(m_comps.len());
        for cm in m_comps {
            self.dataset = Some(cm);
            if let Err(e) = self.exec_command(&full_cmd, true) {
                self.dataset = saved_ds;
                return Err(e);
            }
            new_comps.push(self.dataset.take().unwrap());
        }
        self.dataset = saved_ds;
        self.repack_mi_parts(style, new_m0, new_comps, ivars, pvars, rvars, quiet)
    }
}
