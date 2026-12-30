use super::data_ops::expand_using_filelist;
use super::state::flongsep_m0_path;
use super::*;
use crate::output::println;

impl Interpreter {
    pub(super) fn exec_mi_import(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (raw_sub, _) = split_word(trimmed);
        let sub_clean = raw_sub.trim_end_matches(',');
        let after = &trimmed[sub_clean.len()..];
        match sub_clean.to_ascii_lowercase().as_str() {
            "wide" => self.exec_mi_import_wide(after.trim(), quiet),
            "flong" => self.exec_mi_import_flong(after.trim(), quiet),
            "flongsep" => self.exec_mi_import_flongsep(after.trim(), quiet),
            "ice" => self.exec_mi_import_ice(after.trim(), quiet),
            "nhanes1" => self.exec_mi_import_nhanes1(after.trim(), quiet),
            other => Err(subcommand_err("mi import", other)),
        }
    }

    pub(super) fn exec_mi_export(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (raw_sub, _) = split_word(trimmed);
        let sub_clean = raw_sub.trim_end_matches(',');
        let after = &trimmed[sub_clean.len()..];
        match sub_clean.to_ascii_lowercase().as_str() {
            "ice" => self.exec_mi_export_ice(after.trim(), quiet),
            "nhanes1" => self.exec_mi_export_nhanes1(after.trim(), quiet),
            other => Err(subcommand_err("mi export", other)),
        }
    }

    fn parse_mvlist(spec: &str) -> Result<Vec<(String, Vec<Option<String>>)>, String> {
        let mut items = Vec::new();
        let toks: Vec<&str> = spec.split_whitespace().collect();
        let mut i = 0;
        while i < toks.len() {
            if let Some((base, first_rhs)) = toks[i].split_once('=') {
                let mut srcs = Vec::new();
                if !first_rhs.is_empty() {
                    srcs.push(if first_rhs == "." {
                        None
                    } else {
                        Some(first_rhs.to_string())
                    });
                }
                i += 1;
                while i < toks.len() && !toks[i].contains('=') {
                    srcs.push(if toks[i] == "." {
                        None
                    } else {
                        Some(toks[i].to_string())
                    });
                    i += 1;
                }
                items.push((base.to_string(), srcs));
            } else {
                return Err(rc_err(
                    198,
                    format!(
                        "invalid mvlist entry '{}' (expected var=v1 v2 ...)",
                        toks[i]
                    ),
                ));
            }
        }
        Ok(items)
    }

    fn exec_mi_import_wide(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut imp_spec = String::new();
        let mut pas_spec = String::new();
        let mut drop_src = false;
        let mut dupsok = false;
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["imputed", "imp"]) {
                imp_spec = inner;
            } else if let Some(inner) = parse_paren_option(&o, &["passive", "pas"]) {
                pas_spec = inner;
            } else if o.eq_ignore_ascii_case("drop") {
                drop_src = true;
            } else if o.eq_ignore_ascii_case("dupsok") {
                dupsok = true;
            } else if o.eq_ignore_ascii_case("clear") {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let imp_items = if imp_spec.trim().is_empty() {
            Vec::new()
        } else {
            Self::parse_mvlist(&imp_spec)?
        };
        let pas_items = if pas_spec.trim().is_empty() {
            Vec::new()
        } else {
            Self::parse_mvlist(&pas_spec)?
        };
        if imp_items.is_empty() && pas_items.is_empty() {
            return Err(rc_err(
                198,
                "mi import wide requires imputed() or passive()",
            ));
        }
        let mut m_count: Option<usize> = None;
        let mut seen_src = std::collections::HashSet::new();
        for (base, srcs) in imp_items.iter().chain(pas_items.iter()) {
            if let Some(mc) = m_count {
                if srcs.len() != mc {
                    return Err(rc_err(
                        198,
                        format!(
                            "variable {base} has {} imputations, expected {mc}",
                            srcs.len()
                        ),
                    ));
                }
            } else {
                m_count = Some(srcs.len());
            }
            for s in srcs.iter().flatten() {
                if !dupsok && !seen_src.insert(s.clone()) {
                    return Err(rc_err(
                        198,
                        format!("source variable {s} specified more than once; use dupsok"),
                    ));
                }
            }
        }
        let m_count = m_count.unwrap_or(0);
        let mut m0 = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut ivars = Vec::new();
        let mut pvars = Vec::new();
        let mut completed: Vec<Dataset> = (0..m_count).map(|_| m0.clone()).collect();
        let mut to_drop = Vec::new();

        for (base, srcs) in &imp_items {
            let bc = m0.column_index(base)?;
            ivars.push(base.clone());
            for (m_idx, src_opt) in srcs.iter().enumerate() {
                if let Some(sname) = src_opt {
                    let sc = m0.column_index(sname)?;
                    for r in 0..m0.row_count() {
                        completed[m_idx].rows[r][bc] = m0.rows[r][sc].clone();
                    }
                    if drop_src && !to_drop.contains(sname) {
                        to_drop.push(sname.clone());
                    }
                }
            }
        }
        for (base, srcs) in &pas_items {
            let bc = m0.column_index(base)?;
            pvars.push(base.clone());
            for (m_idx, src_opt) in srcs.iter().enumerate() {
                if let Some(sname) = src_opt {
                    let sc = m0.column_index(sname)?;
                    for r in 0..m0.row_count() {
                        completed[m_idx].rows[r][bc] = m0.rows[r][sc].clone();
                    }
                    if drop_src && !to_drop.contains(sname) {
                        to_drop.push(sname.clone());
                    }
                }
            }
        }
        if drop_src {
            for nm in &to_drop {
                let _ = m0.drop_variable(nm);
                for cm in &mut completed {
                    let _ = cm.drop_variable(nm);
                }
            }
        }
        self.repack_mi_parts(
            MiStyle::Wide,
            m0,
            completed,
            ivars,
            pvars,
            Vec::new(),
            quiet,
        )
    }

    fn exec_mi_import_flong(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut m_var = String::new();
        let mut id_vars = Vec::new();
        let mut ivars = Vec::new();
        let mut pvars = Vec::new();
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["m"]) {
                m_var = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&o, &["id"]) {
                id_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&o, &["imputed", "imp"]) {
                ivars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&o, &["passive", "pas"]) {
                pvars = split_names(&inner);
            } else if o.eq_ignore_ascii_case("clear") {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        if m_var.is_empty() || id_vars.is_empty() {
            return Err(rc_err(
                198,
                "mi import flong requires m(varname) and id(varlist)",
            ));
        }
        let ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mc = ds.column_index(&m_var)?;
        let max_m = ds
            .rows
            .iter()
            .filter_map(|r| r[mc].as_number())
            .fold(0.0_f64, f64::max)
            .round() as usize;

        let mut m0 = ds.clone();
        m0.rows.retain(|r| r[mc].as_number().unwrap_or(-1.0) == 0.0);
        let mut completed = Vec::with_capacity(max_m);
        for m in 1..=max_m {
            let mut cm = ds.clone();
            cm.rows
                .retain(|r| r[mc].as_number().unwrap_or(-1.0).round() as usize == m);
            completed.push(cm);
        }
        // Align each completed m to m0 order via id_vars
        let id_key = |d: &Dataset, r: usize| -> Result<String, String> {
            let mut parts = Vec::new();
            for v in &id_vars {
                let c = d.column_index(v)?;
                parts.push(format!("{:?}", d.rows[r][c]));
            }
            Ok(parts.join("\x1f"))
        };
        for cm in &mut completed {
            let mut mp = HashMap::new();
            for r in 0..cm.row_count() {
                mp.insert(id_key(cm, r)?, r);
            }
            let mut aligned = Vec::with_capacity(m0.row_count());
            for r0 in 0..m0.row_count() {
                let k = id_key(&m0, r0)?;
                if let Some(&rc) = mp.get(&k) {
                    aligned.push(cm.rows[rc].clone());
                } else {
                    return Err(rc_err(
                        459,
                        format!("mi import flong: observation {k} missing in an imputation"),
                    ));
                }
            }
            cm.rows = aligned;
        }
        self.repack_mi_parts(
            MiStyle::Flong,
            m0,
            completed,
            ivars,
            pvars,
            Vec::new(),
            quiet,
        )
    }

    fn exec_mi_import_flongsep(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let name = strip_quotes(main.trim())
            .strip_suffix(".dta")
            .unwrap_or(strip_quotes(main.trim()))
            .to_string();
        if name.is_empty() {
            return Err(rc_err(198, "mi import flongsep requires a dataset name"));
        }
        let mut using_raw = String::new();
        let mut id_vars = Vec::new();
        let mut ivars = Vec::new();
        let mut pvars = Vec::new();
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["using"]) {
                using_raw = inner;
            } else if let Some(inner) = parse_paren_option(&o, &["id"]) {
                id_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&o, &["imputed", "imp"]) {
                ivars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&o, &["passive", "pas"]) {
                pvars = split_names(&inner);
            } else if o.eq_ignore_ascii_case("clear") {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        if using_raw.is_empty() || id_vars.is_empty() {
            return Err(rc_err(198, "mi import flongsep requires using() and id()"));
        }
        let files = expand_using_filelist(&using_raw)?;
        let m0 = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut completed = Vec::with_capacity(files.len());
        let id_key = |d: &Dataset, r: usize| -> Result<String, String> {
            let mut parts = Vec::new();
            for v in &id_vars {
                let c = d.column_index(v)?;
                parts.push(format!("{:?}", d.rows[r][c]));
            }
            Ok(parts.join("\x1f"))
        };
        for f in &files {
            let mut p = self.resolve_path(f)?;
            if p.extension().is_none() {
                p.set_extension("dta");
            }
            let cm_raw = Dataset::from_dta(&p)?;
            let mut mp = HashMap::new();
            for r in 0..cm_raw.row_count() {
                mp.insert(id_key(&cm_raw, r)?, r);
            }
            let mut aligned = Vec::with_capacity(m0.row_count());
            for r0 in 0..m0.row_count() {
                let k = id_key(&m0, r0)?;
                if let Some(&rc) = mp.get(&k) {
                    aligned.push(cm_raw.rows[rc].clone());
                } else {
                    return Err(rc_err(
                        459,
                        format!("mi import flongsep: id {k} not found in {}", p.display()),
                    ));
                }
            }
            let mut cm = cm_raw;
            cm.rows = aligned;
            completed.push(cm);
        }
        self.repack_mi_parts(
            MiStyle::Flongsep(name),
            m0,
            completed,
            ivars,
            pvars,
            Vec::new(),
            quiet,
        )
    }

    fn exec_mi_import_ice(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut automatic = false;
        let mut ivars = Vec::new();
        let mut pvars = Vec::new();
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("automatic") || o.eq_ignore_ascii_case("auto") {
                automatic = true;
            } else if let Some(inner) = parse_paren_option(&o, &["imputed", "imp"]) {
                ivars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&o, &["passive", "pas"]) {
                pvars = split_names(&inner);
            } else if o.eq_ignore_ascii_case("clear") {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let mut ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mj_c = ds.column_index("_mj")?;
        let mi_c = ds.column_index("_mi")?;
        let max_m = ds
            .rows
            .iter()
            .filter_map(|r| r[mj_c].as_number())
            .fold(0.0_f64, f64::max)
            .round() as usize;
        let mut m0 = ds.clone();
        m0.rows
            .retain(|r| r[mj_c].as_number().unwrap_or(-1.0) == 0.0);
        m0.rows.sort_by(|a, b| {
            a[mi_c]
                .as_number()
                .unwrap_or(0.0)
                .total_cmp(&b[mi_c].as_number().unwrap_or(0.0))
        });
        let mut completed = Vec::with_capacity(max_m);
        for m in 1..=max_m {
            let mut cm = ds.clone();
            cm.rows
                .retain(|r| r[mj_c].as_number().unwrap_or(-1.0).round() as usize == m);
            cm.rows.sort_by(|a, b| {
                a[mi_c]
                    .as_number()
                    .unwrap_or(0.0)
                    .total_cmp(&b[mi_c].as_number().unwrap_or(0.0))
            });
            let _ = cm.drop_variable("_mj");
            let _ = cm.drop_variable("_mi");
            completed.push(cm);
        }
        let _ = m0.drop_variable("_mj");
        let _ = m0.drop_variable("_mi");
        let _ = &mut ds;
        if automatic {
            for (c, v) in m0.variables.iter().enumerate() {
                if ivars.contains(&v.name) || pvars.contains(&v.name) {
                    continue;
                }
                let varies = completed.iter().any(|cm| {
                    cm.rows
                        .iter()
                        .zip(&m0.rows)
                        .any(|(r1, r0)| !super::state::cells_equal(&r1[c], &r0[c]))
                });
                if varies {
                    ivars.push(v.name.clone());
                }
            }
        }
        self.repack_mi_parts(
            MiStyle::Flong,
            m0,
            completed,
            ivars,
            pvars,
            Vec::new(),
            quiet,
        )
    }

    fn exec_mi_import_nhanes1(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let name = strip_quotes(main.trim())
            .strip_suffix(".dta")
            .unwrap_or(strip_quotes(main.trim()))
            .to_string();
        if name.is_empty() {
            return Err(rc_err(198, "mi import nhanes1 requires a dataset name"));
        }
        let mut using_raw = String::new();
        let mut id_vars = Vec::new();
        let mut uppercase = false;
        let mut nacode = 0.0;
        let mut obscode = 1.0;
        let mut impcode = 2.0;
        let mut if_suf = "if".to_string();
        let mut mi_suf = "mi".to_string();
        for o in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&o, &["using"]) {
                using_raw = inner;
            } else if let Some(inner) = parse_paren_option(&o, &["id"]) {
                id_vars = split_names(&inner);
            } else if o.eq_ignore_ascii_case("uppercase") || o.eq_ignore_ascii_case("upper") {
                uppercase = true;
            } else if let Some(inner) = parse_paren_option(&o, &["nacode"]) {
                nacode = inner.trim().parse().unwrap_or(0.0);
            } else if let Some(inner) = parse_paren_option(&o, &["obscode"]) {
                obscode = inner.trim().parse().unwrap_or(1.0);
            } else if let Some(inner) = parse_paren_option(&o, &["impcode"]) {
                impcode = inner.trim().parse().unwrap_or(2.0);
            } else if let Some(inner) = parse_paren_option(&o, &["impsuffix"]) {
                let toks = split_names(&inner);
                if toks.len() == 2 {
                    if_suf = strip_quotes(&toks[0]).to_string();
                    mi_suf = strip_quotes(&toks[1]).to_string();
                }
            } else if o.eq_ignore_ascii_case("clear") {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        if uppercase {
            if_suf = if_suf.to_ascii_uppercase();
            mi_suf = mi_suf.to_ascii_uppercase();
        }
        let files = expand_using_filelist(&using_raw)?;
        let raw0 = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let id_key = |d: &Dataset, r: usize| -> Result<String, String> {
            let mut parts = Vec::new();
            for v in &id_vars {
                let c = d.column_index(v)?;
                parts.push(format!("{:?}", d.rows[r][c]));
            }
            Ok(parts.join("\x1f"))
        };
        let mut loaded_subs = Vec::with_capacity(files.len());
        for f in &files {
            let mut p = self.resolve_path(f)?;
            if p.extension().is_none() {
                p.set_extension("dta");
            }
            loaded_subs.push(Dataset::from_dta(&p)?);
        }
        // Detect imputed variables from *if / *IF suffix only when <base><mi_suf> exists in using subfiles
        let mut ivars = Vec::new();
        let mut m0 = raw0.clone();
        for v in &raw0.variables {
            if let Some(base) = v.name.strip_suffix(&if_suf) {
                if !base.is_empty() && !id_vars.contains(&v.name) {
                    let mi_name = format!("{base}{mi_suf}");
                    let exists_in_using = loaded_subs
                        .first()
                        .is_some_and(|sub| sub.variable_index(&mi_name).is_some());
                    if exists_in_using {
                        ivars.push(base.to_string());
                    }
                }
            }
        }
        // Build m=0 with base ivars populated from first sub where observed, . where impcode, .a where nacode
        for base in &ivars {
            let flag_name = format!("{base}{if_suf}");
            let mi_name = format!("{base}{mi_suf}");
            let fc = raw0.column_index(&flag_name)?;
            let mut vals = vec![Cell::Missing; raw0.row_count()];
            let mut stype = VariableType::Double;
            if let Some(first_sub) = loaded_subs.first() {
                if let Some(mc) = first_sub.variable_index(&mi_name) {
                    stype = first_sub.variables[mc].storage_type;
                    let mut mp = HashMap::new();
                    for r in 0..first_sub.row_count() {
                        mp.insert(id_key(first_sub, r)?, r);
                    }
                    for r0 in 0..raw0.row_count() {
                        let code = raw0.rows[r0][fc].as_number().unwrap_or(impcode);
                        if (code - obscode).abs() < 1e-9 {
                            let k = id_key(&raw0, r0)?;
                            if let Some(&rs) = mp.get(&k) {
                                vals[r0] = first_sub.rows[rs][mc].clone();
                            }
                        } else if (code - nacode).abs() < 1e-9 {
                            vals[r0] =
                                Cell::ExtendedMissing(dta::stata::missing_value::MissingValue::A);
                        } else {
                            vals[r0] = Cell::Missing;
                        }
                    }
                }
            }
            m0.add_variable(base.clone(), stype, vals)?;
            let _ = m0.drop_variable(&flag_name);
        }
        let mut completed = Vec::with_capacity(loaded_subs.len());
        for sub in &loaded_subs {
            let mut cm = m0.clone();
            let mut mp = HashMap::new();
            for r in 0..sub.row_count() {
                mp.insert(id_key(sub, r)?, r);
            }
            for base in &ivars {
                let mi_name = format!("{base}{mi_suf}");
                if let (Some(dc), Some(sc)) =
                    (cm.variable_index(base), sub.variable_index(&mi_name))
                {
                    for r0 in 0..m0.row_count() {
                        let k = id_key(&m0, r0)?;
                        if let Some(&rs) = mp.get(&k) {
                            cm.rows[r0][dc] = sub.rows[rs][sc].clone();
                        }
                    }
                }
            }
            completed.push(cm);
        }
        self.repack_mi_parts(
            MiStyle::Flongsep(name),
            m0,
            completed,
            ivars,
            Vec::new(),
            Vec::new(),
            quiet,
        )
    }

    fn exec_mi_export_ice(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        for o in split_option_tokens(options) {
            if !o.eq_ignore_ascii_case("clear") {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        let (_, m0, completed, _, _, _) = self.unpack_mi_parts()?;
        let n0 = m0.row_count();
        let mut out = m0.clone();
        out.add_variable(
            "_mj".to_string(),
            VariableType::Long,
            vec![Cell::Number(0.0); n0],
        )?;
        let ids: Vec<Cell> = (1..=n0).map(|i| Cell::Number(i as f64)).collect();
        out.add_variable("_mi".to_string(), VariableType::Long, ids)?;
        let mj_c = out.column_index("_mj")?;
        let mi_c = out.column_index("_mi")?;
        let out_vars: Vec<String> = out.variables.iter().map(|v| v.name.clone()).collect();
        for (m_idx, cm) in completed.iter().enumerate() {
            let m_num = m_idx + 1;
            for r in 0..cm.row_count() {
                let mut nr = vec![Cell::Missing; out_vars.len()];
                for (dc, vn) in out_vars.iter().enumerate() {
                    if let Some(sc) = cm.variable_index(vn) {
                        nr[dc] = cm.rows[r][sc].clone();
                    }
                }
                nr[mj_c] = Cell::Number(m_num as f64);
                nr[mi_c] = Cell::Number((r + 1) as f64);
                out.rows.push(nr);
            }
        }
        self.dataset = Some(out);
        self.mi.reset();
        let _ = quiet;
        Ok(())
    }

    fn exec_mi_export_nhanes1(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let stub = strip_quotes(main.trim()).to_string();
        if stub.is_empty() {
            return Err(rc_err(198, "mi export nhanes1 requires a filenamestub"));
        }
        let mut replace = false;
        let mut uppercase = false;
        let mut passiveok = false;
        let mut nacode = 0.0;
        let mut obscode = 1.0;
        let mut impcode = 2.0;
        let mut if_suf = "if".to_string();
        let mut mi_suf = "mi".to_string();
        for o in split_option_tokens(options) {
            if o.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if o.eq_ignore_ascii_case("uppercase") || o.eq_ignore_ascii_case("upper") {
                uppercase = true;
            } else if o.eq_ignore_ascii_case("passiveok") {
                passiveok = true;
            } else if let Some(inner) = parse_paren_option(&o, &["nacode"]) {
                nacode = inner.trim().parse().unwrap_or(0.0);
            } else if let Some(inner) = parse_paren_option(&o, &["obscode"]) {
                obscode = inner.trim().parse().unwrap_or(1.0);
            } else if let Some(inner) = parse_paren_option(&o, &["impcode"]) {
                impcode = inner.trim().parse().unwrap_or(2.0);
            } else if let Some(inner) = parse_paren_option(&o, &["impsuffix"]) {
                let toks = split_names(&inner);
                if toks.len() == 2 {
                    if_suf = strip_quotes(&toks[0]).to_string();
                    mi_suf = strip_quotes(&toks[1]).to_string();
                }
            } else {
                return Err(rc_err(198, format!("option {o} not allowed")));
            }
        }
        if uppercase {
            if_suf = if_suf.to_ascii_uppercase();
            mi_suf = mi_suf.to_ascii_uppercase();
        }
        let seqn_name = if uppercase { "SEQN" } else { "seqn" };
        let (_, m0, completed, ivars, pvars, _) = self.unpack_mi_parts()?;
        if !pvars.is_empty() && !passiveok {
            return Err(rc_err(
                198,
                "passive variables present; specify passiveok to export to nhanes1 format",
            ));
        }
        let mut exp_vars = ivars.clone();
        if passiveok {
            for v in &pvars {
                if !exp_vars.contains(v) {
                    exp_vars.push(v.clone());
                }
            }
        }
        let m0_path = flongsep_m0_path(&self.cwd, &stub);
        if m0_path.exists() && !replace {
            return Err(rc_err(
                602,
                format!("file {} already exists", m0_path.display()),
            ));
        }
        let n0 = m0.row_count();
        let seqn: Vec<Cell> = (1..=n0).map(|i| Cell::Number(i as f64)).collect();
        let has_seqn_m0 = m0.variable_index(seqn_name).is_some();
        // Build stub.dta (m=0)
        let mut out0 = m0.clone();
        out0.variables.clear();
        out0.rows = vec![Vec::new(); n0];
        out0.characteristics.clear();
        out0.sort_order.clear();
        if !has_seqn_m0 {
            out0.add_variable(seqn_name.to_string(), VariableType::Long, seqn.clone())?;
        }
        for (c, v) in m0.variables.iter().enumerate() {
            if exp_vars.contains(&v.name) {
                let flags: Vec<Cell> = m0
                    .rows
                    .iter()
                    .map(|r| {
                        let code = if is_soft_missing(&r[c]) {
                            impcode
                        } else if is_hard_missing(&r[c]) {
                            nacode
                        } else {
                            obscode
                        };
                        Cell::Number(code)
                    })
                    .collect();
                out0.add_variable(format!("{}{if_suf}", v.name), VariableType::Byte, flags)?;
            } else {
                let vals: Vec<Cell> = m0.rows.iter().map(|r| r[c].clone()).collect();
                out0.add_variable(v.name.clone(), v.storage_type, vals)?;
            }
        }
        out0.to_dta(&m0_path)?;
        let mut created = vec![format!("{stub}.dta")];
        for (m_idx, cm) in completed.iter().enumerate() {
            let m_num = m_idx + 1;
            let p = self.cwd.join(format!("{stub}{m_num}.dta"));
            let has_seqn_cm = cm.variable_index(seqn_name).is_some();
            let mut outm = cm.clone();
            outm.variables.clear();
            outm.rows = vec![Vec::new(); cm.row_count()];
            outm.characteristics.clear();
            outm.sort_order.clear();
            if !has_seqn_cm {
                outm.add_variable(seqn_name.to_string(), VariableType::Long, seqn.clone())?;
            }
            for (c, v) in cm.variables.iter().enumerate() {
                let nm = if exp_vars.contains(&v.name) {
                    format!("{}{mi_suf}", v.name)
                } else {
                    v.name.clone()
                };
                let vals: Vec<Cell> = cm.rows.iter().map(|r| r[c].clone()).collect();
                outm.add_variable(nm, v.storage_type, vals)?;
            }
            outm.to_dta(&p)?;
            created.push(format!("{stub}{m_num}.dta"));
        }
        if !quiet {
            println!("files {} created", created.join(" "));
        }
        Ok(())
    }
}
