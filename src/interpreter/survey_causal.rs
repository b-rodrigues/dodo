use super::*;
use crate::output::println;

impl Interpreter {

    pub(super) fn exec_svmat(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let tokens = split_names(main.trim());
        if tokens.is_empty() {
            return Err("svmat requires a matrix name".to_string());
        }
        let (storage_type, mat_name) = if is_type_name(&tokens[0]) && tokens.len() >= 2 {
            (storage_type_from_name(Some(&tokens[0]))?, tokens[1].as_str())
        } else {
            (self.default_type, tokens[0].as_str())
        };
        let mut names_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["names", "name", "n"]) {
                names_opt = Some(inner.trim().to_string());
            } else {
                return Err(format!("svmat option is not implemented: {opt}"));
            }
        }
        let mat = resolve_matrix(
            mat_name,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| format!("matrix {mat_name} not found"))?;
        let ds = self.dataset.get_or_insert_with(|| Dataset {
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
        let width = ds.variables.len();
        while ds.rows.len() < mat.rows {
            ds.rows.push(vec![Cell::Missing; width]);
        }
        let n_rows = ds.rows.len();
        for c in 0..mat.cols {
            let var_name = match names_opt.as_deref() {
                Some("col") => mat
                    .col_names
                    .get(c)
                    .cloned()
                    .unwrap_or_else(|| format!("{mat_name}{}", c + 1)),
                Some("eqcol") => {
                    let eq = mat.col_eqs.get(c).map(String::as_str).unwrap_or("");
                    let cn = mat.col_names.get(c).map(String::as_str).unwrap_or("");
                    if !eq.is_empty() && eq != "_" {
                        format!("{eq}{cn}")
                    } else {
                        cn.to_string()
                    }
                }
                Some("matcol") => {
                    let cn = mat.col_names.get(c).map(String::as_str).unwrap_or("");
                    format!("{mat_name}{cn}")
                }
                Some(stub) => format!("{stub}{}", c + 1),
                None => format!("{mat_name}{}", c + 1),
            };
            let mut vals = vec![Cell::Missing; n_rows];
            for (r, cell) in vals.iter_mut().enumerate().take(mat.rows) {
                let v = mat.data[r * mat.cols + c];
                *cell = crate::matrix::mat_f64_to_cell(v);
            }
            ds.add_variable(var_name, storage_type, vals)?;
        }
        Ok(())
    }

    /// `[P] mkmat varlist [if] [in] [, matrix(name) nomissing rownames(varname)]`
    pub(super) fn exec_mkmat(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (varlist_raw, qualifiers) = split_qualifiers(main)?;
        let mut mat_name: Option<String> = None;
        let mut nomissing = false;
        let mut rownames_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["matrix", "mat"]) {
                mat_name = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("nomissing") || opt.eq_ignore_ascii_case("nomiss") {
                nomissing = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rownames", "rowname"]) {
                rownames_var = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("mkmat option is not implemented: {opt}")));
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cols = expand_varlist_columns(ds, varlist_raw.trim())?;
        if cols.is_empty() {
            return Err(rc_err(100, "mkmat requires a varlist"));
        }
        let var_names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        let mask = self.selected_mask(ds, &qualifiers)?;
        let rn_col = match &rownames_var {
            Some(rn) => Some(ds.column_index(rn)?),
            None => None,
        };
        let mut kept_rows = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if nomissing && cols.iter().any(|&c| ds.rows[r][c].as_number().is_none()) {
                continue;
            }
            kept_rows.push(r);
        }
        let nr = kept_rows.len();
        let nc = cols.len();
        let mut row_names: Vec<String> = Vec::with_capacity(nr);
        for (idx, &r) in kept_rows.iter().enumerate() {
            if let Some(rc) = rn_col {
                row_names.push(format_cell_for_display(&ds.rows[r][rc]));
            } else {
                row_names.push(format!("r{}", idx + 1));
            }
        }
        if let Some(mname) = mat_name {
            let mut data = Vec::with_capacity(nr * nc);
            for &r in &kept_rows {
                for &c in &cols {
                    data.push(ds.rows[r][c].as_number().unwrap_or(f64::NAN));
                }
            }
            let mat = StataMatrix {
                rows: nr,
                cols: nc,
                data,
                row_names,
                col_names: var_names,
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); nc],
            };
            self.matrices.insert(mname, mat);
        } else {
            for (ci, vname) in var_names.into_iter().enumerate() {
                let c = cols[ci];
                let data: Vec<f64> = kept_rows
                    .iter()
                    .map(|&r| ds.rows[r][c].as_number().unwrap_or(f64::NAN))
                    .collect();
                let mat = StataMatrix {
                    rows: nr,
                    cols: 1,
                    data,
                    row_names: row_names.clone(),
                    col_names: vec![vname.clone()],
                    row_eqs: vec![String::new(); nr],
                    col_eqs: vec![String::new()],
                };
                self.matrices.insert(vname, mat);
            }
        }
        Ok(())
    }

    /// `[D] putmata varlist | X=(varlist) ... [if] [in] [, replace view omitmissing]`
    pub(super) fn exec_putmata(&mut self, rest: &str) -> Result<(), String> {
        use std::cell::RefCell;
        use std::rc::Rc;
        let (main, options) = split_comma(rest);
        let (spec_raw, qualifiers) = split_qualifiers(main)?;
        let mut replace = false;
        let mut omitmissing = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("omitmissing") || opt.eq_ignore_ascii_case("omit") {
                omitmissing = true;
            } else if opt.eq_ignore_ascii_case("view") {
                // accepted: materialized copy in Dodo
            } else {
                return Err(rc_err(198, format!("putmata option is not implemented: {opt}")));
            }
        }
        // Parse specs: either `M=(varlist)` / `M = (varlist)` or bare `varname` / `varlist`.
        // Inside `(...)`, numeric literals like `1` produce a constant column.
        enum PutCol {
            Col(usize),
            Const(f64),
        }
        let mut specs: Vec<(String, Vec<PutCol>)> = Vec::new();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let s = spec_raw.trim();
        let bytes = s.as_bytes();
        let mut i = 0usize;
        while i < bytes.len() {
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i >= bytes.len() {
                break;
            }
            let start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'=' {
                i += 1;
            }
            let tok = s[start..i].trim();
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i < bytes.len() && bytes[i] == b'=' {
                i += 1;
                while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                if i < bytes.len() && bytes[i] == b'(' {
                    i += 1;
                    let inner_start = i;
                    let mut depth = 1usize;
                    while i < bytes.len() && depth > 0 {
                        if bytes[i] == b'(' {
                            depth += 1;
                        } else if bytes[i] == b')' {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        i += 1;
                    }
                    let inner = &s[inner_start..i];
                    if i < bytes.len() && bytes[i] == b')' {
                        i += 1;
                    }
                    let mut cols: Vec<PutCol> = Vec::new();
                    for part in inner.split_whitespace() {
                        if let Ok(num) = part.parse::<f64>() {
                            if num.is_finite() {
                                cols.push(PutCol::Const(num));
                                continue;
                            }
                        }
                        for c in expand_varlist_columns(ds, part)? {
                            cols.push(PutCol::Col(c));
                        }
                    }
                    specs.push((tok.to_string(), cols));
                } else {
                    let rhs_start = i;
                    while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                        i += 1;
                    }
                    let rhs = s[rhs_start..i].trim();
                    let cols = expand_varlist_columns(ds, rhs)?
                        .into_iter()
                        .map(PutCol::Col)
                        .collect();
                    specs.push((tok.to_string(), cols));
                }
            } else if !tok.is_empty() {
                let cols = expand_varlist_columns(ds, tok)?;
                for c in cols {
                    let vname = ds.variables[c].name.clone();
                    specs.push((vname, vec![PutCol::Col(c)]));
                }
            }
        }
        if specs.is_empty() {
            return Err(rc_err(100, "putmata requires variable or matrix specifications"));
        }
        if !replace {
            if let Some(mata) = self.mata.as_ref() {
                for (mname, _) in &specs {
                    if mata.globals.contains_key(mname) {
                        return Err(rc_err(110, format!("Mata matrix {mname} already exists; specify replace")));
                    }
                }
            }
        }
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut all_cols: Vec<usize> = Vec::new();
        let mut resolved: Vec<(String, Vec<PutCol>, bool)> = Vec::new();
        for (mname, cols) in specs {
            let is_str = cols.iter().any(|pc| match pc {
                PutCol::Col(ci) => matches!(
                    ds.variables[*ci].storage_type,
                    VariableType::FixedString(_) | VariableType::LongString
                ),
                PutCol::Const(_) => false,
            });
            for pc in &cols {
                if let PutCol::Col(ci) = pc {
                    all_cols.push(*ci);
                }
            }
            resolved.push((mname, cols, is_str));
        }
        let mut kept_rows = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if omitmissing
                && all_cols.iter().any(|&c| match &ds.rows[r][c] {
                    Cell::Missing | Cell::ExtendedMissing(_) => true,
                    Cell::String(st) => st.is_empty(),
                    Cell::Number(x) => !x.is_finite(),
                })
            {
                continue;
            }
            kept_rows.push(r);
        }
        let nr = kept_rows.len();
        let mut built: Vec<(String, crate::mata::Value)> = Vec::with_capacity(resolved.len());
        for (mname, cols, is_str) in resolved {
            let nc = cols.len();
            let val = if is_str {
                let mut d = Vec::with_capacity(nr * nc);
                for &r in &kept_rows {
                    for pc in &cols {
                        d.push(match pc {
                            PutCol::Col(c) => match &ds.rows[r][*c] {
                                Cell::String(st) => st.clone(),
                                other => format_cell_for_display(other),
                            },
                            PutCol::Const(v) => format_stata_number(*v),
                        });
                    }
                }
                crate::mata::Value::Str(crate::mata::SMat { r: nr, c: nc, d })
            } else {
                let mut d = Vec::with_capacity(nr * nc);
                for &r in &kept_rows {
                    for pc in &cols {
                        d.push(match pc {
                            PutCol::Col(c) => ds.rows[r][*c].as_number().unwrap_or(crate::mata::MISSING),
                            PutCol::Const(v) => *v,
                        });
                    }
                }
                crate::mata::Value::Real(crate::mata::Mat { r: nr, c: nc, d })
            };
            built.push((mname, val));
        }
        let mata = self.mata.get_or_insert_with(crate::mata::Mata::default);
        for (mname, val) in built {
            mata.globals.insert(mname, Rc::new(RefCell::new(val)));
        }
        Ok(())
    }

    /// `[D] getmata newvar = matname | varlist [, force replace double]`
    pub(super) fn exec_getmata(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut force = false;
        let mut replace = false;
        let mut double_storage = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("double") {
                double_storage = true;
            } else if parse_paren_option(&opt, &["id"]).is_some()
                || opt.eq_ignore_ascii_case("update")
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("getmata option is not implemented: {opt}")));
            }
        }
        // Parse specs: `(v1 v2 ...)=mat`, `(stub*)=mat`, `newvar = matname`, or bare `matname`.
        let mut specs: Vec<(Vec<String>, String)> = Vec::new();
        let s = main.trim();
        let bytes = s.as_bytes();
        let mut i = 0usize;
        while i < bytes.len() {
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i >= bytes.len() {
                break;
            }
            let lhs_vars: Vec<String> = if bytes[i] == b'(' {
                i += 1;
                let start = i;
                while i < bytes.len() && bytes[i] != b')' {
                    i += 1;
                }
                let inner = s[start..i].trim();
                if i < bytes.len() && bytes[i] == b')' {
                    i += 1;
                }
                split_names(inner)
            } else {
                let start = i;
                while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'=' {
                    i += 1;
                }
                let tok = s[start..i].trim();
                if tok.is_empty() {
                    Vec::new()
                } else {
                    vec![tok.to_string()]
                }
            };
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if i < bytes.len() && bytes[i] == b'=' {
                i += 1;
                while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                let rstart = i;
                while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                let rhs = s[rstart..i].trim().to_string();
                if !lhs_vars.is_empty() && !rhs.is_empty() {
                    specs.push((lhs_vars, rhs));
                }
            } else if lhs_vars.len() == 1 {
                let name = lhs_vars[0].clone();
                specs.push((vec![name.clone()], name));
            }
        }
        if specs.is_empty() {
            return Err(rc_err(100, "getmata requires variable/matrix specifications"));
        }
        let mut resolved: Vec<(String, crate::mata::Value)> = Vec::new();
        {
            let mata = self
                .mata
                .as_ref()
                .ok_or_else(|| rc_err(111, "Mata matrix not found"))?;
            for (lhs_vars, mname) in specs {
                let val = mata
                    .globals
                    .get(&mname)
                    .ok_or_else(|| rc_err(111, format!("Mata matrix {mname} not found")))?
                    .borrow()
                    .clone();
                let ncols = match &val {
                    crate::mata::Value::Real(m) => m.c,
                    crate::mata::Value::Str(m) => m.c,
                    _ => 1,
                };
                let target_names: Vec<String> = if lhs_vars.len() == 1 && lhs_vars[0].ends_with('*')
                {
                    let stub = lhs_vars[0].trim_end_matches('*');
                    (1..=ncols).map(|c| format!("{stub}{c}")).collect()
                } else {
                    lhs_vars
                };
                if target_names.len() == 1 {
                    resolved.push((target_names[0].clone(), val));
                } else {
                    for (col_idx, vname) in target_names.into_iter().enumerate() {
                        match &val {
                            crate::mata::Value::Real(m) => {
                                let mut col_d = Vec::with_capacity(m.r);
                                for r in 0..m.r {
                                    col_d.push(if col_idx < m.c {
                                        m.at(r, col_idx)
                                    } else {
                                        f64::NAN
                                    });
                                }
                                resolved.push((
                                    vname,
                                    crate::mata::Value::Real(crate::mata::Mat {
                                        r: m.r,
                                        c: 1,
                                        d: col_d,
                                    }),
                                ));
                            }
                            crate::mata::Value::Str(m) => {
                                let mut col_d = Vec::with_capacity(m.r);
                                for r in 0..m.r {
                                    col_d.push(if col_idx < m.c {
                                        m.d[r * m.c + col_idx].clone()
                                    } else {
                                        String::new()
                                    });
                                }
                                resolved.push((
                                    vname,
                                    crate::mata::Value::Str(crate::mata::SMat {
                                        r: m.r,
                                        c: 1,
                                        d: col_d,
                                    }),
                                ));
                            }
                            other => resolved.push((vname, other.clone())),
                        }
                    }
                }
            }
        }
        let max_rows = resolved
            .iter()
            .map(|(_, v)| match v {
                crate::mata::Value::Real(m) => m.r,
                crate::mata::Value::Str(m) => m.r,
                _ => 0,
            })
            .max()
            .unwrap_or(0);
        let ds = self.dataset.get_or_insert_with(|| Dataset {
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
        let cur_n = ds.row_count();
        if cur_n != max_rows && !force && cur_n != 0 {
            return Err(rc_err(
                459,
                format!("getmata: matrix rows ({max_rows}) differ from _N ({cur_n}); specify force"),
            ));
        }
        let target_n = cur_n.max(max_rows);
        if target_n > cur_n {
            let blank_row: Vec<Cell> = ds
                .variables
                .iter()
                .map(|v| match v.storage_type {
                    VariableType::FixedString(_) | VariableType::LongString => {
                        Cell::String(String::new())
                    }
                    _ => Cell::Missing,
                })
                .collect();
            while ds.rows.len() < target_n {
                ds.rows.push(blank_row.clone());
            }
        }
        let stype = if double_storage || self.default_type == VariableType::Double {
            VariableType::Double
        } else {
            VariableType::Float
        };
        for (vname, val) in resolved {
            if replace && ds.column_index(&vname).is_ok() {
                let _ = ds.drop_variable(&vname);
            }
            match val {
                crate::mata::Value::Real(m) => {
                    if m.c <= 1 {
                        let mut col = vec![Cell::Missing; target_n];
                        for (r, slot) in col.iter_mut().enumerate().take(m.r) {
                            let x = m.d[r];
                            if !crate::mata::is_miss(x) && x.is_finite() {
                                *slot = Cell::Number(x);
                            }
                        }
                        ds.add_variable(vname, stype, col)?;
                    } else {
                        for c in 0..m.c {
                            let cname = format!("{vname}{}", c + 1);
                            if replace && ds.column_index(&cname).is_ok() {
                                let _ = ds.drop_variable(&cname);
                            }
                            let mut col = vec![Cell::Missing; target_n];
                            for (r, slot) in col.iter_mut().enumerate().take(m.r) {
                                let x = m.d[r * m.c + c];
                                if !crate::mata::is_miss(x) && x.is_finite() {
                                    *slot = Cell::Number(x);
                                }
                            }
                            ds.add_variable(cname, stype, col)?;
                        }
                    }
                }
                crate::mata::Value::Str(m) => {
                    let mut col = vec![Cell::String(String::new()); target_n];
                    let mut max_len = 1usize;
                    for (r, slot) in col.iter_mut().enumerate().take(m.r) {
                        let s = m.d[r * m.c].clone();
                        max_len = max_len.max(s.len());
                        *slot = Cell::String(s);
                    }
                    let st = VariableType::FixedString(max_len.min(2045) as u16);
                    ds.add_variable(vname, st, col)?;
                }
                _ => return Err(rc_err(198, format!("getmata: unsupported matrix type for {vname}"))),
            }
        }
        Ok(())
    }

    pub(super) fn exec_unab(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut min_vars: usize = 1;
        let mut max_vars: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["min"]) {
                if let Ok(v) = inner.trim().parse::<usize>() {
                    min_vars = v;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["max"]) {
                if let Ok(v) = inner.trim().parse::<usize>() {
                    max_vars = Some(v);
                }
            }
        }
        let (lmac, varlist) = main
            .split_once(':')
            .ok_or_else(|| "unab requires syntax: unab lmacname : varlist".to_string())?;
        let lmac = lmac.trim();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, varlist.trim())?;
        if cols.len() < min_vars {
            return Err(crate::errors::rc_err(
                111,
                format!("variable {} not found", varlist.trim()),
            ));
        }
        if let Some(mx) = max_vars {
            if cols.len() > mx {
                return Err(crate::errors::rc_err(103, "too many variables specified"));
            }
        }
        let names: Vec<String> = cols
            .into_iter()
            .map(|c| ds.variables[c].name.clone())
            .collect();
        self.locals.insert(lmac.to_string(), names.join(" "));
        Ok(())
    }


    pub(super) fn exec_teffects(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest);
        let method = match subcmd.to_ascii_lowercase().as_str() {
            "ra" => crate::regression::TeffectsMethod::Ra,
            "ipw" => crate::regression::TeffectsMethod::Ipw,
            "aipw" => crate::regression::TeffectsMethod::Aipw,
            other => {
                return Err(format!(
                    "teffects {other} is not implemented (supported: ra, ipw, aipw)"
                ))
            }
        };

        // Extract two parenthesized groups: (ovar [omvars] [, omodel]) (tvar [tmvars] [, tmodel])
        let extract_paren = |s: &str| -> Result<(String, String), String> {
            let s = s.trim_start();
            if !s.starts_with('(') {
                return Err(format!("expected '(' in teffects syntax: {s}"));
            }
            let mut depth = 0usize;
            for (idx, ch) in s.char_indices() {
                match ch {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            return Ok((s[1..idx].trim().to_string(), s[idx + 1..].trim().to_string()));
                        }
                    }
                    _ => {}
                }
            }
            Err("unclosed '(' in teffects".to_string())
        };

        let (om_spec, rem1) = extract_paren(after_sub)?;
        let (tm_spec, rem2) = extract_paren(&rem1)?;

        let (om_main, om_opts) = split_comma(&om_spec);
        let om_tokens = split_names(om_main);
        let Some((ovar, om_rhs)) = om_tokens.split_first() else {
            return Err("teffects outcome model requires an outcome variable".to_string());
        };
        let mut omodel = crate::regression::TeffectsOutcomeModel::Linear;
        for opt in split_option_tokens(om_opts) {
            match opt.to_ascii_lowercase().as_str() {
                "linear" => omodel = crate::regression::TeffectsOutcomeModel::Linear,
                "logit" => omodel = crate::regression::TeffectsOutcomeModel::Logit,
                "probit" => omodel = crate::regression::TeffectsOutcomeModel::Probit,
                "poisson" => omodel = crate::regression::TeffectsOutcomeModel::Poisson,
                _ => {}
            }
        }

        let (tm_main, tm_opts) = split_comma(&tm_spec);
        let tm_tokens = split_names(tm_main);
        let Some((tvar, tm_rhs)) = tm_tokens.split_first() else {
            return Err("teffects treatment model requires a treatment variable".to_string());
        };
        let mut tmodel = crate::regression::TeffectsTreatModel::Logit;
        for opt in split_option_tokens(tm_opts) {
            match opt.to_ascii_lowercase().as_str() {
                "logit" => tmodel = crate::regression::TeffectsTreatModel::Logit,
                "probit" => tmodel = crate::regression::TeffectsTreatModel::Probit,
                _ => {}
            }
        }

        let (qual_str, cmd_opts) = split_comma(&rem2);
        let (_, qualifiers) = split_qualifiers(qual_str)?;
        let mut stat = crate::regression::TeffectsStat::Ate;
        for opt in split_option_tokens(cmd_opts) {
            match opt.to_ascii_lowercase().as_str() {
                "ate" => stat = crate::regression::TeffectsStat::Ate,
                "atet" => stat = crate::regression::TeffectsStat::Atet,
                "pomeans" => stat = crate::regression::TeffectsStat::Pomeans,
                _ => {}
            }
        }

        let res = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_teffects(
                ds, method, stat, ovar, om_rhs, omodel, tvar, tm_rhs, tmodel, &mask,
            )?
        };

        if !quiet {
            let mname = match res.method {
                crate::regression::TeffectsMethod::Ra => "regression adjustment",
                crate::regression::TeffectsMethod::Ipw => "inverse-probability weights",
                crate::regression::TeffectsMethod::Aipw => "augmented IPW",
            };
            println!(
                "Treatment-effects estimation ({mname})   Number of obs = {}",
                res.n_obs
            );
            for i in 0..res.coef_names.len() {
                println!(
                    "  {:28} | {:11.6}  {:10.6}",
                    res.coef_names[i], res.coefs[i], res.ses[i]
                );
            }
        }

        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for i in 0..res.coef_names.len() {
            bmap.insert(res.coef_names[i].clone(), res.coefs[i]);
            semap.insert(res.coef_names[i].clone(), res.ses[i]);
            if let Some((_, short)) = res.coef_names[i].split_once(':') {
                bmap.entry(short.to_string()).or_insert(res.coefs[i]);
                semap.entry(short.to_string()).or_insert(res.ses[i]);
            }
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("teffects".to_string()));
        e_map.insert("subcmd".to_string(), Cell::String(subcmd.to_ascii_lowercase()));
        e_map.insert("depvar".to_string(), Cell::String(res.depvar));
        e_map.insert("tvar".to_string(), Cell::String(res.tvar));
        e_map.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results = e_map;
        Ok(())
    }

    pub(super) fn exec_didregress(&mut self, rest: &str, is_xt: bool, quiet: bool) -> Result<(), String> {
        let extract_paren = |s: &str| -> Result<(String, String), String> {
            let s = s.trim_start();
            if !s.starts_with('(') {
                return Err(format!("expected '(' in didregress syntax: {s}"));
            }
            let mut depth = 0usize;
            for (idx, ch) in s.char_indices() {
                match ch {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            return Ok((s[1..idx].trim().to_string(), s[idx + 1..].trim().to_string()));
                        }
                    }
                    _ => {}
                }
            }
            Err("unclosed '(' in didregress".to_string())
        };

        let (om_spec, rem1) = extract_paren(rest)?;
        let (tm_spec, rem2) = extract_paren(&rem1)?;
        let om_tokens = split_names(&om_spec);
        let Some((ovar, covars)) = om_tokens.split_first() else {
            return Err("didregress requires an outcome variable".to_string());
        };
        let tm_tokens = split_names(&tm_spec);
        let Some(tvar) = tm_tokens.first() else {
            return Err("didregress requires a treatment variable".to_string());
        };

        let (qual_str, opts_str) = split_comma(&rem2);
        let (_, qualifiers) = split_qualifiers(qual_str)?;
        let mut group_var: Option<String> = None;
        let mut time_var: Option<String> = None;
        for opt in split_option_tokens(opts_str) {
            if let Some(g) = parse_paren_option(&opt, &["group", "gr", "gro", "grou"]) {
                group_var = Some(g.trim().to_string());
            } else if let Some(t) = parse_paren_option(&opt, &["time", "ti", "tim"]) {
                time_var = Some(t.trim().to_string());
            }
        }
        if is_xt {
            if group_var.is_none() {
                group_var = self.panel_var.clone();
            }
            if time_var.is_none() {
                time_var = self.time_var.clone();
            }
        }
        let gvar = group_var.ok_or_else(|| "didregress requires group(varname)".to_string())?;
        let tvar_time = time_var.ok_or_else(|| "didregress requires time(varname)".to_string())?;

        let (fitted, n_ctrl, n_trt) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_didregress(ds, ovar, covars, tvar, &gvar, &tvar_time, &mask)?
        };

        let atet = fitted.coefs[0];
        let se = fitted.ses[0];
        if !quiet {
            println!(
                "Difference-in-differences regression   Number of obs = {}   Clusters ({gvar}) = {} (Control = {n_ctrl}, Treated = {n_trt})",
                fitted.n_obs,
                n_ctrl + n_trt
            );
            println!("  ATET ({tvar})        | {:11.7}  {:10.7}", atet, se);
        }

        let mut bmap = fitted.coef_map();
        let mut semap = fitted.se_map();
        bmap.insert(format!("ATET:r1vs0.{tvar}"), atet);
        semap.insert(format!("ATET:r1vs0.{tvar}"), se);
        bmap.insert(format!("r1vs0.{tvar}"), atet);
        semap.insert(format!("r1vs0.{tvar}"), se);
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);

        self.e_results = fitted.to_e_results();
        self.e_results.insert(
            "cmd".to_string(),
            Cell::String(if is_xt { "xtdidregress" } else { "didregress" }.to_string()),
        );
        self.e_results
            .insert("N_clust".to_string(), Cell::Number((n_ctrl + n_trt) as f64));
        self.e_results
            .insert("N_ctrl".to_string(), Cell::Number(n_ctrl as f64));
        self.e_results
            .insert("N_trt".to_string(), Cell::Number(n_trt as f64));
        self.store_fitted_regression(fitted);
        Ok(())
    }
}
