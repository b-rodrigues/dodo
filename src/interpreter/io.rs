use super::*;

impl Interpreter {

    pub(super) fn exec_postfile(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(format!("postfile option is not implemented: {opt}"));
            }
        }
        let (before_using, using_file_raw) = split_using_clause(main.trim())?;
        let raw_path = strip_quotes(using_file_raw.trim());
        let mut path = self.resolve_path(raw_path)?;
        if path.extension().is_none() {
            path.set_extension("dta");
        }
        if path.exists() && !replace {
            return Err(format!("file already exists: {} (specify , replace)", path.display()));
        }
        let (handle_name, vars_spec) = split_word(before_using.trim());
        if handle_name.is_empty() {
            return Err("postfile requires a handle name".to_string());
        }
        let variables = parse_postfile_varlist(vars_spec.trim())?;
        self.postfiles.insert(
            handle_name.to_string(),
            PostFileHandle {
                path,
                variables,
                rows: Vec::new(),
            },
        );
        Ok(())
    }

    pub(super) fn exec_post(&mut self, rest: &str) -> Result<(), String> {
        let (handle_name, exprs_str) = split_word(rest.trim());
        let exprs = split_parenthesized_exprs(exprs_str.trim())?;
        let n_cols = self
            .postfiles
            .get(handle_name)
            .ok_or_else(|| format!("postfile handle '{handle_name}' not found"))?
            .variables
            .len();
        if exprs.len() != n_cols {
            return Err(format!(
                "post '{handle_name}': expected {n_cols} expressions, got {}",
                exprs.len()
            ));
        }
        let mut row = Vec::with_capacity(n_cols);
        for expr in &exprs {
            let cell = if let Some(ds) = self.dataset.as_ref() {
                if ds.row_count() > 0 {
                    let env = self.row_env(ds, 0);
                    evaluate(expr, &env)?
                } else {
                    let env = self.scalar_env();
                    evaluate(expr, &env)?
                }
            } else {
                let env = self.scalar_env();
                evaluate(expr, &env)?
            };
            row.push(cell);
        }
        let handle = self.postfiles.get_mut(handle_name).unwrap();
        let coerced: Vec<Cell> = row
            .into_iter()
            .zip(&handle.variables)
            .map(|(c, v)| crate::dataset::coerce_cell(c, v.storage_type))
            .collect();
        handle.rows.push(coerced);
        Ok(())
    }

    pub(super) fn exec_postclose(&mut self, rest: &str) -> Result<(), String> {
        let handle_name = rest.trim();
        let handle = self
            .postfiles
            .remove(handle_name)
            .ok_or_else(|| format!("postfile handle '{handle_name}' not found"))?;
        let ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: handle.variables,
            rows: handle.rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        };
        let temp_path = temp_save_path(&handle.path);
        if let Err(err) = ds.to_dta(&temp_path) {
            let _ = fs::remove_file(&temp_path);
            return Err(err);
        }
        if let Ok(file) = fs::File::open(&temp_path) {
            let _ = file.sync_all();
        }
        fs::rename(&temp_path, &handle.path)
            .map_err(|err| format!("{}: {err}", handle.path.display()))?;
        Ok(())
    }

    pub(super) fn exec_outsheet(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut nonames = false;
        let mut noquote = false;
        let mut nolabel = false;
        let mut delim = "\t".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if low == "nonames" || low == "non" {
                nonames = true;
            } else if low == "noquote" || low == "noq" {
                noquote = true;
            } else if low == "nolabel" || low == "nol" {
                nolabel = true;
            } else if low == "comma" || low == "c" {
                delim = ",".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiter", "delim", "d"]) {
                delim = strip_quotes(inner.trim()).to_string();
            }
        }
        // Extract `using filename` from anywhere in `main`
        let (before_using, after_using) = main
            .split_once(" using ")
            .or_else(|| main.strip_prefix("using ").map(|r| ("", r)))
            .ok_or_else(|| "outsheet requires `using filename`".to_string())?;
        // Split filename from any trailing if/in after `using`
        let after_trim = after_using.trim();
        let (raw_fname, trailing_qual) = if let Some(rest_q) = after_trim.strip_prefix('"') {
            if let Some(end_q) = rest_q.find('"') {
                (&rest_q[..end_q], rest_q[end_q + 1..].trim())
            } else {
                (strip_quotes(after_trim), "")
            }
        } else {
            let (f, r) = split_word(after_trim);
            (f, r.trim())
        };
        let combined_main = if trailing_qual.is_empty() {
            before_using.trim().to_string()
        } else {
            format!("{} {}", before_using.trim(), trailing_qual)
        };
        let (varlist_str, qualifiers) = split_qualifiers(&combined_main)?;
        let path = self.resolve_path(raw_fname)?;
        if path.exists() && !replace {
            return Err(format!(
                "file {} already exists; specify replace",
                path.display()
            ));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = if varlist_str.trim().is_empty() {
            (0..ds.variables.len()).collect::<Vec<_>>()
        } else {
            expand_varlist_columns(ds, &varlist_str)?
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut out = String::new();
        if !nonames {
            let hdr: Vec<&str> = cols.iter().map(|&c| ds.variables[c].name.as_str()).collect();
            out.push_str(&hdr.join(&delim));
            out.push('\n');
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let mut fields = Vec::with_capacity(cols.len());
            for &c in &cols {
                let cell = &ds.rows[r][c];
                let s = match cell {
                    Cell::String(st) => {
                        if noquote {
                            st.clone()
                        } else {
                            format!("\"{}\"", st.replace('"', "\"\""))
                        }
                    }
                    Cell::Number(v) => {
                        if !nolabel {
                            let lbl_name = &ds.variables[c].value_label;
                            if !lbl_name.is_empty() {
                                if let Some(lbl_set) =
                                    ds.value_labels.iter().find(|s| s.name() == *lbl_name)
                                {
                                    if (v - v.round()).abs() < 1e-12 {
                                        if let Some(entry) = lbl_set
                                            .entries()
                                            .iter()
                                            .find(|e| e.value() == v.round() as i32)
                                        {
                                            let txt = entry.label();
                                            fields.push(if noquote {
                                                txt.to_string()
                                            } else {
                                                format!("\"{}\"", txt.replace('"', "\"\""))
                                            });
                                            continue;
                                        }
                                    }
                                }
                            }
                        }
                        format_stata_number(*v)
                    }
                    Cell::Missing | Cell::ExtendedMissing(_) => String::new(),
                };
                fields.push(s);
            }
            out.push_str(&fields.join(&delim));
            out.push('\n');
        }
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        fs::write(&path, out).map_err(|e| format!("could not write {}: {e}", path.display()))?;
        Ok(())
    }

    pub(super) fn exec_filefilter(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut from_pat: Option<String> = None;
        let mut to_pat: Option<String> = None;
        let mut replace = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["from", "f"]) {
                from_pat = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["to", "t"]) {
                to_pat = Some(strip_quotes(inner.trim()).to_string());
            }
        }
        let from_raw = from_pat.ok_or_else(|| "filefilter requires from()".to_string())?;
        let to_raw = to_pat.ok_or_else(|| "filefilter requires to()".to_string())?;

        // Parse two file arguments (possibly quoted)
        let mut files = Vec::new();
        let mut chars = main.trim().chars().peekable();
        while let Some(&ch) = chars.peek() {
            if ch.is_whitespace() {
                chars.next();
                continue;
            }
            if ch == '"' {
                chars.next();
                let mut s = String::new();
                for c in chars.by_ref() {
                    if c == '"' {
                        break;
                    }
                    s.push(c);
                }
                files.push(s);
            } else {
                let mut s = String::new();
                while let Some(&c) = chars.peek() {
                    if c.is_whitespace() {
                        break;
                    }
                    s.push(c);
                    chars.next();
                }
                files.push(s);
            }
        }
        if files.len() < 2 {
            return Err("filefilter requires oldfile and newfile".to_string());
        }
        let src_path = self.resolve_path(&files[0])?;
        let dst_path = self.resolve_path(&files[1])?;
        if dst_path.exists() && !replace {
            return Err(format!(
                "file {} already exists; specify replace",
                dst_path.display()
            ));
        }

        let decode_ff = |raw: &str| -> String {
            let mut out = String::new();
            let bytes = raw.as_bytes();
            let mut i = 0;
            while i < bytes.len() {
                if bytes[i] == b'\\' && i + 1 < bytes.len() {
                    let rem = &raw[i + 1..];
                    if rem.starts_with("BS") {
                        out.push('\\');
                        i += 3;
                        continue;
                    } else if rem.starts_with("LQ") {
                        out.push('`');
                        i += 3;
                        continue;
                    } else if rem.starts_with("RQ") {
                        out.push('\'');
                        i += 3;
                        continue;
                    } else if rem.starts_with('n') || rem.starts_with('U') {
                        out.push('\n');
                        i += 2;
                        continue;
                    } else if rem.starts_with('r') || rem.starts_with('M') {
                        out.push('\r');
                        i += 2;
                        continue;
                    } else if rem.starts_with('W') {
                        out.push_str("\r\n");
                        i += 2;
                        continue;
                    } else if rem.starts_with('t') {
                        out.push('\t');
                        i += 2;
                        continue;
                    } else if rem.starts_with('Q') {
                        out.push('"');
                        i += 2;
                        continue;
                    }
                }
                let ch = raw[i..].chars().next().unwrap();
                out.push(ch);
                i += ch.len_utf8();
            }
            out
        };

        let from_str = decode_ff(&from_raw);
        let to_str = decode_ff(&to_raw);
        let content = fs::read_to_string(&src_path)
            .map_err(|e| format!("filefilter: could not read {}: {e}", src_path.display()))?;
        let replaced = content.replace(&from_str, &to_str);
        if let Some(parent) = dst_path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        fs::write(&dst_path, replaced)
            .map_err(|e| format!("filefilter: could not write {}: {e}", dst_path.display()))?;
        Ok(())
    }

    pub(super) fn exec_insheet(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mapped_opts: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                mapped_opts.push("clear".to_string());
            } else if low == "comma" || low == "c" {
                mapped_opts.push("delimiters(\",\")".to_string());
            } else if low == "tab" || low == "t" {
                mapped_opts.push("delimiters(tab)".to_string());
            } else if low == "names" || low == "n" || low == "case" || low == "double" {
                // default behavior / accepted
            } else if low == "nonames" {
                mapped_opts.push("varnames(nonames)".to_string());
            } else if parse_paren_option(&opt, &["delimiter", "delimiters", "delim"]).is_some() {
                mapped_opts.push(opt);
            } else {
                return Err(format!("insheet option is not implemented: {opt}"));
            }
        }
        let import_rest = if mapped_opts.is_empty() {
            format!("delimited {}", main.trim())
        } else {
            format!("delimited {}, {}", main.trim(), mapped_opts.join(" "))
        };
        self.exec_import(&import_rest, quiet)
    }

    pub(super) fn exec_import(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        if subcmd.eq_ignore_ascii_case("excel") || subcmd.eq_ignore_ascii_case("exc") {
            return self.exec_import_excel(after_sub.trim(), quiet);
        }
        if !subcmd.eq_ignore_ascii_case("delimited") {
            return Err(format!("import {subcmd} is not implemented"));
        }
        let (main, options) = split_comma(after_sub.trim());
        let mut clear = false;
        let mut delim: Option<char> = None;
        let mut varnames_first_row = true;
        let mut stringcols_all = false;
        let mut stringcols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut numericcols_all = false;
        let mut numericcols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut rowrange: Option<(usize, Option<usize>)> = None;
        let mut colrange: Option<(usize, Option<usize>)> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiters", "delimiter", "delim"]) {
                let d = strip_quotes(&inner);
                delim = if d.eq_ignore_ascii_case("tab") || d == "\\t" {
                    Some('\t')
                } else {
                    d.chars().next()
                };
            } else if let Some(inner) = parse_paren_option(&opt, &["varnames"]) {
                if inner.eq_ignore_ascii_case("nonames") {
                    varnames_first_row = false;
                } else if inner.trim() == "1" {
                    varnames_first_row = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["rowrange", "rowr"]) {
                let s = inner.trim();
                let (a, b) = if let Some((l, r)) = s.split_once(':') {
                    let start = if l.trim().is_empty() {
                        1usize
                    } else {
                        l.trim()
                            .parse::<usize>()
                            .map_err(|_| crate::errors::rc_err(198, format!("invalid rowrange({s})")))?
                    };
                    let end = if r.trim().is_empty() {
                        None
                    } else {
                        Some(
                            r.trim()
                                .parse::<usize>()
                                .map_err(|_| crate::errors::rc_err(198, format!("invalid rowrange({s})")))?,
                        )
                    };
                    (start.max(1), end)
                } else {
                    let start = s
                        .parse::<usize>()
                        .map_err(|_| crate::errors::rc_err(198, format!("invalid rowrange({s})")))?;
                    (start.max(1), None)
                };
                rowrange = Some((a, b));
            } else if let Some(inner) = parse_paren_option(&opt, &["colrange", "colr"]) {
                let s = inner.trim();
                let (a, b) = if let Some((l, r)) = s.split_once(':') {
                    let start = if l.trim().is_empty() {
                        1usize
                    } else {
                        l.trim()
                            .parse::<usize>()
                            .map_err(|_| crate::errors::rc_err(198, format!("invalid colrange({s})")))?
                    };
                    let end = if r.trim().is_empty() {
                        None
                    } else {
                        Some(
                            r.trim()
                                .parse::<usize>()
                                .map_err(|_| crate::errors::rc_err(198, format!("invalid colrange({s})")))?,
                        )
                    };
                    (start.max(1), end)
                } else {
                    let start = s
                        .parse::<usize>()
                        .map_err(|_| crate::errors::rc_err(198, format!("invalid colrange({s})")))?;
                    (start.max(1), None)
                };
                colrange = Some((a, b));
            } else if let Some(inner) = parse_paren_option(&opt, &["stringcols", "stringc"]) {
                let s = inner.trim();
                if s.eq_ignore_ascii_case("_all") {
                    stringcols_all = true;
                } else {
                    for tok in parse_numlist(s)? {
                        if let Ok(v) = tok.parse::<usize>() {
                            if v >= 1 {
                                stringcols.insert(v);
                            }
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["numericcols", "numericc"]) {
                let s = inner.trim();
                if s.eq_ignore_ascii_case("_all") {
                    numericcols_all = true;
                } else {
                    for tok in parse_numlist(s)? {
                        if let Ok(v) = tok.parse::<usize>() {
                            if v >= 1 {
                                numericcols.insert(v);
                            }
                        }
                    }
                }
            } else if parse_paren_option(&opt, &["encoding", "case"]).is_some()
                || opt.eq_ignore_ascii_case("asdouble")
                || opt.eq_ignore_ascii_case("asfloat")
            {
                // accepted
            } else {
                return Err(format!("import delimited option is not implemented: {opt}"));
            }
        }
        if self.dataset.is_some() && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }

        let main_trimmed = main.trim();
        let raw_file = if let Some(after_using) = strip_prefix_word(main_trimmed, "using") {
            strip_quotes(after_using.trim())
        } else {
            strip_quotes(main_trimmed)
        };
        if raw_file.is_empty() {
            return Err("import delimited requires a filename".to_string());
        }
        let path = self.resolve_path(raw_file)?;
        let content = fs::read_to_string(&path)
            .map_err(|err| format!("file not found: {}: {err}", path.display()))?;
        let sep = delim.unwrap_or_else(|| {
            if path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("tsv")) {
                '\t'
            } else {
                ','
            }
        });

        let mut parsed_rows = parse_delimited_records(&content, sep);
        if let Some((r_start, r_end)) = rowrange {
            let start_idx = r_start.saturating_sub(1);
            let end_idx = r_end.unwrap_or(parsed_rows.len()).min(parsed_rows.len());
            if start_idx >= parsed_rows.len() || start_idx >= end_idx {
                parsed_rows.clear();
            } else {
                parsed_rows = parsed_rows[start_idx..end_idx].to_vec();
            }
        }
        if let Some((c_start, c_end)) = colrange {
            let start_idx = c_start.saturating_sub(1);
            for row in &mut parsed_rows {
                let end_idx = c_end.unwrap_or(row.len()).min(row.len());
                if start_idx >= row.len() || start_idx >= end_idx {
                    row.clear();
                } else {
                    *row = row[start_idx..end_idx].to_vec();
                }
            }
        }
        if parsed_rows.is_empty() {
            return Err(format!("{}: empty delimited file", path.display()));
        }

        let (raw_headers, data_rows): (Vec<String>, &[Vec<String>]) = if varnames_first_row {
            (parsed_rows[0].clone(), &parsed_rows[1..])
        } else {
            let ncols = parsed_rows[0].len();
            ((1..=ncols).map(|i| format!("v{i}")).collect(), &parsed_rows[..])
        };
        let ncols = raw_headers.len();
        let var_names = sanitize_var_names(&raw_headers);

        let mut variables: Vec<VariableMeta> = Vec::with_capacity(ncols);
        let mut columns: Vec<Vec<Cell>> = Vec::with_capacity(ncols);
        for (c, vname) in var_names.iter().enumerate() {
            let col_1based = c + 1;
            let force_string = stringcols_all || stringcols.contains(&col_1based);
            let force_numeric = numericcols_all || numericcols.contains(&col_1based);
            let mut all_numeric = !force_string;
            let mut max_str_len = 1usize;
            for r in data_rows {
                let raw = r.get(c).map(String::as_str).unwrap_or("").trim();
                max_str_len = max_str_len.max(raw.len());
                if !force_numeric
                    && !raw.is_empty()
                    && raw != "."
                    && !raw.parse::<f64>().is_ok_and(f64::is_finite)
                {
                    all_numeric = false;
                }
            }
            if all_numeric || force_numeric {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| {
                        let raw = r.get(c).map(String::as_str).unwrap_or("").trim();
                        if raw.is_empty() || raw == "." {
                            Cell::Missing
                        } else if let Ok(v) = raw.parse::<f64>() {
                            if v.is_finite() {
                                Cell::Number(v)
                            } else {
                                Cell::Missing
                            }
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            } else {
                let width = max_str_len.min(2045) as u16;
                let stype = VariableType::FixedString(width);
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| Cell::String(r.get(c).cloned().unwrap_or_default()))
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: default_format(stype).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            }
        }

        let nrows = data_rows.len();
        let mut rows = Vec::with_capacity(nrows);
        for r in 0..nrows {
            let mut row = Vec::with_capacity(ncols);
            for col in &columns {
                row.push(col[r].clone());
            }
            rows.push(row);
        }

        if !quiet {
            println!("({ncols} vars, {nrows} obs)");
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        });
        Ok(())
    }

    pub(super) fn exec_sysuse(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let raw_name = strip_quotes(main.trim());
        if raw_name.is_empty() {
            return Err("sysuse requires a dataset name".to_string());
        }
        let mut clear = false;
        for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
            if option.eq_ignore_ascii_case("clear") {
                clear = true;
            } else {
                return Err(format!("sysuse option is not implemented: {option}"));
            }
        }
        if self.dataset.is_some() && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }
        let file_name = if raw_name.ends_with(".dta") {
            raw_name.to_string()
        } else {
            format!("{raw_name}.dta")
        };
        let mut search_dirs: Vec<PathBuf> = vec![self.cwd.clone(), self.cwd.join("data")];
        search_dirs.extend(self.options.adopath.iter().cloned());
        let mut found: Option<PathBuf> = None;
        for dir in search_dirs {
            let candidate = dir.join(&file_name);
            if candidate.is_file() {
                found = Some(candidate);
                break;
            }
        }
        let path = found.ok_or_else(|| {
            format!("sysuse: dataset '{file_name}' not found in working directory or adopath")
        })?;
        let dataset = Dataset::from_dta(&path)?;
        if !quiet {
            println!(
                "({} observations, {} variables)",
                dataset.row_count(),
                dataset.variables.len()
            );
        }
        self.dataset = Some(dataset);
        Ok(())
    }

    pub(super) fn exec_import_excel(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        let mut firstrow = false;
        let mut allstring = false;
        let mut sheet_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if opt.eq_ignore_ascii_case("firstrow") || opt.eq_ignore_ascii_case("first") {
                firstrow = true;
            } else if opt.eq_ignore_ascii_case("allstring") || opt.eq_ignore_ascii_case("allstr") {
                allstring = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["sheet", "sh"]) {
                sheet_name = Some(strip_quotes(&inner).to_string());
            } else if parse_paren_option(&opt, &["cellrange", "cellra", "case"]).is_some()
                || opt.eq_ignore_ascii_case("describe")
            {
                // accepted compatibility options
            } else {
                return Err(format!("import excel option is not implemented: {opt}"));
            }
        }
        if self.dataset.is_some() && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }
        let main_trimmed = main.trim();
        let raw_file = if let Some(after_using) = strip_prefix_word(main_trimmed, "using") {
            strip_quotes(after_using.trim())
        } else {
            strip_quotes(main_trimmed)
        };
        if raw_file.is_empty() {
            return Err("import excel requires a filename".to_string());
        }
        let path = self.resolve_path(raw_file)?;
        let mut workbook = open_workbook_auto(&path)
            .map_err(|err| format!("import excel failed to open {}: {err}", path.display()))?;
        let target_sheet = match sheet_name {
            Some(s) => s,
            None => workbook
                .sheet_names()
                .first()
                .cloned()
                .ok_or_else(|| format!("{}: workbook has no sheets", path.display()))?,
        };
        let range = workbook
            .worksheet_range(&target_sheet)
            .map_err(|err| format!("import excel sheet '{target_sheet}': {err}"))?;
        let all_rows: Vec<Vec<Data>> = range.rows().map(|r| r.to_vec()).collect();
        if all_rows.is_empty() {
            return Err(format!("{}: worksheet '{target_sheet}' is empty", path.display()));
        }
        let ncols = all_rows.iter().map(Vec::len).max().unwrap_or(0);
        let (raw_headers, data_rows): (Vec<String>, &[Vec<Data>]) = if firstrow {
            let hdrs = (0..ncols)
                .map(|c| {
                    all_rows[0]
                        .get(c)
                        .map(|d| d.to_string())
                        .unwrap_or_default()
                })
                .collect();
            (hdrs, &all_rows[1..])
        } else {
            let hdrs = (0..ncols)
                .map(|c| {
                    let mut n = c;
                    let mut letters = String::new();
                    loop {
                        letters.insert(0, (b'A' + (n % 26) as u8) as char);
                        if n < 26 {
                            break;
                        }
                        n = n / 26 - 1;
                    }
                    letters
                })
                .collect();
            (hdrs, &all_rows[..])
        };
        let var_names = sanitize_var_names(&raw_headers);
        let mut variables: Vec<VariableMeta> = Vec::with_capacity(ncols);
        let mut columns: Vec<Vec<Cell>> = Vec::with_capacity(ncols);
        for (c, vname) in var_names.iter().enumerate() {
            let mut all_numeric = !allstring;
            let mut max_str_len = 1usize;
            for r in data_rows {
                match r.get(c) {
                    None | Some(Data::Empty) => {}
                    Some(Data::Int(_)) | Some(Data::Float(_)) | Some(Data::Bool(_)) => {}
                    Some(other) => {
                        let s = other.to_string();
                        let t = s.trim();
                        max_str_len = max_str_len.max(s.len());
                        if !t.is_empty() && t != "." && !t.parse::<f64>().is_ok_and(f64::is_finite) {
                            all_numeric = false;
                        }
                    }
                }
            }
            if all_numeric {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| match r.get(c) {
                        None | Some(Data::Empty) => Cell::Missing,
                        Some(Data::Int(v)) => Cell::Number(*v as f64),
                        Some(Data::Float(v)) => {
                            if v.is_finite() {
                                Cell::Number(*v)
                            } else {
                                Cell::Missing
                            }
                        }
                        Some(Data::Bool(b)) => Cell::Number(if *b { 1.0 } else { 0.0 }),
                        Some(other) => {
                            let s = other.to_string();
                            let t = s.trim();
                            if t.is_empty() || t == "." {
                                Cell::Missing
                            } else {
                                t.parse::<f64>()
                                    .ok()
                                    .filter(|v| v.is_finite())
                                    .map_or(Cell::Missing, Cell::Number)
                            }
                        }
                    })
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            } else {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| match r.get(c) {
                        None | Some(Data::Empty) => Cell::String(String::new()),
                        Some(other) => Cell::String(other.to_string()),
                    })
                    .collect();
                for cell in &vals {
                    if let Cell::String(s) = cell {
                        max_str_len = max_str_len.max(s.len());
                    }
                }
                let width = max_str_len.clamp(1, 2045) as u16;
                let stype = VariableType::FixedString(width);
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: default_format(stype).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            }
        }
        let nrows = data_rows.len();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(nrows);
        for r in 0..nrows {
            let mut row = Vec::with_capacity(ncols);
            for col in &columns {
                row.push(col[r].clone());
            }
            rows.push(row);
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        });
        if !quiet {
            println!("({ncols} vars, {nrows} obs)");
        }
        Ok(())
    }

    pub(super) fn exec_export(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        if subcmd.eq_ignore_ascii_case("excel") {
            return self.exec_export_excel(after_sub.trim(), quiet);
        }
        if !subcmd.eq_ignore_ascii_case("delimited") {
            return Err(format!("export {subcmd} is not implemented"));
        }
        let (main, options) = split_comma(after_sub.trim());
        let mut replace = false;
        let mut novarnames = false;
        let mut sep = ',';
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("novarnames") {
                novarnames = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiter", "delimiters", "delim"]) {
                let d = strip_quotes(&inner);
                if d.eq_ignore_ascii_case("tab") || d == "\\t" {
                    sep = '\t';
                } else if let Some(ch) = d.chars().next() {
                    sep = ch;
                }
            } else if opt.eq_ignore_ascii_case("nolabel") || opt.eq_ignore_ascii_case("quote") {
                // accepted
            } else {
                return Err(format!("export delimited option is not implemented: {opt}"));
            }
        }

        let (before_qual, qualifiers) = split_qualifiers(main)?;
        let (var_part, file_part) = split_using_clause(before_qual.trim())
            .unwrap_or_else(|_| (String::new(), before_qual.trim().to_string()));
        let raw_file = strip_quotes(file_part.trim());
        if raw_file.is_empty() {
            return Err("export delimited requires a filename after 'using'".to_string());
        }
        let path = self.resolve_path(raw_file)?;
        if path.exists() && !replace {
            return Err(format!("file already exists: {} (specify , replace)", path.display()));
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let names = split_names(&var_part);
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

        let mut out = String::new();
        if !novarnames {
            let header: Vec<String> = indices
                .iter()
                .map(|&c| escape_delimited(&dataset.variables[c].name, sep))
                .collect();
            out.push_str(&header.join(&sep.to_string()));
            out.push('\n');
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let fields: Vec<String> = indices
                .iter()
                .map(|&c| {
                    let raw = match &dataset.rows[r][c] {
                        Cell::Missing | Cell::ExtendedMissing(_) => String::new(),
                        Cell::Number(n) => format_stata_number(*n),
                        Cell::String(s) => s.clone(),
                    };
                    escape_delimited(&raw, sep)
                })
                .collect();
            out.push_str(&fields.join(&sep.to_string()));
            out.push('\n');
        }
        fs::write(&path, out).map_err(|err| format!("{}: {err}", path.display()))?;
        if !quiet {
            println!("file {} saved", path.display());
        }
        Ok(())
    }

    pub(super) fn exec_export_excel(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut firstrow_vars = false;
        let mut firstrow_labels = false;
        let mut sheet_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "replace" {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["firstrow", "first"]) {
                let ilow = inner.trim().to_ascii_lowercase();
                if ilow.starts_with("varl") {
                    firstrow_labels = true;
                } else {
                    firstrow_vars = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sheet"]) {
                let (sname, _) = split_comma(&inner);
                sheet_name = Some(strip_quotes(sname.trim()).to_string());
            }
        }
        let (before_using, after_using) = main
            .split_once(" using ")
            .or_else(|| main.strip_prefix("using ").map(|r| ("", r)))
            .unwrap_or(("", main.trim()));
        let after_trim = after_using.trim();
        let (raw_fname, trailing_qual) = if let Some(rest_q) = after_trim.strip_prefix('"') {
            if let Some(end_q) = rest_q.find('"') {
                (&rest_q[..end_q], rest_q[end_q + 1..].trim())
            } else {
                (strip_quotes(after_trim), "")
            }
        } else {
            let (f, r) = split_word(after_trim);
            (f, r.trim())
        };
        let combined_main = if trailing_qual.is_empty() {
            before_using.trim().to_string()
        } else {
            format!("{} {}", before_using.trim(), trailing_qual)
        };
        let (varlist_str, qualifiers) = split_qualifiers(&combined_main)?;
        let mut path = self.resolve_path(raw_fname)?;
        if path.extension().is_none() {
            path.set_extension("xlsx");
        }
        if path.exists() && !replace {
            return Err(format!(
                "file {} already exists; specify replace",
                path.display()
            ));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = if varlist_str.trim().is_empty() {
            (0..ds.variables.len()).collect::<Vec<_>>()
        } else {
            expand_varlist_columns(ds, &varlist_str)?
        };
        let mask = self.selected_mask(ds, &qualifiers)?;

        let mut wb = rust_xlsxwriter::Workbook::new();
        let ws = wb.add_worksheet();
        if let Some(ref sname) = sheet_name {
            let _ = ws.set_name(sname);
        }
        let mut row_out: u32 = 0;
        if firstrow_vars || firstrow_labels {
            for (c_out, &c) in cols.iter().enumerate() {
                let hdr = if firstrow_labels && !ds.variables[c].label.is_empty() {
                    ds.variables[c].label.as_str()
                } else {
                    ds.variables[c].name.as_str()
                };
                ws.write_string(row_out, c_out as u16, hdr)
                    .map_err(|e| e.to_string())?;
            }
            row_out += 1;
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            for (c_out, &c) in cols.iter().enumerate() {
                match &ds.rows[r][c] {
                    Cell::Number(v) if v.is_finite() => {
                        ws.write_number(row_out, c_out as u16, *v)
                            .map_err(|e| e.to_string())?;
                    }
                    Cell::String(s) => {
                        ws.write_string(row_out, c_out as u16, s)
                            .map_err(|e| e.to_string())?;
                    }
                    _ => {}
                }
            }
            row_out += 1;
        }
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                let _ = fs::create_dir_all(parent);
            }
        }
        wb.save(&path)
            .map_err(|e| format!("could not write {}: {e}", path.display()))?;
        if !quiet {
            println!("file {} saved", path.display());
        }
        Ok(())
    }
}
