use super::*;
use crate::output::{print, println};

impl Interpreter {

    pub(super) fn eval_extended_macro_fn(&mut self, expr: &str) -> Result<String, String> {
        let trimmed = expr.trim();
        let (mut func, mut rest) = split_word(trimmed);
        // Support parenthesized matrix extended macro calls like `: rownames(e(sumstats))`
        let owned_rest: String;
        if let Some(lp) = func.find('(') {
            let prefix = &func[..lp];
            let p_low = prefix.to_ascii_lowercase();
            if matches!(
                p_low.as_str(),
                "rownames"
                    | "rowname"
                    | "rownam"
                    | "rowna"
                    | "rown"
                    | "colnames"
                    | "colname"
                    | "colnam"
                    | "colna"
                    | "coln"
                    | "roweq"
                    | "rowe"
                    | "coleq"
                    | "cole"
                    | "rowfullnames"
                    | "rowfullname"
                    | "rowfulln"
                    | "rowf"
                    | "colfullnames"
                    | "colfullname"
                    | "colfulln"
                    | "colf"
                    | "rowsof"
                    | "colsof"
            ) {
                let after_lp = &trimmed[lp + 1..];
                if let Some(rp) = after_lp.rfind(')') {
                    let inside = after_lp[..rp].trim();
                    let trailing = after_lp[rp + 1..].trim();
                    owned_rest = if trailing.is_empty() {
                        inside.to_string()
                    } else {
                        format!("{inside} {trailing}")
                    };
                    func = prefix;
                    rest = &owned_rest;
                }
            }
        }
        match func.to_ascii_lowercase().as_str() {
            "di" | "dis" | "disp" | "display" => self.format_display(rest.trim()),
            "copy" => {
                let (scope, name_raw) = split_word(rest.trim());
                let name = name_raw.trim();
                match scope.to_ascii_lowercase().as_str() {
                    "loc" | "loca" | "local" => Ok(self.locals.get(name).cloned().unwrap_or_default()),
                    "glo" | "glob" | "globa" | "global" => {
                        Ok(self.globals.get(name).cloned().unwrap_or_default())
                    }
                    other => Err(format!(
                        "extended macro function 'copy {other}' is not implemented"
                    )),
                }
            }
            "env" => {
                let var_name = strip_quotes(rest.trim());
                Ok(std::env::var(var_name).unwrap_or_default())
            }
            "set" => {
                let key = rest.trim().to_ascii_lowercase();
                if key == "type" {
                    return Ok("float".to_string());
                }
                let env = self.scalar_env();
                match evaluate(&format!("c({key})"), &env) {
                    Ok(cell) => Ok(format_cell_for_display(&cell)),
                    Err(_) => Ok(String::new()),
                }
            }
            "var" | "vari" | "varia" | "variab" | "variabl" | "variable" => {
                let (sub, vrest) = split_word(rest.trim());
                let sub_low = sub.to_ascii_lowercase();
                if !sub_low.is_empty() && "label".starts_with(&sub_low) {
                    let vname = vrest.trim();
                    if let Some(ds) = &self.dataset {
                        if let Ok(col) = ds.column_index(vname) {
                            return Ok(ds.variables[col].label.clone());
                        }
                    }
                    Ok(String::new())
                } else {
                    Err(format!("extended macro function 'variable {sub}' is not implemented"))
                }
            }
            "val" | "valu" | "value" => {
                let (sub, vrest) = split_word(rest.trim());
                let sub_low = sub.to_ascii_lowercase();
                if !sub_low.is_empty() && "label".starts_with(&sub_low) {
                    let vname = vrest.trim();
                    if let Some(ds) = &self.dataset {
                        if let Ok(col) = ds.column_index(vname) {
                            return Ok(ds.variables[col].value_label.clone());
                        }
                    }
                    Ok(String::new())
                } else {
                    Err(format!("extended macro function 'value {sub}' is not implemented"))
                }
            }
            "format" | "for" | "form" | "forma" => {
                let vname = rest.trim();
                if let Some(ds) = &self.dataset {
                    if let Ok(col) = ds.column_index(vname) {
                        return Ok(ds.variables[col].format.clone());
                    }
                }
                Ok(String::new())
            }
            "type" => {
                let vname = rest.trim();
                if let Some(ds) = &self.dataset {
                    if let Ok(col) = ds.column_index(vname) {
                        let t = match ds.variables[col].storage_type {
                            VariableType::Byte => "byte".to_string(),
                            VariableType::Int => "int".to_string(),
                            VariableType::Long => "long".to_string(),
                            VariableType::Float => "float".to_string(),
                            VariableType::Double => "double".to_string(),
                            VariableType::FixedString(n) => format!("str{n}"),
                            VariableType::LongString => "strL".to_string(),
                        };
                        return Ok(t);
                    }
                }
                Ok(String::new())
            }
            "sortedby" => {
                if let Some(ds) = &self.dataset {
                    let names: Vec<String> = ds
                        .sort_order
                        .iter()
                        .filter_map(|&idx| {
                            ds.variables.get(idx as usize).map(|v| v.name.clone())
                        })
                        .collect();
                    Ok(names.join(" "))
                } else {
                    Ok(String::new())
                }
            }
            "data" => {
                let (sub, _) = split_word(rest.trim());
                let sub_low = sub.to_ascii_lowercase();
                if !sub_low.is_empty() && "label".starts_with(&sub_low) {
                    Ok(self
                        .dataset
                        .as_ref()
                        .map(|ds| ds.dataset_label.clone())
                        .unwrap_or_default())
                } else {
                    Err(format!("extended macro function 'data {sub}' is not implemented"))
                }
            }
            "label" | "la" | "lab" | "labe" => {
                // Stata `[P] macro`: `: label {lblname|(varname)} {maxlength | # [#]} [, strict]`
                let (main, opts) = split_comma(rest.trim());
                let strict = split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("strict"));
                let (raw_lbl, after_lbl) = split_word(main.trim());
                let is_var_lookup = raw_lbl.starts_with('(') && raw_lbl.ends_with(')');
                let inner_name = raw_lbl.trim_matches(|c| c == '(' || c == ')');
                let (val_str, maxlen_str) = split_word(after_lbl.trim());
                let val_str = val_str.trim();
                let maxlen: Option<usize> = maxlen_str.trim().parse::<usize>().ok();
                if val_str.eq_ignore_ascii_case("maxlength") {
                    let mut best = 0usize;
                    if let Some(ds) = &self.dataset {
                        let resolved_lbl: Option<&str> = if is_var_lookup {
                            ds.variable_index(inner_name)
                                .map(|idx| ds.variables[idx].value_label.as_str())
                                .filter(|s| !s.is_empty())
                        } else {
                            Some(inner_name)
                        };
                        if let Some(lblname) = resolved_lbl {
                            if let Some(set) = ds.value_labels.iter().find(|s| s.name() == lblname) {
                                best = set
                                    .entries()
                                    .iter()
                                    .map(|e| e.label().chars().count())
                                    .max()
                                    .unwrap_or(0);
                            }
                        }
                    }
                    return Ok(best.to_string());
                }
                if let Ok(code) = val_str.parse::<i32>() {
                    if let Some(ds) = &self.dataset {
                        let resolved_lbl: Option<&str> = if is_var_lookup {
                            ds.variable_index(inner_name)
                                .map(|idx| ds.variables[idx].value_label.as_str())
                                .filter(|s| !s.is_empty())
                        } else {
                            Some(inner_name)
                        };
                        if let Some(lblname) = resolved_lbl {
                            if let Some(set) = ds.value_labels.iter().find(|s| s.name() == lblname) {
                                if let Some(entry) = set.entries().iter().find(|e| e.value() == code) {
                                    let mut text = entry.label().to_string();
                                    if let Some(ml) = maxlen {
                                        text = text.chars().take(ml).collect();
                                    }
                                    return Ok(text);
                                }
                            }
                        }
                    }
                }
                if strict {
                    Ok(String::new())
                } else {
                    Ok(val_str.to_string())
                }
            }
            "word" => {
                let trimmed_rest = rest.trim();
                let (sub, after) = split_word(trimmed_rest);
                if sub.eq_ignore_ascii_case("count") {
                    Ok(split_quoted_tokens(after.trim()).len().to_string())
                } else if sub.len() > 5
                    && sub[..5].eq_ignore_ascii_case("count")
                    && sub.as_bytes()[5] == b'('
                {
                    let remainder = &trimmed_rest[5..];
                    Ok(split_quoted_tokens(remainder.trim()).len().to_string())
                } else if let Ok(idx) = sub.parse::<i64>() {
                    let (kw, list_str) = split_word(after.trim());
                    if !kw.eq_ignore_ascii_case("of") {
                        return Err(format!("invalid word extended macro function: {expr}"));
                    }
                    let words = split_quoted_tokens(list_str.trim());
                    let chosen = if idx > 0 {
                        words.get((idx - 1) as usize).cloned().unwrap_or_default()
                    } else if idx < 0 {
                        let rev = words.len() as i64 + idx;
                        if rev >= 0 {
                            words.get(rev as usize).cloned().unwrap_or_default()
                        } else {
                            String::new()
                        }
                    } else {
                        String::new()
                    };
                    Ok(chosen)
                } else {
                    Err(format!("extended macro function 'word {sub}' is not implemented"))
                }
            }
            "list" => self.eval_macro_list_fn(rest.trim()),
            "length" | "strlen" | "ustrlen" | "udstrlen" => {
                let (scope, after) = split_word(rest.trim());
                let scope_low = scope.to_ascii_lowercase();
                let text = if matches!(scope_low.as_str(), "local" | "loca" | "loc") {
                    self.locals.get(after.trim()).cloned().unwrap_or_default()
                } else if matches!(scope_low.as_str(), "global" | "globa" | "glob" | "glo" | "gl") {
                    self.globals.get(after.trim()).cloned().unwrap_or_default()
                } else {
                    strip_quotes(rest.trim()).to_string()
                };
                let count = match func.to_ascii_lowercase().as_str() {
                    "length" | "strlen" => text.len(),
                    "ustrlen" => text.chars().count(),
                    "udstrlen" => text
                        .chars()
                        .map(|ch| {
                            let cp = ch as u32;
                            // Combining marks (zero display width)
                            if (0x0300..=0x036F).contains(&cp)
                                || (0x1AB0..=0x1AFF).contains(&cp)
                                || (0x1DC0..=0x1DFF).contains(&cp)
                                || (0x20D0..=0x20FF).contains(&cp)
                                || (0xFE20..=0xFE2F).contains(&cp)
                            {
                                0
                            // East Asian Wide / Fullwidth / CJK / common emoji blocks (width 2)
                            } else if (0x1100..=0x115F).contains(&cp)
                                || (0x2E80..=0xA4CF).contains(&cp)
                                || (0xAC00..=0xD7A3).contains(&cp)
                                || (0xF900..=0xFAFF).contains(&cp)
                                || (0xFE10..=0xFE6F).contains(&cp)
                                || (0xFF01..=0xFF60).contains(&cp)
                                || (0xFFE0..=0xFFE6).contains(&cp)
                                || (0x1F300..=0x1FAFF).contains(&cp)
                                || (0x20000..=0x3FFFD).contains(&cp)
                            {
                                2
                            } else {
                                1
                            }
                        })
                        .sum(),
                    _ => text.chars().count(),
                };
                Ok(count.to_string())
            }
            "subinstr" => {
                let (main, options) = split_comma(rest.trim());
                let tokens = split_quoted_tokens(main);
                if tokens.len() < 4 {
                    return Err(format!("invalid subinstr extended macro: {expr}"));
                }
                let scope0 = tokens[0].to_ascii_lowercase();
                let src = if matches!(scope0.as_str(), "local" | "loca" | "loc") {
                    self.locals.get(&tokens[1]).cloned().unwrap_or_default()
                } else if matches!(scope0.as_str(), "global" | "globa" | "glob" | "glo") {
                    self.globals.get(&tokens[1]).cloned().unwrap_or_default()
                } else {
                    return Err(format!("subinstr requires local or global: {expr}"));
                };
                let from = &tokens[2];
                let to = &tokens[3];
                let opts = split_option_tokens(options);
                let replace_all = opts.iter().any(|o| o.eq_ignore_ascii_case("all"));
                let word_only = opts.iter().any(|o| o.eq_ignore_ascii_case("word"));
                let mut count_target: Option<(bool, String)> = None; // (is_global, name)
                for opt in &opts {
                    if let Some(inner) = parse_paren_option(opt, &["count", "c"]) {
                        let (scope, cname) = split_word(inner.trim());
                        let sc = scope.to_ascii_lowercase();
                        if matches!(sc.as_str(), "local" | "loca" | "loc") {
                            count_target = Some((false, cname.trim().to_string()));
                        } else if matches!(sc.as_str(), "global" | "globa" | "glob" | "glo") {
                            count_target = Some((true, cname.trim().to_string()));
                        }
                    }
                }
                let mut count: usize = 0;
                let replaced = if word_only {
                    src.split_whitespace()
                        .map(|w| {
                            if w == from && (replace_all || count == 0) {
                                count += 1;
                                to.as_str()
                            } else {
                                w
                            }
                        })
                        .collect::<Vec<_>>()
                        .join(" ")
                } else if from.is_empty() {
                    src
                } else if replace_all {
                    count = src.matches(from.as_str()).count();
                    src.replace(from, to)
                } else if src.contains(from.as_str()) {
                    count = 1;
                    src.replacen(from, to, 1)
                } else {
                    src
                };
                if let Some((is_global, cname)) = count_target {
                    if is_global {
                        self.globals.insert(cname, count.to_string());
                    } else {
                        self.locals.insert(cname, count.to_string());
                    }
                }
                Ok(replaced)
            }
            "piece" => {
                // piece #1 #2 of "str"
                let tokens = split_quoted_tokens(rest.trim());
                if tokens.len() >= 4 && tokens[2].eq_ignore_ascii_case("of") {
                    let idx: usize = tokens[0].parse().unwrap_or(1);
                    let width: usize = tokens[1].parse().unwrap_or(80).max(1);
                    let text = &tokens[3];
                    let chars: Vec<char> = text.chars().collect();
                    let start = idx.saturating_sub(1) * width;
                    if start >= chars.len() {
                        Ok(String::new())
                    } else {
                        let end = (start + width).min(chars.len());
                        Ok(chars[start..end].iter().collect())
                    }
                } else {
                    Ok(String::new())
                }
            }
            "results" => {
                // Stata `[P] macro`: `: results <cmd>` returns "rclass", "eclass", "sclass", or "".
                let cmd = rest.trim();
                let low = cmd.to_ascii_lowercase();
                if let Some(prog) = self
                    .lookup_user_program(cmd)
                    .or_else(|| self.lookup_user_program(&low))
                {
                    let cls = if prog.eclass {
                        "eclass"
                    } else if prog.rclass {
                        "rclass"
                    } else if prog.sclass {
                        "sclass"
                    } else {
                        ""
                    };
                    return Ok(cls.to_string());
                }
                let cls = match low.as_str() {
                    "summarize" | "su" | "sum" | "summ" | "summa" | "summar" | "summari"
                    | "summariz" | "tabulate" | "ta" | "tab" | "tabu" | "tabul" | "tabula"
                    | "tabulat" | "count" | "cou" | "coun" | "correlate" | "cor" | "corr"
                    | "pwcorr" | "ttest" | "describe" | "d" | "de" | "des" | "desc" | "descr"
                    | "descri" | "describ" | "levelsof" | "unab" | "codebook" | "tabstat"
                    | "centile" | "pctile" | "ksmirnov" | "ranksum" | "signrank" | "prtest"
                    | "sdtest" | "oneway" | "return" | "ret" | "findfile" | "ds" => "rclass",
                    "regress" | "reg" | "regr" | "regre" | "regres" | "logit" | "probit"
                    | "logistic" | "ologit" | "oprobit" | "mlogit" | "poisson" | "nbreg"
                    | "tobit" | "areg" | "xtreg" | "ivregress" | "ivreg" | "qreg" | "rreg"
                    | "stcox" | "streg" | "glm" | "mean" | "total" | "proportion" | "ratio"
                    | "mixed" | "xtmixed" | "cnreg" | "intreg" | "heckman" | "ereturn" => {
                        "eclass"
                    }
                    "sreturn" => "sclass",
                    _ => "",
                };
                Ok(cls.to_string())
            }
            "rowsof" | "colsof" => {
                let mname = rest.trim();
                let Some(mat) = resolve_matrix(
                    mname,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) else {
                    return Ok(String::new());
                };
                let n = if func.eq_ignore_ascii_case("rowsof") {
                    mat.rows
                } else {
                    mat.cols
                };
                Ok(n.to_string())
            }
            "rownames" | "rowname" | "rownam" | "rowna" | "rown" | "colnames" | "colname"
            | "colnam" | "colna" | "coln" | "roweq" | "rowe" | "coleq" | "cole"
            | "rowfullnames" | "rowfullname" | "rowfulln" | "rowf" | "colfullnames"
            | "colfullname" | "colfulln" | "colf" => {
                let (main, options) = split_comma(rest.trim());
                let mname = main.trim();
                let quoted = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("quoted") || o.eq_ignore_ascii_case("q"));
                let Some(mat) = resolve_matrix(
                    mname,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) else {
                    return Ok(String::new());
                };
                let items = match func.to_ascii_lowercase().as_str() {
                    "rownames" | "rowname" | "rownam" | "rowna" | "rown" => mat.row_names,
                    "colnames" | "colname" | "colnam" | "colna" | "coln" => mat.col_names,
                    "roweq" | "rowe" => mat.row_eqs,
                    "coleq" | "cole" => mat.col_eqs,
                    "rowfullnames" | "rowfullname" | "rowfulln" | "rowf" => mat.row_fullnames(),
                    "colfullnames" | "colfullname" | "colfulln" | "colf" => mat.col_fullnames(),
                    _ => Vec::new(),
                };
                if quoted {
                    Ok(items
                        .iter()
                        .map(|s| format!("\"{s}\""))
                        .collect::<Vec<_>>()
                        .join(" "))
                } else {
                    Ok(items.join(" "))
                }
            }
            "e(scalars)" => Ok(self
                .e_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::Number(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "e(macros)" => Ok(self
                .e_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::String(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "e(matrices)" => {
                let mut ks: Vec<String> = self.e_matrices.keys().cloned().collect();
                if self.last_regression.is_some() {
                    if !ks.iter().any(|k| k == "b") {
                        ks.push("b".to_string());
                    }
                    if !ks.iter().any(|k| k == "V") {
                        ks.push("V".to_string());
                    }
                }
                ks.sort();
                Ok(ks.join(" "))
            }
            "e(functions)" => {
                if self.last_regression.is_some() || self.e_sample.is_some() {
                    Ok("sample".to_string())
                } else {
                    Ok(String::new())
                }
            }
            "r(scalars)" => Ok(self
                .r_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::Number(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "r(macros)" => Ok(self
                .r_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::String(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "r(matrices)" => {
                let mut ks: Vec<String> = self.r_matrices.keys().cloned().collect();
                ks.sort();
                Ok(ks.join(" "))
            }
            "s(macros)" => {
                let mut ks: Vec<String> = self.s_results.keys().cloned().collect();
                ks.sort();
                Ok(ks.join(" "))
            }
            "environment" => {
                let var = strip_quotes(rest.trim());
                Ok(std::env::var(var).unwrap_or_default())
            }
            "pwd" => Ok(self.cwd.display().to_string()),
            "char" => {
                // `: char _dta[cname]`, `: char varname[cname]`, `: char _dta[]`, `: char varname[]`
                let spec = rest.trim();
                let Some(open) = spec.find('[') else {
                    return Ok(String::new());
                };
                if !spec.ends_with(']') {
                    return Ok(String::new());
                }
                let target = spec[..open].trim();
                let cname = spec[open + 1..spec.len() - 1].trim();
                let Some(ds) = &self.dataset else {
                    return Ok(String::new());
                };
                let is_dta = target.eq_ignore_ascii_case("_dta");
                let resolved_var = if is_dta {
                    None
                } else {
                    ds.variable_index(target)
                        .map(|idx| ds.variables[idx].name.as_str())
                };
                if !is_dta && resolved_var.is_none() {
                    return Ok(String::new());
                }
                if cname.is_empty() {
                    let mut names: Vec<String> = ds
                        .characteristics
                        .iter()
                        .filter(|c| match (is_dta, c.target()) {
                            (
                                true,
                                dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                            ) => true,
                            (
                                false,
                                dta::stata::dta::characteristic::CharacteristicTarget::Variable(v),
                            ) => Some(v.as_str()) == resolved_var,
                            _ => false,
                        })
                        .map(|c| c.name().to_string())
                        .collect();
                    names.sort();
                    names.dedup();
                    return Ok(names.join(" "));
                }
                for c in ds.characteristics.iter().rev() {
                    let matches_target = match (is_dta, c.target()) {
                        (
                            true,
                            dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
                        ) => true,
                        (
                            false,
                            dta::stata::dta::characteristic::CharacteristicTarget::Variable(v),
                        ) => Some(v.as_str()) == resolved_var,
                        _ => false,
                    };
                    if matches_target && c.name() == cname {
                        return Ok(c.value().to_string());
                    }
                }
                Ok(String::new())
            }
            "dir" => {
                // `: dir "<dirname>" files|dirs|other "<pattern>" [, respectcase nofail]`
                let (main, opts) = split_comma(rest.trim());
                let respectcase = split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("respectcase"));
                let toks = split_quoted_tokens(main);
                if toks.len() < 3 {
                    return Err(format!("invalid dir extended macro function: {expr}"));
                }
                let dir_path = self.resolve_path(&toks[0])?;
                let kind = toks[1].to_ascii_lowercase();
                let pattern = &toks[2];
                let Ok(entries) = fs::read_dir(&dir_path) else {
                    return Ok(String::new());
                };
                let mut matched: Vec<String> = Vec::new();
                for entry in entries.flatten() {
                    let fname = entry.file_name().to_string_lossy().into_owned();
                    if fname == "." || fname == ".." {
                        continue;
                    }
                    let Ok(ft) = entry.file_type() else {
                        continue;
                    };
                    let kind_ok = match kind.as_str() {
                        "files" | "file" => ft.is_file(),
                        "dirs" | "dir" => ft.is_dir(),
                        "other" => !ft.is_file() && !ft.is_dir(),
                        _ => false,
                    };
                    if !kind_ok {
                        continue;
                    }
                    let name_cmp = if respectcase {
                        fname.clone()
                    } else {
                        fname.to_ascii_lowercase()
                    };
                    let pat_cmp = if respectcase {
                        pattern.clone()
                    } else {
                        pattern.to_ascii_lowercase()
                    };
                    if wildcard_match(&pat_cmp, &name_cmp) {
                        matched.push(fname);
                    }
                }
                matched.sort();
                let formatted: Vec<String> = matched
                    .into_iter()
                    .map(|f| format!("\"{f}\""))
                    .collect();
                Ok(formatted.join(" "))
            }
            "r(functions)" | "s(scalars)" | "s(matrices)" | "s(functions)" => Ok(String::new()),
            "permname" => {
                let (main, opts) = split_comma(rest.trim());
                let mut max_len: usize = 32;
                for opt in split_option_tokens(opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["length", "len", "l"]) {
                        if let Ok(n) = inner.trim().parse::<usize>() {
                            max_len = n.clamp(8, 32);
                        }
                    }
                }
                let raw = main.trim();
                let mut base = String::new();
                for (i, ch) in raw.chars().enumerate() {
                    if ch.is_ascii_alphanumeric() || ch == '_' {
                        if i == 0 && ch.is_ascii_digit() {
                            base.push('_');
                        }
                        base.push(ch);
                    } else {
                        base.push('_');
                    }
                }
                if base.is_empty() {
                    base.push('_');
                }
                if base.len() > max_len {
                    base.truncate(max_len);
                }
                let exists = |cand: &str, ds: Option<&Dataset>| -> bool {
                    ds.is_some_and(|d| d.variables.iter().any(|v| v.name == cand))
                        || self.scalars.contains_key(cand)
                        || self.matrices.contains_key(cand)
                };
                let ds_ref = self.dataset.as_ref();
                if !exists(&base, ds_ref) {
                    return Ok(base);
                }
                let mut suffix = 1usize;
                loop {
                    let sfx = suffix.to_string();
                    let keep = max_len.saturating_sub(sfx.len());
                    let mut cand = base[..base.len().min(keep)].to_string();
                    cand.push_str(&sfx);
                    if !exists(&cand, ds_ref) {
                        return Ok(cand);
                    }
                    suffix += 1;
                }
            }
            "constraint" => {
                let arg = rest.trim();
                if arg.eq_ignore_ascii_case("dir") {
                    let mut ids: Vec<usize> = self.constraints.keys().copied().collect();
                    ids.sort_unstable();
                    ids.reverse();
                    return Ok(ids
                        .into_iter()
                        .map(|i| i.to_string())
                        .collect::<Vec<_>>()
                        .join(" "));
                }
                match arg.parse::<i64>() {
                    Ok(n) if n >= 0 => Ok(self
                        .constraints
                        .get(&(n as usize))
                        .cloned()
                        .unwrap_or_default()),
                    _ => Err(rc_err(198, format!("invalid constraint reference: {arg}"))),
                }
            }
            "sysdir" => {
                let arg = rest.trim();
                let sep = std::path::MAIN_SEPARATOR;
                let base = match arg.to_ascii_uppercase().as_str() {
                    "" | "STATA" | "BASE" | "SITE" | "PLUS" | "PERSONAL" | "OLDPLACE" => {
                        self.cwd.display().to_string()
                    }
                    _ => arg.to_string(),
                };
                if base.ends_with('/') || base.ends_with('\\') {
                    Ok(base)
                } else {
                    Ok(format!("{base}{sep}"))
                }
            }
            "adosubdir" => {
                let fname = strip_quotes(rest.trim());
                let ch = fname.chars().next().unwrap_or('_');
                if ch.is_ascii_alphanumeric() {
                    Ok(ch.to_ascii_lowercase().to_string())
                } else {
                    Ok("_".to_string())
                }
            }
            "all" => {
                let toks = split_quoted_tokens(rest.trim());
                if toks.is_empty() {
                    return Ok(String::new());
                }
                let kind = toks[0].to_ascii_lowercase();
                let (mut pat_idx, filter) = (1usize, "all");
                let mut kind_eff = kind.as_str();
                if (kind == "numeric" || kind == "string")
                    && toks
                        .get(1)
                        .is_some_and(|t| t.to_ascii_lowercase().starts_with("scalar"))
                {
                    kind_eff = "scalars";
                    pat_idx = 2;
                    let _ = filter;
                }
                let num_only = kind == "numeric";
                let str_only = kind == "string";
                let pattern = toks.get(pat_idx).map(String::as_str).unwrap_or("*");
                let mut out: Vec<String> = match kind_eff {
                    "globals" | "global" | "glo" => self
                        .globals
                        .keys()
                        .filter(|k| wildcard_match(pattern, k))
                        .cloned()
                        .collect(),
                    "scalars" | "scalar" | "sca" => self
                        .scalars
                        .iter()
                        .filter(|(k, v)| {
                            wildcard_match(pattern, k)
                                && (!num_only || !matches!(v, Cell::String(_)))
                                && (!str_only || matches!(v, Cell::String(_)))
                        })
                        .map(|(k, _)| k.clone())
                        .collect(),
                    "matrices" | "matrix" | "mat" => self
                        .matrices
                        .keys()
                        .filter(|k| wildcard_match(pattern, k))
                        .cloned()
                        .collect(),
                    _ => Vec::new(),
                };
                out.sort();
                Ok(out.join(" "))
            }
            "properties" => {
                let cmd = rest.trim().to_ascii_lowercase();
                let props = match cmd.as_str() {
                    "regress" | "reg" | "regr" | "regre" | "regres" | "logit" | "logistic"
                    | "probit" | "poisson" | "nbreg" | "ologit" | "oprobit" | "mlogit"
                    | "tobit" | "glm" | "stcox" | "streg" | "mean" | "total" | "proportion"
                    | "prop" | "ratio" | "ivregress" | "xtreg" => "b V svyb svyj svyr",
                    "mixed" | "xtmixed" | "meglm" | "melogit" | "meprobit" | "mepoisson" => {
                        "b V svyb svyj svyr"
                    }
                    _ => "",
                };
                Ok(props.to_string())
            }
            "rownumb" | "colnumb" | "roweqnumb" | "coleqnumb" => {
                let toks = split_quoted_tokens(rest.trim());
                if toks.len() < 2 {
                    return Ok(".".to_string());
                }
                let Some(mat) = resolve_matrix(
                    &toks[0],
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) else {
                    return Ok(".".to_string());
                };
                let target = toks[1..].join(" ");
                let pos = match func.to_ascii_lowercase().as_str() {
                    "rownumb" => mat
                        .row_fullnames()
                        .iter()
                        .position(|n| n == &target)
                        .or_else(|| mat.row_names.iter().position(|n| n == &target)),
                    "colnumb" => mat
                        .col_fullnames()
                        .iter()
                        .position(|n| n == &target)
                        .or_else(|| mat.col_names.iter().position(|n| n == &target)),
                    "roweqnumb" => mat.row_eqs.iter().position(|n| n == &target),
                    _ => mat.col_eqs.iter().position(|n| n == &target),
                };
                Ok(pos.map(|i| (i + 1).to_string()).unwrap_or_else(|| ".".to_string()))
            }
            "tsnorm" => {
                let (main, opts) = split_comma(rest.trim());
                let is_varname = split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("varname") || o.eq_ignore_ascii_case("var"));
                let raw = main.trim();
                let (op_raw, var_tail) = if is_varname {
                    match raw.rsplit_once('.') {
                        Some((o, v)) => (o, Some(v)),
                        None => return Ok(raw.to_string()),
                    }
                } else {
                    (raw, None)
                };
                let mut l_cnt: i64 = 0;
                let mut d_cnt: usize = 0;
                let mut s_lags: Vec<usize> = Vec::new();
                let bytes = op_raw.as_bytes();
                let mut i = 0usize;
                while i < bytes.len() {
                    let ch = bytes[i] as char;
                    if ch == '.' {
                        i += 1;
                        continue;
                    }
                    let op = ch.to_ascii_uppercase();
                    i += 1;
                    let start = i;
                    while i < bytes.len() && bytes[i].is_ascii_digit() {
                        i += 1;
                    }
                    let n: i64 = if i > start {
                        op_raw[start..i].parse().unwrap_or(1)
                    } else {
                        1
                    };
                    match op {
                        'L' => l_cnt += n,
                        'F' => l_cnt -= n,
                        'D' => d_cnt += n.max(0) as usize,
                        'S' => {
                            let lag = n.max(0) as usize;
                            if lag == 1 {
                                d_cnt += 1;
                            } else if lag > 1 {
                                s_lags.push(lag);
                            }
                        }
                        _ => return Ok(raw.to_string()),
                    }
                }
                let mut out = String::new();
                if l_cnt > 0 {
                    out.push('L');
                    if l_cnt > 1 {
                        out.push_str(&l_cnt.to_string());
                    }
                } else if l_cnt < 0 {
                    out.push('F');
                    if -l_cnt > 1 {
                        out.push_str(&(-l_cnt).to_string());
                    }
                }
                if d_cnt > 0 {
                    out.push('D');
                    if d_cnt > 1 {
                        out.push_str(&d_cnt.to_string());
                    }
                }
                for lag in s_lags {
                    out.push('S');
                    out.push_str(&lag.to_string());
                }
                if let Some(vt) = var_tail {
                    if out.is_empty() {
                        Ok(vt.to_string())
                    } else {
                        Ok(format!("{out}.{vt}"))
                    }
                } else {
                    Ok(out)
                }
            }
            "isalias" => Ok("0".to_string()),
            "aliasframe" | "aliaslinkname" | "aliasvarname" => Ok(String::new()),
            other => Err(format!("extended macro function '{other}' is not implemented")),
        }
    }

    pub(super) fn eval_macro_list_fn(&self, rest: &str) -> Result<String, String> {
        let join_list = |items: &[String]| -> String {
            items
                .iter()
                .map(|item| {
                    if item.contains('"') {
                        format!("`\"{item}\"'")
                    } else if item.is_empty() || item.chars().any(char::is_whitespace) {
                        format!("\"{item}\"")
                    } else {
                        item.clone()
                    }
                })
                .collect::<Vec<_>>()
                .join(" ")
        };
        let lookup_list = |name: &str| -> Vec<String> {
            let trimmed = name.trim();
            if let Some(g) = trimmed.strip_prefix("global(").and_then(|s| s.strip_suffix(')')) {
                self.globals
                    .get(g.trim())
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default()
            } else if let Some(l) = trimmed.strip_prefix("local(").and_then(|s| s.strip_suffix(')')) {
                self.locals
                    .get(l.trim())
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default()
            } else {
                self.locals
                    .get(trimmed)
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default()
            }
        };
        let lookup_scoped = |tokens: &[String], idx: usize| -> Vec<String> {
            let Some(tok) = tokens.get(idx) else {
                return Vec::new();
            };
            if tok.eq_ignore_ascii_case("global") {
                return tokens
                    .get(idx + 1)
                    .and_then(|n| self.globals.get(n.trim()))
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default();
            }
            if tok.eq_ignore_ascii_case("local") {
                return tokens
                    .get(idx + 1)
                    .and_then(|n| self.locals.get(n.trim()))
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default();
            }
            lookup_list(tok)
        };
        let tokens = split_quoted_tokens(rest);
        if tokens.is_empty() {
            return Ok(String::new());
        }
        match tokens[0].to_ascii_lowercase().as_str() {
            "sizeof" => Ok(lookup_scoped(&tokens, 1).len().to_string()),
            "uniq" => {
                let mut seen = Vec::new();
                for item in lookup_scoped(&tokens, 1) {
                    if !seen.contains(&item) {
                        seen.push(item);
                    }
                }
                Ok(join_list(&seen))
            }
            "retok" | "retokenize" | "clean" => Ok(join_list(&lookup_scoped(&tokens, 1))),
            "dups" => {
                let mut seen = Vec::new();
                let mut dupes = Vec::new();
                for item in lookup_scoped(&tokens, 1) {
                    if seen.contains(&item) {
                        dupes.push(item);
                    } else {
                        seen.push(item);
                    }
                }
                Ok(join_list(&dupes))
            }
            "sort" => {
                let mut items = lookup_scoped(&tokens, 1);
                items.sort();
                Ok(join_list(&items))
            }
            "posof" => {
                // posof "elem" in [local|global] macname
                if tokens.len() >= 4 && tokens[2].eq_ignore_ascii_case("in") {
                    let needle = &tokens[1];
                    let haystack = lookup_scoped(&tokens, 3);
                    let pos = haystack
                        .iter()
                        .position(|x| x == needle)
                        .map(|i| i + 1)
                        .unwrap_or(0);
                    Ok(pos.to_string())
                } else {
                    Err(format!("invalid list posof syntax: {rest}"))
                }
            }
            _ => {
                // Strip optional `local`/`global` scope keywords before macro names in `: list`.
                let mut cleaned: Vec<(bool, String)> = Vec::with_capacity(tokens.len());
                let mut i = 0;
                while i < tokens.len() {
                    if tokens[i].eq_ignore_ascii_case("global") && i + 1 < tokens.len() {
                        cleaned.push((true, tokens[i + 1].clone()));
                        i += 2;
                        continue;
                    }
                    if tokens[i].eq_ignore_ascii_case("local") && i + 1 < tokens.len() {
                        cleaned.push((false, tokens[i + 1].clone()));
                        i += 2;
                        continue;
                    }
                    cleaned.push((false, tokens[i].clone()));
                    i += 1;
                }
                if cleaned.len() == 3 {
                    let get_list = |&(is_g, ref name): &(bool, String)| -> Vec<String> {
                        if is_g {
                            self.globals
                                .get(name.trim())
                                .map(|v| split_quoted_tokens(v))
                                .unwrap_or_default()
                        } else {
                            lookup_list(name)
                        }
                    };
                    let lhs = get_list(&cleaned[0]);
                    let op = cleaned[1].1.to_ascii_lowercase();
                    let rhs = get_list(&cleaned[2]);
                    match op.as_str() {
                        "&" => {
                            let res: Vec<String> = lhs
                                .into_iter()
                                .filter(|item| rhs.contains(item))
                                .collect();
                            Ok(join_list(&res))
                        }
                        "-" => {
                            let res: Vec<String> = lhs
                                .into_iter()
                                .filter(|item| !rhs.contains(item))
                                .collect();
                            Ok(join_list(&res))
                        }
                        "|" => {
                            let mut res = lhs;
                            for item in rhs {
                                if !res.contains(&item) {
                                    res.push(item);
                                }
                            }
                            Ok(join_list(&res))
                        }
                        "in" => {
                            let all_in = lhs.iter().all(|item| rhs.contains(item));
                            Ok(if all_in { "1" } else { "0" }.to_string())
                        }
                        "==" => {
                            let mut a = lhs;
                            let mut b = rhs;
                            a.sort();
                            b.sort();
                            Ok(if a == b { "1" } else { "0" }.to_string())
                        }
                        "===" => Ok(if lhs == rhs { "1" } else { "0" }.to_string()),
                        _ => Err(format!("unsupported list operator '{op}' in: {rest}")),
                    }
                } else {
                    Err(format!("unsupported macro list expression: {rest}"))
                }
            }
        }
    }

    pub(super) fn exec_underscore_return(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        let name = after.trim().to_string();
        match sub.to_ascii_lowercase().as_str() {
            "hold" => {
                self.held_returns.insert(name, self.r_results.clone());
                Ok(())
            }
            "restore" => {
                if let Some(saved) = self.held_returns.remove(&name) {
                    self.r_results = saved;
                }
                Ok(())
            }
            "drop" => {
                self.held_returns.remove(&name);
                Ok(())
            }
            other => Err(subcommand_err("_return", other)),
        }
    }

    pub(super) fn exec_on_colon_parse(&mut self, rest: &str) -> Result<(), String> {
        let mut in_quotes = false;
        let mut paren_depth = 0usize;
        let mut found = None;
        for (idx, ch) in rest.char_indices() {
            match ch {
                '"' => in_quotes = !in_quotes,
                '(' if !in_quotes => paren_depth += 1,
                ')' if !in_quotes => paren_depth = paren_depth.saturating_sub(1),
                ':' if !in_quotes && paren_depth == 0 => {
                    found = Some(idx);
                    break;
                }
                _ => {}
            }
        }
        let Some(pos) = found else {
            return Err("colon not found".to_string());
        };
        let before = rest[..pos].trim().to_string();
        let after = rest[pos + 1..].trim().to_string();
        self.s_results.insert("before".to_string(), Cell::String(before));
        self.s_results.insert("after".to_string(), Cell::String(after));
        Ok(())
    }

    pub(super) fn exec_underscore_parse(&mut self, rest: &str) -> Result<(), String> {
        let (raw_sub, raw_after) = split_word(rest.trim());
        let (sub, after_owned);
        let after = if let Some(s) = raw_sub.strip_suffix(',') {
            sub = s;
            after_owned = format!(", {raw_after}");
            after_owned.as_str()
        } else {
            sub = raw_sub;
            raw_after
        };
        match sub.to_ascii_lowercase().as_str() {
            "comma" => {
                let Some(colon) = after.find(':') else {
                    return Err(format!("_parse comma requires ':': {rest}"));
                };
                let lhs_names: Vec<&str> = after[..colon].split_whitespace().collect();
                if lhs_names.len() < 2 {
                    return Err("_parse comma requires two target macro names".to_string());
                }
                let src_name = after[colon + 1..].trim();
                let src = self.locals.get(src_name).cloned().unwrap_or_default();
                let (before, after_comma) = split_comma(&src);
                self.locals
                    .insert(lhs_names[0].to_string(), before.trim().to_string());
                let rhs = if after_comma.is_empty() && !src.contains(',') {
                    String::new()
                } else {
                    format!(", {after_comma}")
                };
                self.locals.insert(lhs_names[1].to_string(), rhs);
                Ok(())
            }
            "expand" | "exp" | "expa" | "expan" => {
                // Stata [P] _parse expand lcstub lgstub : macro [, gweight common(...)]
                let (spec, opt_str) = split_comma(after.trim());
                let (lhs, rhs) = spec
                    .split_once(':')
                    .ok_or_else(|| rc_err(198, "_parse expand requires 'lcstub lgstub : macro'"))?;
                let lhs_names: Vec<&str> = lhs.split_whitespace().collect();
                if lhs_names.len() < 2 {
                    return Err(rc_err(198, "_parse expand requires two stub names"));
                }
                let lc = lhs_names[0];
                let lg = lhs_names[1];
                let src_macro = rhs.trim();
                let raw_cmd = self.locals.get(src_macro).cloned().unwrap_or_default();
                let _ = opt_str;
                let (main_cmd, cmd_opts) = split_comma(&raw_cmd);
                let (body_no_q, quals) = split_qualifiers(main_cmd.trim())?;
                // Split equations on top-level `||`.
                let mut eqs: Vec<String> = Vec::new();
                let mut cur = String::new();
                let mut pdepth = 0usize;
                let bytes = body_no_q.as_bytes();
                let mut i = 0usize;
                while i < bytes.len() {
                    let ch = bytes[i] as char;
                    if ch == '(' {
                        pdepth += 1;
                    } else if ch == ')' && pdepth > 0 {
                        pdepth -= 1;
                    }
                    if pdepth == 0 && i + 1 < bytes.len() && bytes[i] == b'|' && bytes[i + 1] == b'|' {
                        let s = cur.trim().to_string();
                        if !s.is_empty() {
                            eqs.push(s);
                        }
                        cur.clear();
                        i += 2;
                        continue;
                    }
                    cur.push(ch);
                    i += 1;
                }
                let tail = cur.trim().to_string();
                if !tail.is_empty() || eqs.is_empty() {
                    eqs.push(tail);
                }
                // Extract trailing `[wt=exp]` if present on the first/last equation.
                let mut wt_str = String::new();
                if let Some(first_eq) = eqs.first_mut() {
                    if let (Some(lb), Some(rb)) = (first_eq.rfind('['), first_eq.rfind(']')) {
                        if rb > lb && first_eq[lb + 1..rb].contains('=') {
                            wt_str = first_eq[lb..=rb].trim().to_string();
                            let before_w = first_eq[..lb].trim().to_string();
                            let after_w = first_eq[rb + 1..].trim().to_string();
                            *first_eq = if after_w.is_empty() {
                                before_w
                            } else {
                                format!("{before_w} {after_w}")
                            };
                        }
                    }
                }
                let n_eq = eqs.len();
                self.locals.insert(format!("{lc}_n"), n_eq.to_string());
                for (idx, eq) in eqs.into_iter().enumerate() {
                    self.locals.insert(format!("{lc}_{}", idx + 1), eq);
                }
                self.locals.insert(format!("{lg}_op"), cmd_opts.trim().to_string());
                self.locals.insert(
                    format!("{lg}_if"),
                    quals
                        .condition
                        .as_deref()
                        .map(|s| format!("if {s}"))
                        .unwrap_or_default(),
                );
                self.locals.insert(
                    format!("{lg}_in"),
                    quals
                        .in_range
                        .as_deref()
                        .map(|s| format!("in {s}"))
                        .unwrap_or_default(),
                );
                self.locals.insert(format!("{lg}_wt"), wt_str);
                Ok(())
            }
            other => Err(subcommand_err("_parse", other)),
        }
    }

    /// `[P] _prefix_explist`: parses an `exp_list` into `s(k_eexp)`, `s(k_exp)`, `s(exp#)`, `s(eexp#)`.
    pub(super) fn exec_prefix_explist(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let edefault = split_option_tokens(opts)
            .iter()
            .any(|t| t.eq_ignore_ascii_case("edefault"));
        let trimmed = main.trim();
        self.s_results.clear();
        if trimmed.is_empty() {
            if edefault {
                self.s_results.insert("k_eexp".to_string(), Cell::String("1".to_string()));
                self.s_results.insert("k_exp".to_string(), Cell::String("0".to_string()));
                self.s_results.insert("eexp1".to_string(), Cell::String("_b".to_string()));
                self.s_results.insert("eexplist".to_string(), Cell::String("_b".to_string()));
                self.s_results.insert("explist".to_string(), Cell::String(String::new()));
                return Ok(());
            }
            return Err(rc_err(100, "exp_list required"));
        }
        // Extract parenthesized or whitespace-separated expressions.
        let mut exps: Vec<String> = Vec::new();
        let mut cur = String::new();
        let mut pdepth = 0usize;
        for ch in trimmed.chars() {
            if ch == '(' {
                pdepth += 1;
                cur.push(ch);
            } else if ch == ')' && pdepth > 0 {
                pdepth -= 1;
                cur.push(ch);
                if pdepth == 0 {
                    let s = cur.trim().to_string();
                    if !s.is_empty() {
                        exps.push(s);
                    }
                    cur.clear();
                }
            } else if pdepth == 0 && ch.is_whitespace() {
                let s = cur.trim().to_string();
                if !s.is_empty() {
                    exps.push(s);
                }
                cur.clear();
            } else {
                cur.push(ch);
            }
        }
        let tail = cur.trim().to_string();
        if !tail.is_empty() {
            exps.push(tail);
        }
        let mut k_exp = 0usize;
        let mut k_eexp = 0usize;
        let mut explist = Vec::new();
        let mut eexplist = Vec::new();
        for expr in exps {
            let unp = expr
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix(')'))
                .map(str::trim)
                .unwrap_or(expr.as_str());
            if unp == "_b" || unp == "_se" {
                k_eexp += 1;
                self.s_results
                    .insert(format!("eexp{k_eexp}"), Cell::String(unp.to_string()));
                eexplist.push(unp.to_string());
            } else {
                k_exp += 1;
                self.s_results
                    .insert(format!("exp{k_exp}"), Cell::String(unp.to_string()));
                explist.push(format!("({unp})"));
            }
        }
        self.s_results
            .insert("k_eexp".to_string(), Cell::String(k_eexp.to_string()));
        self.s_results
            .insert("k_exp".to_string(), Cell::String(k_exp.to_string()));
        self.s_results
            .insert("explist".to_string(), Cell::String(explist.join(" ")));
        self.s_results
            .insert("eexplist".to_string(), Cell::String(eexplist.join(" ")));
        Ok(())
    }

    /// `[P] _prefix_expand`: expands `eexp(_b)` and explicit expressions against `e(b)` into `s()`.
    pub(super) fn exec_prefix_expand(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let (_matname, exprs_raw) = split_word(main.trim());
        let mut eexp_raw = String::new();
        for tok in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&tok, &["eexp"]) {
                eexp_raw = inner;
            }
        }
        self.s_results.clear();
        let mut k_eexp = 0usize;
        let mut k_exp = 0usize;
        let mut ecolna = Vec::new();
        let mut ecoleq = Vec::new();
        if !eexp_raw.trim().is_empty() {
            if let Some(eb) = resolve_matrix(
                "e(b)",
                &self.matrices,
                &self.r_matrices,
                &self.e_matrices,
                self.last_regression.as_ref(),
            ) {
                for (j, cname) in eb.col_names.iter().enumerate() {
                    let eq = eb.col_eqs.get(j).map(String::as_str).filter(|s| !s.is_empty()).unwrap_or("_");
                    k_eexp += 1;
                    let b_ref = if eq == "_" {
                        format!("_b[{cname}]")
                    } else {
                        format!("_b[{eq}:{cname}]")
                    };
                    self.s_results
                        .insert(format!("exp{k_eexp}"), Cell::String(b_ref));
                    ecolna.push(cname.clone());
                    ecoleq.push(eq.to_string());
                }
            }
        }
        // Append any explicit parenthesized expressions.
        let mut cur = String::new();
        let mut pdepth = 0usize;
        for ch in exprs_raw.trim().chars() {
            if ch == '(' {
                pdepth += 1;
                cur.push(ch);
            } else if ch == ')' && pdepth > 0 {
                pdepth -= 1;
                cur.push(ch);
                if pdepth == 0 {
                    let s = cur.trim();
                    let unp = s.strip_prefix('(').and_then(|x| x.strip_suffix(')')).unwrap_or(s).trim();
                    if !unp.is_empty() {
                        k_exp += 1;
                        let idx = k_eexp + k_exp;
                        self.s_results.insert(format!("exp{idx}"), Cell::String(unp.to_string()));
                    }
                    cur.clear();
                }
            } else if pdepth == 0 && ch.is_whitespace() {
                cur.clear();
            } else {
                cur.push(ch);
            }
        }
        self.s_results
            .insert("k_eexp".to_string(), Cell::String(k_eexp.to_string()));
        self.s_results
            .insert("k_exp".to_string(), Cell::String(k_exp.to_string()));
        if !ecolna.is_empty() {
            self.s_results
                .insert("ecolna".to_string(), Cell::String(ecolna.join(" ")));
            self.s_results
                .insert("ecoleq".to_string(), Cell::String(ecoleq.join(" ")));
        }
        Ok(())
    }

    /// `[P] _prefix_clear`: clears stored `e()`, `r()`, and/or `s()` results.
    pub(super) fn exec_prefix_clear(&mut self, rest: &str) -> Result<(), String> {
        let (_main, opts) = split_comma(rest.trim());
        let toks = split_option_tokens(opts);
        let clear_all = toks.is_empty();
        let clear_e = clear_all || toks.iter().any(|t| t.eq_ignore_ascii_case("e") || t.eq_ignore_ascii_case("eclass"));
        let clear_r = clear_all || toks.iter().any(|t| t.eq_ignore_ascii_case("r") || t.eq_ignore_ascii_case("rclass"));
        let clear_s = clear_all || toks.iter().any(|t| t.eq_ignore_ascii_case("s") || t.eq_ignore_ascii_case("sclass"));
        if clear_e {
            self.last_regression = None;
            self.last_lasso = None;
            self.last_erm = None;
            self.e_results.clear();
            self.e_matrices.clear();
            self.b_coefs = None;
            self.se_coefs = None;
        }
        if clear_r {
            self.r_results.clear();
            self.r_matrices.clear();
        }
        if clear_s {
            self.s_results.clear();
        }
        Ok(())
    }

    /// `[P] _prefix_command`: parses `<caller> [, prefix_opts] : <cmd> [args] [if] [in] [wt] [, opts]`
    /// into `s()` results (`cmdname`, `anything`, `if`, `in`, `wtype`, `wexp`, `options`, `level`, `eform`, `efopt`).
    pub(super) fn exec_prefix_command(&mut self, rest: &str) -> Result<(), String> {
        let (before, after) = rest
            .split_once(':')
            .ok_or_else(|| rc_err(198, "_prefix_command requires ':'"))?;
        let (_caller, prefix_opts) = split_comma(before.trim());
        let mut level: Option<String> = None;
        for opt in split_option_tokens(prefix_opts) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = Some(inner.trim().to_string());
            }
        }
        let (main_cmd, cmd_opts) = split_comma(after.trim());
        let (body_no_q, quals) = split_qualifiers(main_cmd.trim())?;
        let (cmdname, cmd_args) = split_word(body_no_q.trim());
        let mut eform = String::new();
        for opt in split_option_tokens(cmd_opts) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "or" | "hr" | "shr" | "irr" | "rrr" | "eform") {
                eform = low;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = Some(inner.trim().to_string());
            }
        }
        self.s_results.clear();
        self.s_results
            .insert("cmdname".to_string(), Cell::String(cmdname.to_string()));
        self.s_results
            .insert("anything".to_string(), Cell::String(cmd_args.trim().to_string()));
        self.s_results
            .insert("command".to_string(), Cell::String(after.trim().to_string()));
        self.s_results.insert(
            "if".to_string(),
            Cell::String(
                quals
                    .condition
                    .as_deref()
                    .map(|s| format!("if {s}"))
                    .unwrap_or_default(),
            ),
        );
        self.s_results.insert(
            "in".to_string(),
            Cell::String(
                quals
                    .in_range
                    .as_deref()
                    .map(|s| format!("in {s}"))
                    .unwrap_or_default(),
            ),
        );
        self.s_results
            .insert("options".to_string(), Cell::String(cmd_opts.trim().to_string()));
        if !eform.is_empty() {
            self.s_results
                .insert("eform".to_string(), Cell::String(eform.clone()));
            self.s_results.insert("efopt".to_string(), Cell::String(eform));
        }
        if let Some(lv) = level {
            self.s_results.insert("level".to_string(), Cell::String(lv));
        }
        Ok(())
    }

    pub(super) fn exec_c_local(&mut self, rest: &str) -> Result<(), String> {
        let (raw_name, value) = split_word(rest);
        if raw_name.is_empty() {
            return Err("c_local requires a macro name".to_string());
        }
        let (name, colon_attached, eq_attached) = if let Some(s) = raw_name.strip_suffix(':') {
            (s, true, false)
        } else if let Some(s) = raw_name.strip_suffix('=') {
            (s, false, true)
        } else {
            (raw_name, false, false)
        };
        let value = value.trim();
        let val = if colon_attached {
            self.eval_extended_macro_fn(value)?
        } else if eq_attached {
            let env = self.scalar_env();
            match evaluate(value, &env)? {
                Cell::Number(number) => format_stata_number(number),
                Cell::String(text) => text,
                Cell::Missing => ".".to_string(),
                Cell::ExtendedMissing(v) => v.to_string(),
            }
        } else if let Some(after_eq) = value.strip_prefix('=') {
            let env = self.scalar_env();
            match evaluate(after_eq.trim(), &env)? {
                Cell::Number(number) => format_stata_number(number),
                Cell::String(text) => text,
                Cell::Missing => ".".to_string(),
                Cell::ExtendedMissing(v) => v.to_string(),
            }
        } else if let Some(after_colon) = value.strip_prefix(':') {
            self.eval_extended_macro_fn(after_colon.trim())?
        } else {
            strip_quotes(value).to_string()
        };
        if let Some(caller) = self.caller_locals_stack.last_mut() {
            caller.insert(name.to_string(), val);
        }
        Ok(())
    }

    pub(super) fn exec_gettoken(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let Some(colon) = main.find(':') else {
            return Err(format!("gettoken requires ':': {rest}"));
        };
        let lhs_part = main[..colon].trim();
        let src_name = main[colon + 1..].trim();
        let lhs_names: Vec<&str> = lhs_part.split_whitespace().collect();
        let Some(&tok_var) = lhs_names.first() else {
            return Err("gettoken requires at least one target macro name".to_string());
        };
        let rest_var = lhs_names.get(1).copied();
        let mut parse_chars: Option<String> = None;
        let mut qed_var: Option<String> = None;
        let mut match_var: Option<String> = None;
        let mut bind = false;
        let mut keep_quotes = false;
        for opt in split_option_tokens(options) {
            let lower = opt.to_ascii_lowercase();
            if lower == "bind" {
                bind = true;
            } else if lower == "quotes" || lower == "q" {
                keep_quotes = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["parse", "p"]) {
                parse_chars = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["qed"]) {
                qed_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["match"]) {
                match_var = Some(inner.trim().to_string());
            }
        }
        let src = self.locals.get(src_name).cloned().unwrap_or_default();
        let trimmed = src.trim_start();
        let mut was_quoted = false;
        let mut matched_paren = false;
        let preserve_rem = |rem: &str| -> String {
            if rem.trim().is_empty() {
                String::new()
            } else {
                rem.to_string()
            }
        };
        let (first_tok, remainder) = if trimmed.is_empty() {
            (String::new(), String::new())
        } else if let Some(after_cq) = trimmed.strip_prefix("`\"") {
            was_quoted = true;
            let bytes = trimmed.as_bytes();
            if let Some(end) = skip_compound_quote(bytes, 0) {
                let tok = if keep_quotes {
                    trimmed[..end].to_string()
                } else {
                    trimmed[2..end - 2].to_string()
                };
                (tok, preserve_rem(&trimmed[end..]))
            } else {
                (after_cq.to_string(), String::new())
            }
        } else if let Some(after_q) = trimmed.strip_prefix('"') {
            was_quoted = true;
            if let Some(close) = after_q.find('"') {
                let tok = if keep_quotes {
                    trimmed[..close + 2].to_string()
                } else {
                    after_q[..close].to_string()
                };
                (tok, preserve_rem(&after_q[close + 1..]))
            } else {
                (after_q.to_string(), String::new())
            }
        } else if match_var.is_some() && trimmed.starts_with('(') {
            let bytes = trimmed.as_bytes();
            if let Some(end) = skip_balanced_delims(bytes, 0, b'(', b')') {
                matched_paren = true;
                (trimmed[1..end - 1].to_string(), preserve_rem(&trimmed[end..]))
            } else {
                let (w, r) = split_word(trimmed);
                let after = &trimmed[w.len()..];
                let _ = r;
                (w.to_string(), preserve_rem(after))
            }
        } else if let Some(ref pchars) = parse_chars {
            let mut end = 0usize;
            for (idx, ch) in trimmed.char_indices() {
                if pchars.contains(ch) {
                    if idx == 0 {
                        let next_ch = trimmed[ch.len_utf8()..].chars().next();
                        if matches!(ch, '>' | '<' | '=' | '!' | '~')
                            && next_ch == Some('=')
                            && pchars.contains('=')
                        {
                            end = ch.len_utf8() + 1;
                        } else {
                            end = ch.len_utf8();
                        }
                    } else {
                        end = idx;
                    }
                    break;
                }
                end = idx + ch.len_utf8();
            }
            (trimmed[..end].to_string(), preserve_rem(&trimmed[end..]))
        } else if bind {
            let bytes = trimmed.as_bytes();
            let mut i = 0usize;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                if bytes[i] == b'(' {
                    if let Some(end) = skip_balanced_delims(bytes, i, b'(', b')') {
                        i = end;
                        continue;
                    }
                }
                i += 1;
            }
            (trimmed[..i].to_string(), preserve_rem(&trimmed[i..]))
        } else {
            let (w, _r) = split_word(trimmed);
            let after = &trimmed[w.len()..];
            (w.to_string(), preserve_rem(after))
        };
        self.locals.insert(tok_var.to_string(), first_tok);
        if let Some(rv) = rest_var {
            self.locals.insert(rv.to_string(), remainder);
        }
        if let Some(qv) = qed_var {
            self.locals
                .insert(qv, if was_quoted { "1" } else { "0" }.to_string());
        }
        if let Some(mv) = match_var {
            self.locals
                .insert(mv, if matched_paren { "(" } else { "" }.to_string());
        }
        Ok(())
    }

    pub(super) fn exec_stata5_parse(&mut self, rest: &str) -> Result<(), String> {
        let normalized = rest.replace("parse (", "parse(");
        let (main_part, opts) = split_comma(&normalized);
        let mt = main_part.trim();
        let main_is_quoted = (mt.starts_with('"') && mt.ends_with('"') && mt.len() >= 2)
            || (mt.starts_with("`\"") && mt.ends_with("\"'") && mt.len() >= 4);
        let has_parse_opt = split_option_tokens(opts).iter().any(|o| {
            let l = o.to_ascii_lowercase();
            l.starts_with("parse(") || (main_is_quoted && l.starts_with("p("))
        });
        if has_parse_opt {
            return self.exec_tokenize(&normalized);
        }

        let varlist_spec = self.locals.get("varlist").cloned();
        let if_spec = self.locals.get("if").cloned();
        let in_spec = self.locals.get("in").cloned();
        let weight_spec = self.locals.get("weight").cloned();
        let exp_spec = self.locals.get("exp").cloned();
        let using_spec = self.locals.get("using").cloned();
        let options_spec = self.locals.get("options").cloned();

        let is_vl_grammar = varlist_spec.as_deref().is_some_and(|s| {
            let low = s.to_ascii_lowercase();
            low.split_whitespace().any(|w| {
                matches!(w, "req" | "required" | "opt" | "optional" | "ex" | "existing" | "new")
                    || w.starts_with("min(")
                    || w.starts_with("max(")
            })
        });
        let syntax_already_ran = varlist_spec
            .as_deref()
            .is_some_and(|s| !s.trim().is_empty() && !is_vl_grammar)
            || exp_spec.as_deref().is_some_and(|e| e.trim_start().starts_with('='))
            || if_spec.as_deref().is_some_and(|s| {
                let l = s.trim_start().to_ascii_lowercase();
                l.starts_with("if ") || l.starts_with("if(")
            })
            || in_spec.as_deref().is_some_and(|s| {
                s.trim_start().to_ascii_lowercase().starts_with("in ")
            });
        if syntax_already_ran {
            return self.exec_tokenize(&normalized);
        }

        let is_if_grammar = if_spec
            .as_deref()
            .is_some_and(|s| matches!(s.trim().to_ascii_lowercase().as_str(), "req" | "opt"));
        let is_in_grammar = in_spec
            .as_deref()
            .is_some_and(|s| matches!(s.trim().to_ascii_lowercase().as_str(), "req" | "opt"));
        let is_exp_grammar = exp_spec
            .as_deref()
            .is_some_and(|s| matches!(s.trim().to_ascii_lowercase().as_str(), "req" | "opt"));
        let is_using_grammar = using_spec
            .as_deref()
            .is_some_and(|s| matches!(s.trim().to_ascii_lowercase().as_str(), "req" | "opt"));
        let is_weight_grammar = weight_spec.as_deref().is_some_and(|s| {
            let low = s.to_ascii_lowercase();
            low.split_whitespace()
                .any(|w| matches!(w, "fweight" | "aweight" | "pweight" | "iweight" | "fw" | "aw" | "pw" | "iw"))
        });
        let has_other_grammar = is_vl_grammar
            || is_if_grammar
            || is_in_grammar
            || is_exp_grammar
            || is_using_grammar
            || is_weight_grammar;
        let has_options_grammar = options_spec.as_deref().is_some_and(|s| {
            let t = s.trim();
            if t.is_empty() {
                return false;
            }
            if has_other_grammar {
                return true;
            }
            // Only treat a standalone `local options` as Stata 5 option grammar when it
            // looks like an option spec (contains uppercase abbrev chars, `*`, or a
            // Stata option-argument type keyword inside parens).
            let tl = t.to_ascii_lowercase();
            t.contains('*')
                || t.chars().any(|c| c.is_ascii_uppercase())
                || ["(string", "(real", "(integer", "(numlist", "(varname", "(varlist"]
                    .iter()
                    .any(|kw| tl.contains(kw))
        });

        if !(has_other_grammar || has_options_grammar) {
            return self.exec_tokenize(&normalized);
        }

        let mut parts: Vec<String> = Vec::new();
        if let Some(ref s) = varlist_spec.filter(|_| is_vl_grammar) {
            let low = s.to_ascii_lowercase();
            let toks: Vec<&str> = low.split_whitespace().collect();
            let is_opt = toks.iter().any(|w| matches!(*w, "opt" | "optional"));
            let is_new = toks.contains(&"new");
            let mut mods: Vec<String> = Vec::new();
            let mut i = 0usize;
            while i < toks.len() {
                if let Some(v) = toks[i].strip_prefix("min(").and_then(|t| t.strip_suffix(')')) {
                    mods.push(format!("min={v}"));
                } else if let Some(v) = toks[i].strip_prefix("max(").and_then(|t| t.strip_suffix(')')) {
                    mods.push(format!("max={v}"));
                } else if toks[i] == "numeric" || toks[i] == "num" {
                    mods.push("numeric".to_string());
                } else if toks[i] == "string" || toks[i] == "str" {
                    mods.push("string".to_string());
                } else if toks[i] == "default=none" || toks[i] == "none" {
                    mods.push("default=none".to_string());
                }
                i += 1;
            }
            let kw = if is_new { "newvarlist" } else { "varlist" };
            let spec = if mods.is_empty() {
                kw.to_string()
            } else {
                format!("{kw}({})", mods.join(" "))
            };
            if is_opt {
                parts.push(format!("[{spec}]"));
            } else {
                parts.push(spec);
            }
        }
        if let Some(ref s) = using_spec.filter(|_| is_using_grammar) {
            if s.trim().eq_ignore_ascii_case("req") {
                parts.push("using".to_string());
            } else {
                parts.push("[using]".to_string());
            }
        }
        if let Some(ref s) = exp_spec.filter(|_| is_exp_grammar) {
            if s.trim().eq_ignore_ascii_case("req") {
                parts.push("=exp".to_string());
            } else {
                parts.push("[=exp]".to_string());
            }
        }
        if let Some(ref s) = weight_spec.filter(|_| is_weight_grammar) {
            let wt: Vec<&str> = s
                .split_whitespace()
                .filter(|w| {
                    let l = w.to_ascii_lowercase();
                    matches!(
                        l.as_str(),
                        "fweight" | "aweight" | "pweight" | "iweight" | "fw" | "aw" | "pw" | "iw"
                    )
                })
                .collect();
            if !wt.is_empty() {
                parts.push(format!("[{}]", wt.join(" ")));
            }
        }
        if let Some(ref s) = if_spec.filter(|_| is_if_grammar) {
            if s.trim().eq_ignore_ascii_case("req") {
                parts.push("if".to_string());
            } else {
                parts.push("[if]".to_string());
            }
        }
        if let Some(ref s) = in_spec.filter(|_| is_in_grammar) {
            if s.trim().eq_ignore_ascii_case("req") {
                parts.push("in".to_string());
            } else {
                parts.push("[in]".to_string());
            }
        }
        let mut syntax_spec = parts.join(" ");
        if let Some(ref opts_s) = options_spec.filter(|_| has_options_grammar) {
            let opt_str = opts_s.trim();
            syntax_spec = if syntax_spec.is_empty() {
                format!("[, {opt_str}]")
            } else {
                format!("{syntax_spec} [, {opt_str}]")
            };
        }

        // Remove only the Stata 5 grammar locals that matched so non-grammar locals survive.
        if is_vl_grammar {
            self.locals.remove("varlist");
        }
        if is_if_grammar {
            self.locals.remove("if");
        }
        if is_in_grammar {
            self.locals.remove("in");
        }
        if is_weight_grammar {
            self.locals.remove("weight");
        }
        if is_exp_grammar {
            self.locals.remove("exp");
        }
        if is_using_grammar {
            self.locals.remove("using");
        }
        if has_options_grammar {
            self.locals.remove("options");
        }

        let input_args = strip_quotes(rest.trim()).to_string();
        let saved_zero = self.locals.insert("0".to_string(), input_args);
        let res = self.exec_syntax(&syntax_spec);
        match saved_zero {
            Some(prev) => {
                self.locals.insert("0".to_string(), prev);
            }
            None => {
                self.locals.remove("0");
            }
        }
        res
    }

    pub(super) fn exec_tokenize(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut parse_chars: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["parse", "p"]) {
                parse_chars = Some(strip_quotes(inner.trim()).to_string());
            }
        }
        let source = strip_quotes(main.trim()).to_string();
        let tokens: Vec<String> = if let Some(ref pchars) = parse_chars {
            tokenize_with_parse(&source, pchars)
        } else {
            split_quoted_tokens(&source)
        };
        // Clear previous numbered positional locals (1..).
        let old_num_keys: Vec<String> = self
            .locals
            .keys()
            .filter(|k| k.parse::<usize>().is_ok_and(|n| n >= 1))
            .cloned()
            .collect();
        for k in old_num_keys {
            self.locals.remove(&k);
        }
        for (i, tok) in tokens.into_iter().enumerate() {
            self.locals.insert((i + 1).to_string(), tok);
        }
        Ok(())
    }

    pub(super) fn exec_macro_cmd(&mut self, rest: &str) -> Result<(), String> {
        let (raw_sub, raw_after) = split_word(rest.trim());
        let (sub, after_owned);
        let after = if let Some(s) = raw_sub.strip_suffix(',') {
            sub = s;
            after_owned = format!(", {raw_after}");
            after_owned.as_str()
        } else {
            sub = raw_sub;
            raw_after
        };
        match sub.to_ascii_lowercase().as_str() {
            "shift" => {
                let n: usize = after.trim().parse().unwrap_or(1);
                let max_idx = self
                    .locals
                    .keys()
                    .filter_map(|k| k.parse::<usize>().ok())
                    .max()
                    .unwrap_or(0);
                for i in 1..=max_idx {
                    if let Some(val) = self.locals.get(&(i + n).to_string()).cloned() {
                        self.locals.insert(i.to_string(), val);
                    } else {
                        self.locals.remove(&i.to_string());
                    }
                }
                Ok(())
            }
            "drop" => {
                for name in split_names(after.trim()) {
                    if name == "_all" {
                        self.locals.clear();
                    } else if let Some(loc) = name.strip_prefix('_') {
                        self.locals.remove(loc);
                    } else {
                        self.globals.remove(&name);
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("macro", other)),
        }
    }

    pub(super) fn exec_file(&mut self, rest: &str) -> Result<(), String> {
        use std::io::{BufRead, BufReader, Seek, SeekFrom, Write};
        let (raw_sub, raw_after) = split_word(rest.trim());
        let (sub, after_owned);
        let after = if let Some(s) = raw_sub.strip_suffix(',') {
            sub = s;
            after_owned = format!(", {raw_after}");
            after_owned.as_str()
        } else {
            sub = raw_sub;
            raw_after
        };
        match sub.to_ascii_lowercase().as_str() {
            "open" => {
                let (main, options) = split_comma(after);
                let (handle, after_h) = split_word(main.trim());
                if handle.is_empty() {
                    return Err("file open requires a handle name".to_string());
                }
                let after_h = after_h.trim();
                let raw_path = if let Some(stripped) = strip_prefix_word(after_h, "using") {
                    strip_quotes(stripped.trim())
                } else {
                    strip_quotes(after_h)
                };
                let path = self.resolve_path(raw_path)?;
                let mut read = false;
                let mut write = false;
                let mut replace = false;
                let mut append = false;
                for opt in split_option_tokens(options) {
                    match opt.to_ascii_lowercase().as_str() {
                        "read" | "r" => read = true,
                        "write" | "w" => write = true,
                        "replace" => replace = true,
                        "append" => append = true,
                        "text" | "binary" | "all" => {}
                        _ => {}
                    }
                }
                if !read && !write {
                    read = true;
                }
                if write && !read && !replace && !append && path.exists() {
                    return Err(format!("file {} already exists", path.display()));
                }
                let mut opts = fs::OpenOptions::new();
                opts.read(read).write(write);
                if write {
                    opts.create(true);
                    if replace && !read && !append {
                        opts.truncate(true);
                    }
                    if append {
                        opts.append(true);
                    }
                }
                let file = opts
                    .open(&path)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
                self.open_files.insert(handle.to_string(), file);
                Ok(())
            }
            "close" => {
                let handle = after.trim();
                if handle == "_all" {
                    self.open_files.clear();
                } else {
                    self.open_files.remove(handle);
                }
                Ok(())
            }
            "read" => {
                let (handle, macname) = split_word(after.trim());
                let macname = macname.trim();
                let file = self
                    .open_files
                    .get_mut(handle)
                    .ok_or_else(|| format!("file handle '{handle}' is not open"))?;
                let pos = file
                    .stream_position()
                    .map_err(|err| format!("file read seek: {err}"))?;
                let mut reader = BufReader::new(&*file);
                let mut line = String::new();
                let bytes = reader
                    .read_line(&mut line)
                    .map_err(|err| format!("file read: {err}"))?;
                file.seek(SeekFrom::Start(pos + bytes as u64))
                    .map_err(|err| format!("file read seek: {err}"))?;
                if bytes == 0 {
                    self.r_results.insert("eof".to_string(), Cell::Number(1.0));
                    self.locals.insert(macname.to_string(), String::new());
                } else {
                    if line.ends_with('\n') {
                        line.pop();
                        if line.ends_with('\r') {
                            line.pop();
                        }
                    }
                    self.r_results.insert("eof".to_string(), Cell::Number(0.0));
                    self.locals.insert(macname.to_string(), line);
                }
                Ok(())
            }
            "write" => {
                let (handle, items_str) = split_word(after.trim());
                let formatted = self.format_file_write_items(items_str.trim())?;
                let file = self
                    .open_files
                    .get_mut(handle)
                    .ok_or_else(|| format!("file handle '{handle}' is not open"))?;
                file.write_all(&formatted)
                    .map_err(|err| format!("file write: {err}"))?;
                Ok(())
            }
            "seek" => {
                let (handle, target) = split_word(after.trim());
                let file = self
                    .open_files
                    .get_mut(handle)
                    .ok_or_else(|| format!("file handle '{handle}' is not open"))?;
                let target_lower = target.trim().to_ascii_lowercase();
                let new_pos = match target_lower.as_str() {
                    "query" => file
                        .stream_position()
                        .map_err(|err| format!("file seek: {err}"))?,
                    "tof" => file
                        .seek(SeekFrom::Start(0))
                        .map_err(|err| format!("file seek: {err}"))?,
                    "eof" => file
                        .seek(SeekFrom::End(0))
                        .map_err(|err| format!("file seek: {err}"))?,
                    other => {
                        let offset = other
                            .parse::<u64>()
                            .map_err(|_| format!("invalid file seek offset: {other}"))?;
                        file.seek(SeekFrom::Start(offset))
                            .map_err(|err| format!("file seek: {err}"))?
                    }
                };
                self.r_results
                    .insert("loc".to_string(), Cell::Number(new_pos as f64));
                Ok(())
            }
            other => Err(subcommand_err("file", other)),
        }
    }

    pub(super) fn format_file_write_items(&self, items: &str) -> Result<Vec<u8>, String> {
        let chars: Vec<char> = items.chars().collect();
        let len = chars.len();
        let mut i = 0usize;
        let mut out: Vec<u8> = Vec::new();
        while i < len {
            while i < len && chars[i].is_whitespace() {
                i += 1;
            }
            if i >= len {
                break;
            }
            // Compound double-quoted string: `"..."'
            if chars[i] == '`' && chars.get(i + 1) == Some(&'"') {
                i += 2;
                let mut depth = 1usize;
                let mut buf = String::new();
                while i < len && depth > 0 {
                    if chars[i] == '`' && chars.get(i + 1) == Some(&'"') {
                        depth += 1;
                        buf.push('`');
                        buf.push('"');
                        i += 2;
                    } else if chars[i] == '"' && chars.get(i + 1) == Some(&'\'') {
                        depth -= 1;
                        if depth > 0 {
                            buf.push('"');
                            buf.push('\'');
                        }
                        i += 2;
                    } else {
                        buf.push(chars[i]);
                        i += 1;
                    }
                }
                if depth > 0 {
                    return Err(rc_err(198, "unmatched compound quote in file write"));
                }
                out.extend_from_slice(buf.as_bytes());
                continue;
            }
            // Regular double-quoted string: "..."
            if chars[i] == '"' {
                i += 1;
                let mut closed = false;
                let mut buf = String::new();
                while i < len {
                    if chars[i] == '"' {
                        closed = true;
                        i += 1;
                        break;
                    }
                    buf.push(chars[i]);
                    i += 1;
                }
                if !closed {
                    return Err(rc_err(198, "unmatched quote in file write"));
                }
                out.extend_from_slice(buf.as_bytes());
                continue;
            }
            // Optional display format %fmt followed by (expr) or quoted string
            let mut fmt_spec: Option<String> = None;
            if chars[i] == '%' {
                let start = i;
                while i < len && !chars[i].is_whitespace() {
                    i += 1;
                }
                fmt_spec = Some(chars[start..i].iter().collect());
                while i < len && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= len {
                    return Err(rc_err(198, "format specification without expression in file write"));
                }
            }
            // Parenthesized expression: (expr)
            if chars[i] == '(' {
                i += 1;
                let mut depth = 1usize;
                let mut in_q = false;
                let mut comp_depth = 0usize;
                let mut expr_buf = String::new();
                while i < len && depth > 0 {
                    if comp_depth > 0 {
                        if chars[i] == '`' && chars.get(i + 1) == Some(&'"') {
                            comp_depth += 1;
                            expr_buf.push('`');
                            expr_buf.push('"');
                            i += 2;
                        } else if chars[i] == '"' && chars.get(i + 1) == Some(&'\'') {
                            comp_depth -= 1;
                            expr_buf.push('"');
                            expr_buf.push('\'');
                            i += 2;
                        } else {
                            expr_buf.push(chars[i]);
                            i += 1;
                        }
                    } else if in_q {
                        if chars[i] == '"' {
                            in_q = false;
                        }
                        expr_buf.push(chars[i]);
                        i += 1;
                    } else if chars[i] == '`' && chars.get(i + 1) == Some(&'"') {
                        comp_depth = 1;
                        expr_buf.push('`');
                        expr_buf.push('"');
                        i += 2;
                    } else if chars[i] == '"' {
                        in_q = true;
                        expr_buf.push('"');
                        i += 1;
                    } else if chars[i] == '(' {
                        depth += 1;
                        expr_buf.push('(');
                        i += 1;
                    } else if chars[i] == ')' {
                        depth -= 1;
                        if depth > 0 {
                            expr_buf.push(')');
                        }
                        i += 1;
                    } else {
                        expr_buf.push(chars[i]);
                        i += 1;
                    }
                }
                if depth > 0 {
                    return Err(rc_err(198, "unmatched '(' in file write"));
                }
                let env = self.scalar_env();
                let val = evaluate(expr_buf.trim(), &env)?;
                if let Some(fmt) = fmt_spec {
                    out.extend_from_slice(
                        format_cell_with_stata_fmt_in_dir(&val, &fmt, Some(&self.cwd)).as_bytes(),
                    );
                } else {
                    match val {
                        Cell::Number(n) => out.extend_from_slice(format_stata_number(n).as_bytes()),
                        Cell::String(s) => out.extend_from_slice(s.as_bytes()),
                        Cell::Missing => out.push(b'.'),
                        Cell::ExtendedMissing(m) => out.extend_from_slice(m.to_string().as_bytes()),
                    }
                }
                continue;
            }
            if fmt_spec.is_some() {
                return Err(rc_err(198, "invalid item after format specification in file write"));
            }
            // Directives: _n, _newline, _n(#), _tab, _tab(#), _skip(#), _col(#), _column(#), _page, _char(#)
            let start = i;
            while i < len && !chars[i].is_whitespace() {
                i += 1;
            }
            let tok: String = chars[start..i].iter().collect();
            let low = tok.to_ascii_lowercase();
            if low == "_n" || low == "_newline" {
                out.push(b'\n');
            } else if low == "_tab" {
                out.push(b'\t');
            } else if low == "_page" {
                out.push(0x0c);
            } else if let Some(arg) = low
                .strip_prefix("_char(")
                .and_then(|s| s.strip_suffix(')'))
            {
                let code: u8 = arg
                    .trim()
                    .parse::<u16>()
                    .ok()
                    .and_then(|n| u8::try_from(n).ok())
                    .ok_or_else(|| rc_err(198, format!("invalid file write directive: {tok}")))?;
                out.push(code);
            } else if let Some(arg) = low
                .strip_prefix("_n(")
                .or_else(|| low.strip_prefix("_newline("))
                .and_then(|s| s.strip_suffix(')'))
            {
                let n: usize = arg
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid file write directive: {tok}")))?;
                out.extend(std::iter::repeat_n(b'\n', n));
            } else if let Some(arg) = low
                .strip_prefix("_tab(")
                .and_then(|s| s.strip_suffix(')'))
            {
                let n: usize = arg
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid file write directive: {tok}")))?;
                out.extend(std::iter::repeat_n(b'\t', n));
            } else if let Some(arg) = low
                .strip_prefix("_skip(")
                .and_then(|s| s.strip_suffix(')'))
            {
                let n: usize = arg
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid file write directive: {tok}")))?;
                out.extend(std::iter::repeat_n(b' ', n));
            } else if let Some(arg) = low
                .strip_prefix("_col(")
                .or_else(|| low.strip_prefix("_column("))
                .and_then(|s| s.strip_suffix(')'))
            {
                let target: usize = arg
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid file write directive: {tok}")))?;
                let cur_col = out
                    .rsplit(|&b| b == b'\n')
                    .next()
                    .map_or(0, |s| String::from_utf8_lossy(s).chars().count())
                    + 1;
                if target > cur_col {
                    out.extend(std::iter::repeat_n(b' ', target - cur_col));
                }
            } else if let Some(arg) = low
                .strip_prefix("_page(")
                .and_then(|s| s.strip_suffix(')'))
            {
                let n: usize = arg
                    .trim()
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid file write directive: {tok}")))?;
                out.extend(std::iter::repeat_n(0x0c, n));
            } else {
                return Err(rc_err(198, format!("invalid file write item: {tok}")));
            }
        }
        Ok(out)
    }

    pub(super) fn exec_matrix(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after) = split_word(trimmed);
        // `matrix L = r(loo)` or `matrix M[1,1] = 5` is always matrix assignment,
        // never `matrix list` even when the matrix name matches an abbreviation like `L`.
        if first.contains('=') || after.trim_start().starts_with('=') {
            return self.exec_matrix_define(trimmed);
        }
        let first_lower = first.to_ascii_lowercase();
        match first_lower.as_str() {
            "score" => {
                let (main, opts) = split_comma(after);
                let mut eq_filter: Option<String> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
                        let s = strip_quotes(inner.trim()).to_string();
                        if !s.is_empty() {
                            eq_filter = Some(s);
                        }
                    } else if opt.eq_ignore_ascii_case("missing") || opt.eq_ignore_ascii_case("replace") {
                        // accepted
                    }
                }
                let (lhs, rhs_full) = main
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, "matrix score requires 'newvar = matrix'"))?;
                let lhs_toks = split_names(lhs.trim());
                let (vtype, newvar) = match lhs_toks.as_slice() {
                    [t, nv] if matches!(t.to_ascii_lowercase().as_str(), "double" | "float" | "long" | "int" | "byte") => {
                        let vt = match t.to_ascii_lowercase().as_str() {
                            "double" => VariableType::Double,
                            "long" => VariableType::Long,
                            "int" => VariableType::Int,
                            "byte" => VariableType::Byte,
                            _ => VariableType::Float,
                        };
                        (vt, nv.clone())
                    }
                    [nv] => (VariableType::Float, nv.clone()),
                    _ => return Err(rc_err(198, format!("invalid matrix score target: {lhs}"))),
                };
                let (mname_raw, qualifiers) = split_qualifiers(rhs_full.trim())?;
                let mname = mname_raw.trim();
                let mat = self
                    .matrices
                    .get(mname)
                    .or_else(|| self.e_matrices.get(mname))
                    .cloned()
                    .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
                let target_eq: Option<String> = if let Some(ref ef) = eq_filter {
                    if let Some(num_s) = ef.strip_prefix('#') {
                        let idx: usize = num_s
                            .trim()
                            .parse::<usize>()
                            .map_err(|_| rc_err(303, format!("equation {ef} not found")))?;
                        let mut uniq: Vec<String> = Vec::new();
                        for eq in &mat.col_eqs {
                            if !uniq.iter().any(|u| u.eq_ignore_ascii_case(eq)) {
                                uniq.push(eq.clone());
                            }
                        }
                        if idx == 0 || idx > uniq.len() {
                            return Err(rc_err(303, format!("equation {ef} not found")));
                        }
                        Some(uniq[idx - 1].clone())
                    } else {
                        Some(ef.clone())
                    }
                } else {
                    None
                };
                let vals = {
                    let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                    let mask = self.selected_mask(ds, &qualifiers)?;
                    let mut col_map: Vec<(Option<usize>, f64)> = Vec::with_capacity(mat.cols);
                    for j in 0..mat.cols {
                        if let Some(ref teq) = target_eq {
                            let ceq = mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
                            if !ceq.eq_ignore_ascii_case(teq) {
                                continue;
                            }
                        }
                        let cn = mat.col_names.get(j).map(String::as_str).unwrap_or("");
                        let b = mat.data.get(j).copied().unwrap_or(0.0);
                        if cn == "_cons" {
                            col_map.push((None, b));
                        } else if let Ok(c) = ds.column_index(cn) {
                            col_map.push((Some(c), b));
                        }
                    }
                    let mut out = Vec::with_capacity(ds.row_count());
                    for (r, row) in ds.rows.iter().enumerate() {
                        if !mask[r] {
                            out.push(Cell::Missing);
                            continue;
                        }
                        let mut s = 0.0;
                        let mut ok = true;
                        for &(co, b) in &col_map {
                            match co {
                                None => s += b,
                                Some(c) => {
                                    if let Some(v) = row[c].as_number() { s += b * v; }
                                    else { ok = false; break; }
                                }
                            }
                        }
                        out.push(if ok { Cell::Number(s) } else { Cell::Missing });
                    }
                    out
                };
                let ds = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
                if let Ok(c) = ds.column_index(&newvar) {
                    ds.variables[c].storage_type = vtype;
                    for (r, v) in vals.into_iter().enumerate() { ds.rows[r][c] = v; }
                } else {
                    ds.add_variable(newvar, vtype, vals)?;
                }
                Ok(())
            }
            "symeigen" | "symeig" | "symei" => {
                let (lhs, rhs) = after
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, "matrix symeigen requires 'X v = A'"))?;
                let names = split_names(lhs.trim());
                if names.len() != 2 {
                    return Err(rc_err(198, "matrix symeigen requires 2 output matrix names"));
                }
                let mat = self.eval_matrix_expr(rhs.trim())?;
                if mat.rows != mat.cols {
                    return Err(rc_err(505, "matrix symeigen requires a square matrix"));
                }
                let n = mat.rows;
                let sym: Vec<Vec<f64>> = (0..n)
                    .map(|i| (0..n).map(|j| 0.5 * (mat.get(i, j) + mat.get(j, i))).collect())
                    .collect();
                let (mut evals, evecs) = crate::regression::jacobi_eigen_symmetric(&sym);
                // Sort descending to match Stata [P] matrix symeigen.
                let mut order: Vec<usize> = (0..n).collect();
                order.sort_by(|&a, &b| evals[b].partial_cmp(&evals[a]).unwrap_or(std::cmp::Ordering::Equal));
                let sorted_evals: Vec<f64> = order.iter().map(|&k| evals[k]).collect();
                let _ = &mut evals;
                let mut vec_data = vec![0.0_f64; n * n];
                for i in 0..n {
                    for (new_col, &old_col) in order.iter().enumerate() {
                        vec_data[i * n + new_col] = evecs[i][old_col];
                    }
                }
                self.matrices
                    .insert(names[0].clone(), StataMatrix::new(n, n, vec_data));
                self.matrices
                    .insert(names[1].clone(), StataMatrix::new(1, n, sorted_evals));
                Ok(())
            }
            "rename" | "ren" => {
                let names = split_names(after.trim());
                if names.len() != 2 {
                    return Err(format!("matrix rename requires 2 names: {rest}"));
                }
                let mat = self
                    .matrices
                    .remove(&names[0])
                    .ok_or_else(|| format!("matrix '{}' not found", names[0]))?;
                self.matrices.insert(names[1].clone(), mat);
                Ok(())
            }
            "drop" => {
                for name in split_names(after.trim()) {
                    if name == "_all" {
                        self.matrices.clear();
                    } else {
                        self.matrices.remove(&name);
                    }
                }
                Ok(())
            }
            "dir" => {
                if !quiet {
                    let mut names: Vec<_> = self.matrices.keys().cloned().collect();
                    names.sort();
                    for name in names {
                        let m = &self.matrices[&name];
                        println!("{name:>16}[{},{}]", m.rows, m.cols);
                    }
                }
                Ok(())
            }
            "list" | "l" => {
                let (main, _opts) = split_comma(after.trim());
                let name = main.trim();
                let mat = resolve_matrix(
                    name,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
                .ok_or_else(|| format!("matrix '{name}' not found"))?;
                if !quiet {
                    let is_sym = mat.rows == mat.cols
                        && mat.rows > 0
                        && (0..mat.rows).all(|r| {
                            (r + 1..mat.cols).all(|c| {
                                let a = mat.get(r, c);
                                let b = mat.get(c, r);
                                (a.is_nan() && b.is_nan()) || a == b
                            })
                        });
                    if is_sym {
                        println!("symmetric {name}[{},{}]", mat.rows, mat.cols);
                    } else {
                        println!("{name}[{},{}]", mat.rows, mat.cols);
                    }
                    const MAX_COLS: usize = 6;
                    if mat.cols <= MAX_COLS {
                        print!("{:>12}", "");
                        for c in &mat.col_names {
                            print!("{c:>12}");
                        }
                        println!();
                        for r in 0..mat.rows {
                            let rn = mat.row_names[r].as_str();
                            let r_lbl = match mat.row_eqs.get(r).map(String::as_str) {
                                Some(eq) if !eq.is_empty() && eq != "_" => format!("{eq}:{rn}"),
                                _ => rn.to_string(),
                            };
                            print!("{r_lbl:>12}");
                            let c_end = if is_sym { r + 1 } else { mat.cols };
                            for c in 0..c_end {
                                let v = mat.get(r, c);
                                if crate::matrix::is_mat_missing(v) {
                                    print!("{:>12}", crate::mata::miss_str(v));
                                } else if v.fract().abs() < 1e-12 && v.abs() < 1e12 {
                                    print!("{:>12}", v.round() as i64);
                                } else {
                                    print!("{:>12}", coef_table::fmt_g(v, 10));
                                }
                            }
                            println!();
                        }
                    } else {
                        let mut start = 0;
                        while start < mat.cols {
                            let end = (start + MAX_COLS).min(mat.cols);
                            if start > 0 {
                                println!();
                            }
                            print!("{:>12}", "");
                            for c in start..end {
                                print!(" {:>11}", mat.col_names[c]);
                            }
                            println!();
                            for r in 0..mat.rows {
                                if is_sym && r < start {
                                    continue;
                                }
                                let rn = mat.row_names[r].as_str();
                                let r_lbl = match mat.row_eqs.get(r).map(String::as_str) {
                                    Some(eq) if !eq.is_empty() && eq != "_" => format!("{eq}:{rn}"),
                                    _ => rn.to_string(),
                                };
                                print!("{r_lbl:>12}");
                                let c_end = if is_sym { (r + 1).min(end) } else { end };
                                for c in start..c_end {
                                    let v = mat.get(r, c);
                                    if crate::matrix::is_mat_missing(v) {
                                        print!("{:>12}", crate::mata::miss_str(v));
                                    } else if v.fract().abs() < 1e-12 && v.abs() < 1e12 {
                                        print!("{:>12}", v.round() as i64);
                                    } else {
                                        print!("{:>12}", coef_table::fmt_g(v, 10));
                                    }
                                }
                                println!();
                            }
                            start = end;
                        }
                    }
                }
                Ok(())
            }
            "rownames" | "rowname" | "rownam" | "rowna" | "rown" | "colnames" | "colname" | "colnam" | "colna" | "coln" | "roweq" | "rowe" | "coleq" | "cole" => {
                let Some(eq_pos) = after.find('=') else {
                    return Err(format!("matrix {first_lower} requires '=': {rest}"));
                };
                let mname = after[..eq_pos].trim();
                let rhs = after[eq_pos + 1..].trim();
                let specs = split_quoted_tokens(rhs);
                let mat = self
                    .matrices
                    .get_mut(mname)
                    .ok_or_else(|| format!("matrix '{mname}' not found"))?;
                match first_lower.as_str() {
                    "rownames" | "rowname" | "rownam" | "rowna" | "rown" => mat.set_row_names(&specs),
                    "colnames" | "colname" | "colnam" | "colna" | "coln" => mat.set_col_names(&specs),
                    "roweq" | "rowe" => mat.set_row_eqs(&specs),
                    "coleq" | "cole" => mat.set_col_eqs(&specs),
                    _ => unreachable!(),
                }
                Ok(())
            }
            "accum" | "acc" | "accu" => self.exec_matrix_accum(after.trim()),
            "define" | "def" => self.exec_matrix_define(after.trim()),
            "input" | "inp" => self.exec_matrix_input(after.trim()),
            _ => self.exec_matrix_define(trimmed),
        }
    }

    pub(super) fn exec_matrix_accum(&mut self, rest: &str) -> Result<(), String> {
        let Some(eq_pos) = find_top_level_char(rest, '=') else {
            return Err(format!("matrix accum requires '=': {rest}"));
        };
        let mname = rest[..eq_pos].trim().to_string();
        if mname.is_empty() {
            return Err("matrix accum requires a matrix name".to_string());
        }
        let rhs = rest[eq_pos + 1..].trim();
        let (main_part, opt_part) = split_comma(rhs);
        let opts = split_option_tokens(opt_part);
        let mut noconstant = false;
        let mut deviations = false;
        let mut means_mat: Option<String> = None;
        for opt in opts {
            let low = opt.to_ascii_lowercase();
            if matches!(
                low.as_str(),
                "nocon" | "nocons" | "noconst" | "noconsta" | "noconstan" | "noconstant"
            ) {
                noconstant = true;
            } else if matches!(low.as_str(), "dev" | "deviations") {
                deviations = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["means"]) {
                means_mat = Some(inner.trim().to_string());
            }
        }
        let (var_and_w, qualifiers) = split_qualifiers(main_part.trim())?;
        let (var_part, weight) = split_weight_clause(var_and_w.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        // Stata keeps repeated variables in `matrix accum` (each occurrence is a row/column), so
        // expand token by token instead of de-duplicating the whole varlist.
        let mut col_indices: Vec<usize> = Vec::new();
        // `x1 - x3` (spaces around the hyphen) is one range, not three tokens.
        let mut var_part_norm = String::with_capacity(var_part.len());
        let vchars: Vec<char> = var_part.chars().collect();
        let mut vi = 0usize;
        while vi < vchars.len() {
            if vchars[vi] == '-' {
                while var_part_norm.ends_with(char::is_whitespace) {
                    var_part_norm.pop();
                }
                var_part_norm.push('-');
                vi += 1;
                while vi < vchars.len() && vchars[vi].is_whitespace() {
                    vi += 1;
                }
            } else {
                var_part_norm.push(vchars[vi]);
                vi += 1;
            }
        }
        for tok in var_part_norm.split_whitespace() {
            col_indices.extend(expand_varlist_columns(ds, tok)?);
        }
        let var_names: Vec<String> = col_indices
            .iter()
            .map(|&c| ds.variables[c].name.clone())
            .collect();
        // Weight may be a variable or an expression such as `resid^2` (Stata allows both).
        let (w_col, w_expr) = match &weight {
            Some((_, wv)) => {
                let wv_t = wv.trim();
                match ds.column_index(wv_t) {
                    Ok(c) => {
                        if matches!(
                            ds.variables[c].storage_type,
                            VariableType::FixedString(_) | VariableType::LongString
                        ) {
                            return Err(rc_err(109, "type mismatch in weight"));
                        }
                        (Some(c), None)
                    }
                    Err(_) => (None, Some(wv_t.to_string())),
                }
            }
            None => (None, None),
        };
        if let Some(expr) = &w_expr {
            // Validate expression syntax/variables/type even when 0 rows exist or 0 rows pass `if`/`in`.
            let val = if !ds.rows.is_empty() {
                evaluate(expr, &self.row_env(ds, 0))?
            } else {
                let mut synth_ds = ds.clone();
                let synth_row: Vec<Cell> = ds
                    .variables
                    .iter()
                    .map(|v| match v.storage_type {
                        VariableType::FixedString(_) | VariableType::LongString => {
                            Cell::String(String::new())
                        }
                        _ => Cell::Missing,
                    })
                    .collect();
                synth_ds.rows.push(synth_row);
                evaluate(expr, &self.row_env(&synth_ds, 0))?
            };
            if let Cell::String(_) = val {
                return Err(rc_err(109, "type mismatch in weight expression"));
            }
        }
        // Negative weights are an error (r(402)) except for iweights, which may be negative;
        // zero weights are excluded from the sample except for iweights; non-integer fweights error.
        let allow_neg = matches!(&weight, Some((WeightKind::IWeight, _)));
        let is_fweight = matches!(&weight, Some((WeightKind::FWeight, _)));
        let validate_weight = |v: f64| -> Result<Option<f64>, String> {
            if v < 0.0 && !allow_neg {
                return Err(rc_err(402, "negative weights encountered"));
            }
            if v == 0.0 && !allow_neg {
                return Ok(None);
            }
            if is_fweight && (v - v.round()).abs() > 1e-12 {
                return Err(rc_err(401, "may not use noninteger frequency weights"));
            }
            Ok(Some(v))
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut obs_rows: Vec<(Vec<f64>, f64)> = Vec::new();
        for (r, &included) in mask.iter().enumerate() {
            if !included {
                continue;
            }
            let mut vals = Vec::with_capacity(col_indices.len());
            let mut ok = true;
            for &c in &col_indices {
                if let Some(x) = ds.rows[r][c].as_number() {
                    if x.is_finite() {
                        vals.push(x);
                    } else {
                        ok = false;
                        break;
                    }
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            let w = if let Some(wc) = w_col {
                match &ds.rows[r][wc] {
                    Cell::Number(v) if v.is_finite() => match validate_weight(*v)? {
                        Some(w) => w,
                        None => continue,
                    },
                    Cell::String(_) => return Err(rc_err(109, "type mismatch in weight")),
                    _ => continue,
                }
            } else if let Some(expr) = &w_expr {
                let env = self.row_env(ds, r);
                match evaluate(expr, &env)? {
                    Cell::Number(v) if v.is_finite() => match validate_weight(v)? {
                        Some(w) => w,
                        None => continue,
                    },
                    Cell::String(_) => return Err(rc_err(109, "type mismatch in weight expression")),
                    _ => continue,
                }
            } else {
                1.0
            };
            obs_rows.push((vals, w));
        }
        let n_obs = obs_rows.len();
        let w_sum: f64 = obs_rows.iter().map(|(_, w)| *w).sum();
        let k_vars = col_indices.len();
        let mut means = vec![0.0f64; k_vars];
        if w_sum > 0.0 {
            for (vals, w) in &obs_rows {
                for j in 0..k_vars {
                    means[j] += w * vals[j];
                }
            }
            for m in &mut means {
                *m /= w_sum;
            }
        }
        let dim = if noconstant { k_vars } else { k_vars + 1 };
        let mut data = vec![0.0f64; dim * dim];
        for (vals, w) in &obs_rows {
            let mut row_v = Vec::with_capacity(dim);
            for j in 0..k_vars {
                row_v.push(if deviations { vals[j] - means[j] } else { vals[j] });
            }
            if !noconstant {
                row_v.push(1.0);
            }
            for a in 0..dim {
                for b in a..dim {
                    let prod = w * row_v[a] * row_v[b];
                    data[a * dim + b] += prod;
                    if a != b {
                        data[b * dim + a] += prod;
                    }
                }
            }
        }
        let mut names = var_names.clone();
        if !noconstant {
            names.push("_cons".to_string());
        }
        let mut mat = StataMatrix::new(dim, dim, data);
        mat.set_row_names(&names);
        mat.set_col_names(&names);
        self.matrices.insert(mname, mat);
        if let Some(mm) = means_mat {
            let mut mmat = StataMatrix::new(1, k_vars, means);
            mmat.set_col_names(&var_names);
            self.matrices.insert(mm, mmat);
        }
        let r_n = if matches!(&weight, Some((WeightKind::FWeight | WeightKind::IWeight, _))) {
            w_sum
        } else {
            n_obs as f64
        };
        self.r_results
            .insert("N".to_string(), Cell::Number(r_n));
        Ok(())
    }

    pub(super) fn exec_matrix_input(&mut self, assign: &str) -> Result<(), String> {
        let Some(eq_pos) = find_top_level_char(assign, '=') else {
            return Err(rc_err(198, format!("matrix input requires '=': {assign}")));
        };
        let lhs = assign[..eq_pos].trim();
        let rhs = assign[eq_pos + 1..].trim();
        if lhs.is_empty() {
            return Err(rc_err(198, "matrix input requires a matrix name"));
        }
        // Standard matrix expression (no leading '(' or full expression outside parens)
        if !rhs.starts_with('(') {
            return self.exec_matrix_define(assign);
        }
        // Find matching closing ')' for the leading '('
        let mut depth = 0usize;
        let mut close_idx = None;
        for (i, ch) in rhs.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => {
                    depth = depth.saturating_sub(1);
                    if depth == 0 {
                        close_idx = Some(i);
                        break;
                    }
                }
                _ => {}
            }
        }
        let Some(close_pos) = close_idx else {
            return Err(rc_err(198, format!("unclosed '(' in matrix input: {assign}")));
        };
        let trailing = rhs[close_pos + 1..].trim();
        if !trailing.is_empty() {
            // Compound expression like `(1, 2) + (3, 4)`
            return self.exec_matrix_define(assign);
        }
        let body = &rhs[1..close_pos];
        let env = self.scalar_env();
        let mut rows: Vec<Vec<f64>> = Vec::new();
        for rtxt in body.split('\\') {
            let trimmed_row = rtxt.trim();
            if trimmed_row.is_empty() {
                return Err(rc_err(198, "empty row in matrix input"));
            }
            // Split on whitespace and/or commas; reject consecutive commas `(1, , 2)`.
            let mut vals: Vec<f64> = Vec::new();
            let mut pending_comma = false;
            let mut token_buf = String::new();
            let flush_token = |tok: &str, out: &mut Vec<f64>| -> Result<(), String> {
                if tok.is_empty() {
                    return Ok(());
                }
                let val = if tok == "." {
                    f64::NAN
                } else if let Ok(v) = tok.parse::<f64>() {
                    v
                } else {
                    match evaluate(tok, &env) {
                        Ok(Cell::Number(v)) => v,
                        Ok(Cell::Missing) | Ok(Cell::ExtendedMissing(_)) => f64::NAN,
                        _ => {
                            return Err(rc_err(
                                198,
                                format!("invalid matrix input element: {tok}"),
                            ));
                        }
                    }
                };
                out.push(val);
                Ok(())
            };
            let mut paren_d = 0usize;
            for ch in trimmed_row.chars() {
                match ch {
                    '(' => {
                        paren_d += 1;
                        token_buf.push(ch);
                        pending_comma = false;
                    }
                    ')' => {
                        paren_d = paren_d.saturating_sub(1);
                        token_buf.push(ch);
                        pending_comma = false;
                    }
                    ',' if paren_d == 0 => {
                        let tok = token_buf.trim().to_string();
                        if tok.is_empty() {
                            return Err(rc_err(198, "empty entry in matrix input"));
                        }
                        flush_token(&tok, &mut vals)?;
                        token_buf.clear();
                        pending_comma = true;
                    }
                    c if c.is_whitespace() && paren_d == 0 => {
                        let tok = token_buf.trim().to_string();
                        if !tok.is_empty() {
                            flush_token(&tok, &mut vals)?;
                            token_buf.clear();
                            pending_comma = false;
                        }
                    }
                    _ => {
                        token_buf.push(ch);
                        pending_comma = false;
                    }
                }
            }
            let tail = token_buf.trim().to_string();
            if pending_comma && tail.is_empty() {
                return Err(rc_err(198, "trailing comma in matrix input row"));
            }
            if !tail.is_empty() {
                flush_token(&tail, &mut vals)?;
            }
            if vals.is_empty() {
                return Err(rc_err(198, "empty row in matrix input"));
            }
            rows.push(vals);
        }
        if rows.is_empty() {
            return Err(rc_err(198, "no data in matrix input"));
        }
        let nr = rows.len();
        let nc = rows[0].len();
        if rows.iter().any(|r| r.len() != nc) {
            return Err(rc_err(198, "matrix rows must have equal length"));
        }
        let mut data = Vec::with_capacity(nr * nc);
        for r in &rows {
            data.extend_from_slice(r);
        }
        let m = StataMatrix::new(nr, nc, data);
        self.matrices.insert(lhs.to_string(), m);
        Ok(())
    }

    pub(super) fn exec_matrix_define(&mut self, assign: &str) -> Result<(), String> {
        let Some(eq_pos) = find_top_level_char(assign, '=') else {
            return Err(format!("matrix definition requires '=': {assign}"));
        };
        let lhs = assign[..eq_pos].trim();
        let rhs_raw = assign[eq_pos + 1..].trim();
        let rhs = rhs_raw.strip_prefix('=').map(str::trim).unwrap_or(rhs_raw);

        // Check for element assignment: M[r, c] = scalar_expr
        if let Some(open) = lhs.find('[') {
            if lhs.ends_with(']') {
                let mname = lhs[..open].trim();
                let inside = &lhs[open + 1..lhs.len() - 1];
                let Some(comma) = find_top_level_char(inside, ',') else {
                    return Err(format!("matrix subscript requires ',': {lhs}"));
                };
                let r_expr = inside[..comma].trim();
                let c_expr = inside[comma + 1..].trim();
                let env = self.scalar_env();
                let r_cell = evaluate(r_expr, &env)?;
                let c_cell = evaluate(c_expr, &env)?;
                // Stata `[P] matrix define`: `A[r, c] = B` supports both scalar and submatrix RHS.
                let sub = self.eval_matrix_expr(rhs)?;
                let mat = self
                    .matrices
                    .get_mut(mname)
                    .ok_or_else(|| format!("matrix '{mname}' not found"))?;
                let r_idx = match r_cell {
                    Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.rows => (n as usize) - 1,
                    Cell::String(s) => mat
                        .rownumb(&s)
                        .ok_or_else(|| format!("row '{s}' not found in matrix '{mname}'"))?,
                    _ => return Err(format!("invalid row subscript in {lhs}")),
                };
                let c_idx = match c_cell {
                    Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.cols => (n as usize) - 1,
                    Cell::String(s) => mat
                        .colnumb(&s)
                        .ok_or_else(|| format!("col '{s}' not found in matrix '{mname}'"))?,
                    _ => return Err(format!("invalid col subscript in {lhs}")),
                };
                if r_idx + sub.rows > mat.rows || c_idx + sub.cols > mat.cols {
                    return Err(crate::errors::rc_err(
                        503,
                        format!("conformability error in {lhs}"),
                    ));
                }
                for dr in 0..sub.rows {
                    for dc in 0..sub.cols {
                        mat.set(r_idx + dr, c_idx + dc, sub.get(dr, dc));
                    }
                }
                return Ok(());
            }
        }

        let mat = self.eval_matrix_expr(rhs)?;
        self.matrices.insert(lhs.to_string(), mat);
        Ok(())
    }

    pub(super) fn eval_matrix_expr(&self, expr: &str) -> Result<StataMatrix, String> {
        let trimmed = expr.trim();
        // 1. Lowest precedence: vertical concatenation `\`
        let v_parts = split_top_level_op(trimmed, '\\');
        if v_parts.len() > 1 {
            let mut acc = self.eval_matrix_expr(v_parts[0])?;
            for part in &v_parts[1..] {
                let next = self.eval_matrix_expr(part)?;
                acc = StataMatrix::vcat(&acc, &next)?;
            }
            return Ok(acc);
        }
        // 2. Horizontal concatenation `,`
        let h_parts = split_top_level_op(trimmed, ',');
        if h_parts.len() > 1 {
            let mut acc = self.eval_matrix_expr(h_parts[0])?;
            for part in &h_parts[1..] {
                let next = self.eval_matrix_expr(part)?;
                acc = StataMatrix::hcat(&acc, &next)?;
            }
            return Ok(acc);
        }
        // 3. Matrix addition / subtraction at top level (right-to-left scan for binary + / -)
        if let Some((pos, op)) = find_last_top_level_addsub(trimmed) {
            let lhs_str = trimmed[..pos].trim();
            let rhs_str = trimmed[pos + 1..].trim();
            if !lhs_str.is_empty() {
                let a = self.eval_matrix_expr(lhs_str)?;
                let b = self.eval_matrix_expr(rhs_str)?;
                return StataMatrix::add_sub(&a, &b, op == '-');
            }
        }
        // 4. Matrix multiplication `*` / scalar division `/`
        if let Some((pos, op)) = find_last_top_level_muldiv(trimmed) {
            let lhs_str = trimmed[..pos].trim();
            let rhs_str = trimmed[pos + 1..].trim();
            let a = self.eval_matrix_expr(lhs_str)?;
            let b = self.eval_matrix_expr(rhs_str)?;
            if op == '*' {
                if a.rows == 1 && a.cols == 1 {
                    return Ok(b.scale(a.get(0, 0)));
                }
                if b.rows == 1 && b.cols == 1 {
                    return Ok(a.scale(b.get(0, 0)));
                }
                return StataMatrix::matmul(&a, &b);
            } else if b.rows == 1 && b.cols == 1 {
                return Ok(a.scale(1.0 / b.get(0, 0)));
            } else {
                return Err("matrix division by non-scalar is not supported".to_string());
            }
        }
        // 5. Unary minus
        if let Some(rest) = trimmed.strip_prefix('-') {
            let m = self.eval_matrix_expr(rest)?;
            return Ok(m.scale(-1.0));
        }
        // 6. Postfix transpose `'` (not a closing compound double quote `"'`)
        if let Some(base) = trimmed.strip_suffix('\'') {
            if !trimmed.ends_with("\"'") {
                let m = self.eval_matrix_expr(base)?;
                return Ok(m.transpose());
            }
        }
        // 7. Postfix submatrix slice `base[rspec, cspec]` or bracketed matrix literal `[ ... ]`
        if trimmed.ends_with(']') {
            if let Some(open) = find_matching_open_bracket(trimmed) {
                let base_str = trimmed[..open].trim();
                let inside = &trimmed[open + 1..trimmed.len() - 1];
                if base_str.is_empty() {
                    return self.eval_matrix_expr(inside);
                }
                if let Some(comma) = find_top_level_char(inside, ',') {
                    let base = self.eval_matrix_expr(base_str)?;
                    let r_spec = inside[..comma].trim();
                    let c_spec = inside[comma + 1..].trim();
                    let is_all_dots = |s: &str| !s.is_empty() && s.bytes().all(|b| b == b'.');
                    let r_multi = !is_all_dots(r_spec) && r_spec.split("..").count() > 2;
                    let c_multi = !is_all_dots(c_spec) && c_spec.split("..").count() > 2;
                    if r_multi || c_multi {
                        let r_idxs: Vec<usize> = if r_multi {
                            r_spec
                                .split("..")
                                .map(str::trim)
                                .filter(|p| !p.is_empty())
                                .map(|p| self.resolve_single_mat_idx(p, base.rows, &base, true))
                                .collect::<Result<_, _>>()?
                        } else {
                            let (r1, r2) = self.eval_matrix_slice_bound(r_spec, base.rows, &base, true)?;
                            (r1..=r2).collect()
                        };
                        let c_idxs: Vec<usize> = if c_multi {
                            c_spec
                                .split("..")
                                .map(str::trim)
                                .filter(|p| !p.is_empty())
                                .map(|p| self.resolve_single_mat_idx(p, base.cols, &base, false))
                                .collect::<Result<_, _>>()?
                        } else {
                            let (c1, c2) = self.eval_matrix_slice_bound(c_spec, base.cols, &base, false)?;
                            (c1..=c2).collect()
                        };
                        let mut data = Vec::with_capacity(r_idxs.len() * c_idxs.len());
                        for &ri in &r_idxs {
                            for &ci in &c_idxs {
                                data.push(base.get(ri, ci));
                            }
                        }
                        let mut out = StataMatrix::new(r_idxs.len(), c_idxs.len(), data);
                        out.row_names = r_idxs.iter().map(|&i| base.row_names[i].clone()).collect();
                        out.row_eqs = r_idxs.iter().map(|&i| base.row_eqs[i].clone()).collect();
                        out.col_names = c_idxs.iter().map(|&i| base.col_names[i].clone()).collect();
                        out.col_eqs = c_idxs.iter().map(|&i| base.col_eqs[i].clone()).collect();
                        return Ok(out);
                    }
                    let (r1, r2) =
                        self.eval_matrix_slice_bound(r_spec, base.rows, &base, true)?;
                    let (c1, c2) =
                        self.eval_matrix_slice_bound(c_spec, base.cols, &base, false)?;
                    return base.slice(r1, r2, c1, c2);
                }
            }
        }
        // 8. Parenthesized expression `( ... )`
        if trimmed.starts_with('(') && trimmed.ends_with(')') && is_outer_paren_pair(trimmed) {
            return self.eval_matrix_expr(&trimmed[1..trimmed.len() - 1]);
        }
        // 9. Matrix functions: J(), I(), nullmat(), diag(), vecdiag(), syminv()
        if let Some(open) = trimmed.find('(') {
            if trimmed.ends_with(')') && is_outer_paren_pair(&trimmed[open..]) {
                let fname = trimmed[..open].trim();
                let args_str = &trimmed[open + 1..trimmed.len() - 1];
                match fname.to_ascii_lowercase().as_str() {
                    "nullmat" => {
                        let mname = args_str.trim();
                        return Ok(resolve_matrix(
                            mname,
                            &self.matrices,
                            &self.r_matrices,
                            &self.e_matrices,
                            self.last_regression.as_ref(),
                        )
                        .unwrap_or_else(StataMatrix::empty));
                    }
                    "j" => {
                        let parts = split_top_level_op(args_str, ',');
                        if parts.len() != 3 {
                            return Err(format!("J() requires 3 arguments: {trimmed}"));
                        }
                        let env = self.scalar_env();
                        let r = evaluate(parts[0].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| "J() rows must be numeric".to_string())?
                            as usize;
                        let c = evaluate(parts[1].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| "J() cols must be numeric".to_string())?
                            as usize;
                        let v_cell = evaluate(parts[2].trim(), &env)?;
                        let v = crate::matrix::cell_to_mat_f64(&v_cell);
                        return Ok(StataMatrix::filled(r, c, v));
                    }
                    "i" => {
                        let env = self.scalar_env();
                        let n = evaluate(args_str.trim(), &env)?
                            .as_number()
                            .ok_or_else(|| "I() size must be numeric".to_string())?
                            as usize;
                        return Ok(StataMatrix::identity(n));
                    }
                    "diag" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        return m.diag();
                    }
                    "vecdiag" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        return m.vecdiag();
                    }
                    "vech" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        if m.rows != m.cols {
                            return Err(rc_err(505, "vech() requires a square matrix"));
                        }
                        let n = m.rows;
                        let mut data = Vec::with_capacity(n * (n + 1) / 2);
                        let mut row_names = Vec::with_capacity(n * (n + 1) / 2);
                        for j in 0..n {
                            let cname = m
                                .col_names
                                .get(j)
                                .cloned()
                                .unwrap_or_else(|| format!("c{}", j + 1));
                            for i in j..n {
                                let rname = m
                                    .row_names
                                    .get(i)
                                    .cloned()
                                    .unwrap_or_else(|| format!("r{}", i + 1));
                                data.push(m.get(i, j));
                                row_names.push(format!("{cname}:{rname}"));
                            }
                        }
                        let mut out = StataMatrix::new(data.len(), 1, data);
                        out.row_names = row_names;
                        out.col_names = vec!["c1".to_string()];
                        return Ok(out);
                    }
                    "syminv" | "invsym" | "inv" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        return m.syminv();
                    }
                    "cholesky" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        if m.rows != m.cols {
                            return Err(rc_err(505, "cholesky() requires a square matrix"));
                        }
                        let n = m.rows;
                        let mut l = vec![0.0_f64; n * n];
                        for i in 0..n {
                            for j in 0..=i {
                                let mut s = 0.5 * (m.get(i, j) + m.get(j, i));
                                for p in 0..j {
                                    s -= l[i * n + p] * l[j * n + p];
                                }
                                if i == j {
                                    if !s.is_finite() || s <= 0.0 {
                                        return Err(rc_err(506, "matrix not positive definite"));
                                    }
                                    l[i * n + j] = s.sqrt();
                                } else {
                                    l[i * n + j] = s / l[j * n + j];
                                }
                            }
                        }
                        return Ok(StataMatrix::new(n, n, l));
                    }
                    "trace" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        if m.rows != m.cols {
                            return Err(rc_err(505, "trace() requires a square matrix"));
                        }
                        let tr: f64 = (0..m.rows).map(|i| m.get(i, i)).sum();
                        return Ok(StataMatrix::new(1, 1, vec![tr]));
                    }
                    "det" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        if m.rows != m.cols {
                            return Err(rc_err(505, "det() requires a square matrix"));
                        }
                        let n = m.rows;
                        let mut a: Vec<f64> = (0..n * n)
                            .map(|idx| m.get(idx / n, idx % n))
                            .collect();
                        let mut sign = 1.0_f64;
                        for k in 0..n {
                            let mut piv = k;
                            let mut max_v = a[k * n + k].abs();
                            for i in (k + 1)..n {
                                let v = a[i * n + k].abs();
                                if v > max_v {
                                    max_v = v;
                                    piv = i;
                                }
                            }
                            if max_v == 0.0 || !max_v.is_finite() {
                                return Ok(StataMatrix::new(1, 1, vec![0.0]));
                            }
                            if piv != k {
                                sign = -sign;
                                for j in k..n {
                                    a.swap(k * n + j, piv * n + j);
                                }
                            }
                            let pk = a[k * n + k];
                            for i in (k + 1)..n {
                                let f = a[i * n + k] / pk;
                                for j in (k + 1)..n {
                                    a[i * n + j] -= f * a[k * n + j];
                                }
                            }
                        }
                        let mut d = sign;
                        for i in 0..n {
                            d *= a[i * n + i];
                        }
                        return Ok(StataMatrix::new(1, 1, vec![d]));
                    }
                    "corr" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        if m.rows != m.cols {
                            return Err("corr() requires a square matrix".to_string());
                        }
                        let n = m.rows;
                        let mut data = vec![f64::NAN; n * n];
                        let sds: Vec<f64> = (0..n)
                            .map(|i| {
                                let d = m.get(i, i);
                                if d > 0.0 { d.sqrt() } else { f64::NAN }
                            })
                            .collect();
                        for r in 0..n {
                            for c in 0..n {
                                let denom = sds[r] * sds[c];
                                data[r * n + c] = if denom > 0.0 && denom.is_finite() {
                                    m.get(r, c) / denom
                                } else {
                                    f64::NAN
                                };
                            }
                        }
                        let mut out = StataMatrix::new(n, n, data);
                        out.row_names = m.row_names;
                        out.row_eqs = m.row_eqs;
                        out.col_names = m.col_names;
                        out.col_eqs = m.col_eqs;
                        return Ok(out);
                    }
                    "get" => {
                        let arg = args_str.trim();
                        let mat = match arg {
                            "_b" => resolve_matrix(
                                "e(b)",
                                &self.matrices,
                                &self.r_matrices,
                                &self.e_matrices,
                                self.last_regression.as_ref(),
                            ),
                            "VCE" | "vce" => resolve_matrix(
                                "e(V)",
                                &self.matrices,
                                &self.r_matrices,
                                &self.e_matrices,
                                self.last_regression.as_ref(),
                            ),
                            "Cns" | "_Cns" => resolve_matrix(
                                "e(Cns)",
                                &self.matrices,
                                &self.r_matrices,
                                &self.e_matrices,
                                self.last_regression.as_ref(),
                            ),
                            "Rr" => resolve_matrix(
                                "e(Rr)",
                                &self.matrices,
                                &self.r_matrices,
                                &self.e_matrices,
                                self.last_regression.as_ref(),
                            ),
                            other => resolve_matrix(
                                other,
                                &self.matrices,
                                &self.r_matrices,
                                &self.e_matrices,
                                self.last_regression.as_ref(),
                            )
                            .or_else(|| {
                                resolve_matrix(
                                    &format!("e({other})"),
                                    &self.matrices,
                                    &self.r_matrices,
                                    &self.e_matrices,
                                    self.last_regression.as_ref(),
                                )
                            }),
                        };
                        return mat.ok_or_else(|| rc_err(111, format!("matrix {arg} not found")));
                    }
                    "hadamard" => {
                        let parts = split_top_level_op(args_str, ',');
                        if parts.len() != 2 {
                            return Err(rc_err(198, format!("hadamard() requires 2 arguments: {trimmed}")));
                        }
                        let a = self.eval_matrix_expr(parts[0].trim())?;
                        let b = self.eval_matrix_expr(parts[1].trim())?;
                        if a.rows != b.rows || a.cols != b.cols {
                            return Err(rc_err(503, "conformability error"));
                        }
                        let mut data = Vec::with_capacity(a.rows * a.cols);
                        for idx in 0..a.data.len() {
                            let av = a.data[idx];
                            let bv = b.data[idx];
                            if crate::matrix::is_mat_missing(av) || crate::matrix::is_mat_missing(bv) {
                                data.push(crate::mata::MISSING);
                            } else {
                                data.push(av * bv);
                            }
                        }
                        let mut out = StataMatrix::new(a.rows, a.cols, data);
                        out.row_names = a.row_names;
                        out.row_eqs = a.row_eqs;
                        out.col_names = a.col_names;
                        out.col_eqs = a.col_eqs;
                        return Ok(out);
                    }
                    "vec" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        let mut data = Vec::with_capacity(m.rows * m.cols);
                        let mut row_names = Vec::with_capacity(m.rows * m.cols);
                        for j in 0..m.cols {
                            let cname = m
                                .col_names
                                .get(j)
                                .cloned()
                                .unwrap_or_else(|| format!("c{}", j + 1));
                            for i in 0..m.rows {
                                let rname = m
                                    .row_names
                                    .get(i)
                                    .cloned()
                                    .unwrap_or_else(|| format!("r{}", i + 1));
                                data.push(m.get(i, j));
                                row_names.push(format!("{cname}:{rname}"));
                            }
                        }
                        let mut out = StataMatrix::new(data.len(), 1, data);
                        out.row_names = row_names;
                        out.col_names = vec!["c1".to_string()];
                        return Ok(out);
                    }
                    "vecp" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        if m.rows != m.cols {
                            return Err(rc_err(505, "vecp() requires a square matrix"));
                        }
                        let n = m.rows;
                        let mut data = Vec::with_capacity(n * (n + 1) / 2);
                        let mut row_names = Vec::with_capacity(n * (n + 1) / 2);
                        for j in 0..n {
                            let cname = m
                                .col_names
                                .get(j)
                                .cloned()
                                .unwrap_or_else(|| format!("c{}", j + 1));
                            for i in 0..=j {
                                let rname = m
                                    .row_names
                                    .get(i)
                                    .cloned()
                                    .unwrap_or_else(|| format!("r{}", i + 1));
                                data.push(m.get(i, j));
                                row_names.push(format!("{cname}:{rname}"));
                            }
                        }
                        let mut out = StataMatrix::new(data.len(), 1, data);
                        out.row_names = row_names;
                        out.col_names = vec!["c1".to_string()];
                        return Ok(out);
                    }
                    "invvech" | "invvecp" => {
                        let v = self.eval_matrix_expr(args_str)?;
                        if v.rows != 1 && v.cols != 1 {
                            return Err(rc_err(503, "conformability error"));
                        }
                        let len = v.rows * v.cols;
                        let n = ((((1 + 8 * len) as f64).sqrt() - 1.0) / 2.0).round() as usize;
                        if n * (n + 1) / 2 != len {
                            return Err(rc_err(503, "conformability error"));
                        }
                        let mut data = vec![0.0_f64; n * n];
                        let mut idx = 0usize;
                        if fname.eq_ignore_ascii_case("invvech") {
                            for j in 0..n {
                                for i in j..n {
                                    let val = v.data[idx];
                                    idx += 1;
                                    data[i * n + j] = val;
                                    data[j * n + i] = val;
                                }
                            }
                        } else {
                            for j in 0..n {
                                for i in 0..=j {
                                    let val = v.data[idx];
                                    idx += 1;
                                    data[i * n + j] = val;
                                    data[j * n + i] = val;
                                }
                            }
                        }
                        return Ok(StataMatrix::new(n, n, data));
                    }
                    "sweep" => {
                        let parts = split_top_level_op(args_str, ',');
                        if parts.len() != 2 {
                            return Err(rc_err(198, format!("sweep() requires 2 arguments: {trimmed}")));
                        }
                        let m = self.eval_matrix_expr(parts[0].trim())?;
                        if m.rows != m.cols {
                            return Err(rc_err(505, "sweep() requires a square matrix"));
                        }
                        let n = m.rows;
                        let env = self.scalar_env();
                        let k_f = evaluate(parts[1].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| rc_err(198, "sweep() pivot index must be numeric"))?;
                        let k = k_f.trunc() as isize;
                        if k < 1 || (k as usize) > n {
                            return Err(rc_err(503, "sweep(): pivot index out of range"));
                        }
                        let p = (k - 1) as usize;
                        let d = m.get(p, p);
                        if crate::matrix::is_mat_missing(d) || d == 0.0 {
                            return Err(rc_err(506, "sweep(): zero or missing pivot"));
                        }
                        let mut data = Vec::with_capacity(n * n);
                        for i in 0..n {
                            for j in 0..n {
                                let val = if i == p && j == p {
                                    1.0 / d
                                } else if i == p {
                                    let mpj = m.get(p, j);
                                    if crate::matrix::is_mat_missing(mpj) {
                                        crate::mata::MISSING
                                    } else {
                                        mpj / d
                                    }
                                } else if j == p {
                                    let mip = m.get(i, p);
                                    if crate::matrix::is_mat_missing(mip) {
                                        crate::mata::MISSING
                                    } else {
                                        -mip / d
                                    }
                                } else {
                                    let mij = m.get(i, j);
                                    let mip = m.get(i, p);
                                    let mpj = m.get(p, j);
                                    if crate::matrix::is_mat_missing(mij)
                                        || crate::matrix::is_mat_missing(mip)
                                        || crate::matrix::is_mat_missing(mpj)
                                    {
                                        crate::mata::MISSING
                                    } else {
                                        mij - mip * mpj / d
                                    }
                                };
                                data.push(val);
                            }
                        }
                        let mut out = StataMatrix::new(n, n, data);
                        out.row_names = m.row_names;
                        out.row_eqs = m.row_eqs;
                        out.col_names = m.col_names;
                        out.col_eqs = m.col_eqs;
                        return Ok(out);
                    }
                    "matuniform" => {
                        let parts = split_top_level_op(args_str, ',');
                        if parts.len() != 2 {
                            return Err(rc_err(198, format!("matuniform() requires 2 arguments: {trimmed}")));
                        }
                        let env = self.scalar_env();
                        let r_f = evaluate(parts[0].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| rc_err(198, "matuniform() rows must be numeric"))?;
                        let c_f = evaluate(parts[1].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| rc_err(198, "matuniform() cols must be numeric"))?;
                        let r = r_f.trunc() as isize;
                        let c = c_f.trunc() as isize;
                        if r < 1 || c < 1 {
                            return Err(rc_err(198, "matuniform() dimensions must be positive"));
                        }
                        let total = (r as usize).saturating_mul(c as usize);
                        if total > 1_000_000 {
                            return Err(rc_err(915, "matuniform() matrix too large"));
                        }
                        let mut data = Vec::with_capacity(total);
                        for _ in 0..total {
                            let bits = self.rng_state.borrow_mut().next_u64();
                            data.push((bits >> 11) as f64 / ((1u64 << 53) as f64));
                        }
                        return Ok(StataMatrix::new(r as usize, c as usize, data));
                    }
                    _ => {}
                }
            }
        }
        // 10. Named matrix / e(b) / e(V) / r(...) / e(...)
        if let Some(mat) = resolve_matrix(
            trimmed,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        ) {
            return Ok(mat);
        }
        // 11. Fallback: scalar expression -> 1x1 matrix
        let env = self.scalar_env();
        let cell = evaluate(trimmed, &env)?;
        let v = crate::matrix::cell_to_mat_f64(&cell);
        Ok(StataMatrix::filled(1, 1, v))
    }

    pub(super) fn eval_matrix_slice_bound(
        &self,
        spec: &str,
        dim: usize,
        mat: &StataMatrix,
        is_row: bool,
    ) -> Result<(usize, usize), String> {
        let s = spec.trim();
        if !s.is_empty() && s.bytes().all(|b| b == b'.') {
            return Ok((0, dim.saturating_sub(1)));
        }
        // Equation slice: `"eq:"` selects all contiguous rows/columns belonging to `eq`.
        let unq = strip_quotes(s).trim();
        if let Some(eq_raw) = unq.strip_suffix(':') {
            let want = if eq_raw.is_empty() { "_" } else { eq_raw };
            let eqs = if is_row { &mat.row_eqs } else { &mat.col_eqs };
            let matches_eq = |e: &str| {
                let norm = if e.is_empty() { "_" } else { e };
                norm == want
            };
            if let Some(first) = eqs.iter().position(|e| matches_eq(e)) {
                let last = eqs.iter().rposition(|e| matches_eq(e)).unwrap_or(first);
                return Ok((first, last));
            }
            return Err(format!("matrix equation '{want}:' not found"));
        }
        if let Some(pos) = s.find("..") {
            let left = s[..pos].trim();
            let right = s[pos + 2..].trim().trim_start_matches('.');
            let start = if left.is_empty() || left == "." {
                0
            } else {
                self.resolve_single_mat_idx(left, dim, mat, is_row)?
            };
            let end = if right.is_empty() || right == "." {
                dim.saturating_sub(1)
            } else {
                self.resolve_single_mat_idx(right, dim, mat, is_row)?
            };
            return Ok((start, end));
        }
        let idx = self.resolve_single_mat_idx(s, dim, mat, is_row)?;
        Ok((idx, idx))
    }

    pub(super) fn exec_mat_capp(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let Some(colon) = main.find(':') else {
            return Err(format!("mat_capp requires ':': {rest}"));
        };
        let dest = main[..colon].trim();
        let srcs = split_names(main[colon + 1..].trim());
        if srcs.len() < 2 {
            return Err(format!("mat_capp requires two source matrices: {rest}"));
        }
        let opts = split_option_tokens(options);
        let cons_last = opts.iter().any(|o| o.eq_ignore_ascii_case("cons"));
        let mut miss_val = f64::NAN;
        for opt in &opts {
            if let Some(inner) = parse_paren_option(opt, &["miss", "missing"]) {
                let env = self.scalar_env();
                if let Ok(cell) = evaluate(inner.trim(), &env) {
                    miss_val = cell.as_number().unwrap_or(f64::NAN);
                }
            }
        }
        let a = resolve_matrix(
            &srcs[0],
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| format!("matrix '{}' not found", srcs[0]))?;
        let b = resolve_matrix(
            &srcs[1],
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| format!("matrix '{}' not found", srcs[1]))?;
        let result = StataMatrix::capp(&a, &b, miss_val, cons_last);
        self.matrices.insert(dest.to_string(), result);
        Ok(())
    }

    pub(super) fn exec_mata_inline(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        // Minimal Mata bridge for st_local / st_matrix helpers used by SSC ado-files.
        if trimmed.starts_with("estout_omitted_and_base(") {
            // Regression matrices in Dodo already exclude omitted/base columns; keep bc intact.
            return Ok(());
        }
        if trimmed.starts_with("estout_rown_hasblanks(") {
            // Check if any referenced matrix rowname contains whitespace.
            let has_blank = false;
            if let Some(inner) = trimmed
                .strip_prefix("estout_rown_hasblanks(")
                .and_then(|s| s.strip_suffix(')'))
            {
                if let Some((first, _)) = inner.split_once(',') {
                    let lname = strip_quotes(first.trim());
                    self.locals.insert(
                        lname.to_string(),
                        if has_blank { "1" } else { "0" }.to_string(),
                    );
                }
            }
            return Ok(());
        }
        if trimmed.starts_with("estout_rtfencode(") {
            return Ok(());
        }
        if let Some(inner) = trimmed
            .strip_prefix("st_local(")
            .and_then(|s| s.strip_suffix(')'))
        {
            if let Some(comma) = find_top_level_char(inner, ',') {
                let dst = strip_quotes(inner[..comma].trim()).to_string();
                let val_expr = inner[comma + 1..].trim();
                // Support subinstr(st_local("old"), from, to, .) and subinword(...)
                if let Some(sub_args) = val_expr
                    .strip_prefix("subinstr(")
                    .or_else(|| val_expr.strip_prefix("subinword("))
                    .and_then(|s| s.strip_suffix(')'))
                {
                    let word_mode = val_expr.starts_with("subinword(");
                    let parts = split_top_level_op(sub_args, ',');
                    if parts.len() >= 3 {
                        let resolve_mata_str = |s: &str| -> String {
                            let s = s.trim();
                            if let Some(arg) = s
                                .strip_prefix("st_local(")
                                .and_then(|x| x.strip_suffix(')'))
                            {
                                self.locals
                                    .get(strip_quotes(arg.trim()))
                                    .cloned()
                                    .unwrap_or_default()
                            } else {
                                strip_quotes(s).to_string()
                            }
                        };
                        let src = resolve_mata_str(parts[0]);
                        let from = resolve_mata_str(parts[1]);
                        let to = resolve_mata_str(parts[2]);
                        let out = if word_mode {
                            src.split_whitespace()
                                .map(|w| if w == from { to.as_str() } else { w })
                                .collect::<Vec<_>>()
                                .join(" ")
                        } else {
                            src.replace(&from, &to)
                        };
                        self.locals.insert(dst, out);
                        return Ok(());
                    }
                }
            }
        }
        Err(format!("mata: statement is not implemented: {trimmed}"))
    }

    pub(super) fn resolve_single_mat_idx(
        &self,
        expr: &str,
        dim: usize,
        mat: &StataMatrix,
        is_row: bool,
    ) -> Result<usize, String> {
        let env = self.scalar_env();
        let cell = evaluate(expr, &env)?;
        match cell {
            Cell::Number(n) if n >= 1.0 && (n as usize) <= dim => Ok((n as usize) - 1),
            Cell::Missing => Ok(dim.saturating_sub(1)),
            Cell::String(s) => {
                let found = if is_row {
                    mat.rownumb(&s)
                } else {
                    mat.colnumb(&s)
                };
                found.ok_or_else(|| format!("matrix stripe '{s}' not found"))
            }
            _ => Err(format!("matrix index out of range: {expr} (dim={dim})")),
        }
    }

    pub(super) fn exec_scalar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after_first) = split_word(trimmed);
        match first.to_ascii_lowercase().as_str() {
            "drop" => {
                let target = after_first.trim();
                if target == "_all" {
                    self.scalars.clear();
                } else {
                    for name in split_names(target) {
                        self.scalars.remove(&name);
                    }
                }
                Ok(())
            }
            "list" | "dir" => {
                if !quiet {
                    let mut names: Vec<_> = self.scalars.keys().cloned().collect();
                    names.sort();
                    for name in names {
                        if let Some(cell) = self.scalars.get(&name) {
                            println!("{name:>12} = {}", format_cell_for_display(cell));
                        }
                    }
                }
                Ok(())
            }
            "define" => self.define_scalar(after_first.trim()),
            _ => self.define_scalar(trimmed),
        }
    }

    pub(super) fn exec_program_cmd(&mut self, rest: &str) -> Result<(), String> {
        let (raw_sub, raw_after) = split_word(rest.trim());
        let (sub, after_owned);
        let after = if let Some(s) = raw_sub.strip_suffix(',') {
            sub = s;
            after_owned = format!(", {raw_after}");
            after_owned.as_str()
        } else {
            sub = raw_sub;
            raw_after
        };
        match sub.to_ascii_lowercase().as_str() {
            "drop" => {
                let target = after.trim();
                if target == "_all" {
                    self.programs.clear();
                    self.ado_subroutines.clear();
                    self.mixed_case_programs.clear();
                } else {
                    for name in split_names(target) {
                        let removed = self.programs.remove(&name).is_some()
                            || self.programs.remove(&name.to_ascii_lowercase()).is_some();
                        self.mixed_case_programs.remove(&name);
                        if !removed {
                            return Err(format!("program '{name}' not found"));
                        }
                    }
                }
                Ok(())
            }
            "dir" => Ok(()),
            other => Err(subcommand_err("program", other)),
        }
    }

    pub(super) fn exec_return(&mut self, rest: &str) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest.trim());
        let mut cur = main_part.trim();
        let show_all = split_option_tokens(opts_part)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("all"));
        let (mut sub, mut after) = split_word(cur);
        while matches!(
            sub.to_ascii_lowercase().as_str(),
            "hidden" | "historical" | "visible"
        ) {
            cur = after.trim();
            let pair = split_word(cur);
            sub = pair.0;
            after = pair.1;
        }
        match sub.to_ascii_lowercase().as_str() {
            "clear" => {
                if let Some(staged) = self.staged_return.as_mut() {
                    staged.clear();
                } else {
                    self.r_results.clear();
                }
                Ok(())
            }
            "list" | "li" | "lis" | "l" => {
                let mut scalars: Vec<(&String, f64)> = Vec::new();
                let mut hist_scalars: Vec<(&String, f64)> = Vec::new();
                let mut macros: Vec<(&String, &String)> = Vec::new();
                for (k, v) in &self.r_results {
                    if matches!(k.as_str(), "widthmax" | "k_max" | "N_max") {
                        if show_all {
                            if let Cell::Number(n) = v {
                                hist_scalars.push((k, *n));
                            }
                        }
                        continue;
                    }
                    match v {
                        Cell::Number(n) => scalars.push((k, *n)),
                        Cell::String(s) => macros.push((k, s)),
                        _ => {}
                    }
                }
                scalars.sort_by_key(|(k, _)| *k);
                hist_scalars.sort_by_key(|(k, _)| *k);
                macros.sort_by_key(|(k, _)| *k);
                if !scalars.is_empty() {
                    println!("\nscalars:");
                    for (k, v) in scalars {
                        println!("  r({k}) = {v}");
                    }
                }
                if !macros.is_empty() {
                    println!("\nmacros:");
                    for (k, v) in macros {
                        println!("  r({k}) : \"{v}\"");
                    }
                }
                if !self.r_matrices.is_empty() {
                    println!("\nmatrices:");
                    let mut keys: Vec<&String> = self.r_matrices.keys().collect();
                    keys.sort();
                    for k in keys {
                        let m = &self.r_matrices[k];
                        println!("  r({k}) :  {} x {}", m.rows, m.cols);
                    }
                }
                if !hist_scalars.is_empty() {
                    println!("Historical; used before Stata 12, may exist only under version control");
                    println!("scalars:");
                    for (k, v) in hist_scalars {
                        println!("  r({k}) = {v}");
                    }
                }
                Ok(())
            }
            "scalar" | "sca" => {
                let (raw_name, raw_expr) = after
                    .trim()
                    .split_once('=')
                    .ok_or_else(|| format!("return scalar '{}' requires '='", after.trim()))?;
                let name = raw_name.trim();
                let expr = raw_expr.trim();
                let env = self.scalar_env();
                let val = evaluate(expr, &env)?;
                if let Some(staged) = self.staged_return.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.r_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            "local" | "loc" | "loca" => {
                let (raw_name, val_part) = split_word(after.trim());
                let (name, colon_attached, eq_attached) = if let Some(s) = raw_name.strip_suffix(':') {
                    (s, true, false)
                } else if let Some(s) = raw_name.strip_suffix('=') {
                    (s, false, true)
                } else {
                    (raw_name, false, false)
                };
                let trimmed_val = val_part.trim();
                let s = if colon_attached {
                    self.eval_extended_macro_fn(trimmed_val)?
                } else if eq_attached {
                    let env = self.scalar_env();
                    match evaluate(trimmed_val, &env)? {
                        Cell::String(s) => s,
                        other => format_cell_for_display(&other),
                    }
                } else if let Some(ext) = trimmed_val.strip_prefix(':') {
                    self.eval_extended_macro_fn(ext.trim())?
                } else if let Some(expr) = trimmed_val.strip_prefix('=') {
                    let env = self.scalar_env();
                    match evaluate(expr.trim(), &env)? {
                        Cell::String(s) => s,
                        other => format_cell_for_display(&other),
                    }
                } else {
                    strip_quotes(trimmed_val).to_string()
                };
                let val = Cell::String(s);
                if let Some(staged) = self.staged_return.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.r_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            "matrix" | "mat" => {
                let (main, _options) = split_comma(after.trim());
                let main = main.trim();
                let (name, rhs) = if let Some((lhs, rhs)) = main.split_once('=') {
                    (lhs.trim(), rhs.trim())
                } else {
                    let (n, rem) = split_word(main);
                    if n.is_empty() {
                        return Err(format!("return matrix '{main}' requires a matrix name"));
                    }
                    let rhs = rem.trim();
                    if rhs.is_empty() {
                        (n, n)
                    } else {
                        (n, rhs)
                    }
                };
                let mat = self.eval_matrix_expr(rhs)?;
                if let Some(staged) = self.staged_r_matrices.as_mut() {
                    staged.insert(name.to_string(), mat);
                } else {
                    self.r_matrices.insert(name.to_string(), mat);
                }
                Ok(())
            }
            "add" => {
                if let Some(staged) = self.staged_return.as_mut() {
                    for (k, v) in &self.r_results {
                        staged.entry(k.clone()).or_insert_with(|| v.clone());
                    }
                }
                if let Some(staged_m) = self.staged_r_matrices.as_mut() {
                    for (k, v) in &self.r_matrices {
                        staged_m.entry(k.clone()).or_insert_with(|| v.clone());
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("return", other)),
        }
    }

    pub(super) fn exec_ereturn(&mut self, rest: &str) -> Result<(), String> {
        let mut cur = rest.trim();
        let (mut raw_sub, mut raw_after) = split_word(cur);
        while matches!(
            raw_sub.to_ascii_lowercase().as_str(),
            "hidden" | "historical" | "visible"
        ) {
            cur = raw_after.trim();
            let pair = split_word(cur);
            raw_sub = pair.0;
            raw_after = pair.1;
        }
        let (sub, after_owned);
        let after = if let Some(s) = raw_sub.strip_suffix(',') {
            sub = s;
            after_owned = format!(", {raw_after}");
            after_owned.as_str()
        } else {
            sub = raw_sub;
            raw_after
        };
        match sub.to_ascii_lowercase().as_str() {
            "post" => self.exec_ereturn_post(after),
            "repost" => self.exec_ereturn_repost(after),
            "matrix" | "mat" => self.exec_ereturn_matrix(after),
            "clear" => {
                if let Some(staged) = self.staged_ereturn.as_mut() {
                    staged.clear();
                }
                if let Some(staged_m) = self.staged_e_matrices.as_mut() {
                    staged_m.clear();
                }
                self.e_results.clear();
                self.e_matrices.clear();
                self.b_coefs = None;
                self.se_coefs = None;
                self.last_regression = None;
                self.last_me = None;
                self.last_lasso = None;
                self.last_capm = None;
                self.last_arima = None;
                self.last_arch = None;
                self.last_erm = None;
                self.clear_xt_est_state();
                self.e_sample = None;
                Ok(())
            }
            "scalar" | "sca" => {
                let (raw_name, raw_expr) = after
                    .trim()
                    .split_once('=')
                    .ok_or_else(|| format!("ereturn scalar '{}' requires '='", after.trim()))?;
                let name = raw_name.trim();
                let expr = raw_expr.trim();
                let env = self.scalar_env();
                let val = evaluate(expr, &env)?;
                // results are visible through e() immediately, as in Stata
                self.e_results.insert(name.to_string(), val.clone());
                if let Some(staged) = self.staged_ereturn.as_mut() {
                    staged.insert(name.to_string(), val);
                }
                Ok(())
            }
            "local" | "loc" | "loca" => {
                let (raw_name, val_part) = split_word(after.trim());
                let (name, colon_attached, eq_attached) = if let Some(s) = raw_name.strip_suffix(':') {
                    (s, true, false)
                } else if let Some(s) = raw_name.strip_suffix('=') {
                    (s, false, true)
                } else {
                    (raw_name, false, false)
                };
                let trimmed_val = val_part.trim();
                let s = if colon_attached {
                    self.eval_extended_macro_fn(trimmed_val)?
                } else if eq_attached {
                    let env = self.scalar_env();
                    match evaluate(trimmed_val, &env)? {
                        Cell::String(s) => s,
                        other => format_cell_for_display(&other),
                    }
                } else if let Some(ext) = trimmed_val.strip_prefix(':') {
                    self.eval_extended_macro_fn(ext.trim())?
                } else if let Some(expr) = trimmed_val.strip_prefix('=') {
                    let env = self.scalar_env();
                    match evaluate(expr.trim(), &env)? {
                        Cell::String(s) => s,
                        other => format_cell_for_display(&other),
                    }
                } else {
                    strip_quotes(trimmed_val).to_string()
                };
                let val = Cell::String(s);
                self.e_results.insert(name.to_string(), val.clone());
                if let Some(staged) = self.staged_ereturn.as_mut() {
                    staged.insert(name.to_string(), val);
                }
                Ok(())
            }
            "display" | "displ" | "disp" | "dis" | "di" => {
                if !self.options.quiet {
                    if let (Some(b), Some(v)) = (
                        resolve_matrix(
                            "e(b)",
                            &self.matrices,
                            &self.r_matrices,
                            &self.e_matrices,
                            self.last_regression.as_ref(),
                        ),
                        resolve_matrix(
                            "e(V)",
                            &self.matrices,
                            &self.r_matrices,
                            &self.e_matrices,
                            self.last_regression.as_ref(),
                        ),
                    ) {
                        let zcrit = crate::regression::normal_inv_cdf(
                            1.0 - (1.0 - self.level / 100.0) / 2.0,
                        );
                        println!(
                            "{:>14} | {:>10} {:>10} {:>7} {:>6}   [{:.0}% conf. interval]",
                            "", "Coef.", "Std. err.", "z", "P>|z|", self.level
                        );
                        for j in 0..b.cols {
                            let cname = b
                                .col_names
                                .get(j)
                                .cloned()
                                .unwrap_or_else(|| format!("c{}", j + 1));
                            let coef = b.get(0, j);
                            let var = if j < v.rows && j < v.cols {
                                v.get(j, j)
                            } else {
                                f64::NAN
                            };
                            let se = if var >= 0.0 { var.sqrt() } else { f64::NAN };
                            let z = if se > 0.0 { coef / se } else { f64::NAN };
                            let p = if z.is_finite() {
                                2.0 * (1.0 - crate::regression::normal_cdf(z.abs()))
                            } else {
                                f64::NAN
                            };
                            let lo = coef - zcrit * se;
                            let hi = coef + zcrit * se;
                            println!(
                                "{cname:>14} | {coef:>10.6} {se:>10.6} {z:>7.2} {p:>6.3}   {lo:>10.6} {hi:>10.6}"
                            );
                        }
                    }
                }
                Ok(())
            }
            "list" | "li" | "lis" | "l" => {
                if !self.options.quiet {
                    let mut scalars: Vec<(&String, f64)> = self
                        .e_results
                        .iter()
                        .filter_map(|(k, v)| v.as_number().map(|n| (k, n)))
                        .collect();
                    scalars.sort_by_key(|(k, _)| k.as_str());
                    if !scalars.is_empty() {
                        println!("\nscalars:");
                        for (k, v) in scalars {
                            println!("  e({k}) = {}", format_stata_number(v));
                        }
                    }
                    let mut macros: Vec<(&String, &String)> = self
                        .e_results
                        .iter()
                        .filter_map(|(k, v)| match v {
                            Cell::String(s) => Some((k, s)),
                            _ => None,
                        })
                        .collect();
                    macros.sort_by_key(|(k, _)| k.as_str());
                    if !macros.is_empty() {
                        println!("\nmacros:");
                        for (k, v) in macros {
                            println!("  e({k}) : \"{v}\"");
                        }
                    }
                    let mut mats: Vec<(String, usize, usize)> = self
                        .e_matrices
                        .iter()
                        .map(|(k, m)| (k.clone(), m.rows, m.cols))
                        .collect();
                    if let Some(reg) = self.last_regression.as_ref() {
                        if !self.e_matrices.contains_key("b") {
                            let m = StataMatrix::from_regression_b(reg);
                            mats.push(("b".to_string(), m.rows, m.cols));
                        }
                        if !self.e_matrices.contains_key("V") {
                            let m = StataMatrix::from_regression_v(reg);
                            mats.push(("V".to_string(), m.rows, m.cols));
                        }
                    }
                    mats.sort_by(|a, b| a.0.cmp(&b.0));
                    if !mats.is_empty() {
                        println!("\nmatrices:");
                        for (k, r, c) in mats {
                            println!("  e({k}) :  {r} x {c}");
                        }
                    }
                    if self.last_regression.is_some() || self.e_sample.is_some() {
                        println!("\nfunctions:");
                        println!("  e(sample)");
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("ereturn", other)),
        }
    }

    pub(super) fn exec_sreturn(&mut self, rest: &str) -> Result<(), String> {
        let (raw_sub, raw_after) = split_word(rest.trim());
        let (sub, after_owned);
        let after = if let Some((s, o)) = raw_sub.split_once(',') {
            sub = s;
            after_owned = format!(", {o}{raw_after}");
            after_owned.as_str()
        } else {
            sub = raw_sub;
            raw_after
        };
        match sub.to_ascii_lowercase().as_str() {
            "clear" => {
                self.s_results.clear();
                if let Some(staged) = self.staged_sreturn.as_mut() {
                    staged.clear();
                }
                Ok(())
            }
            "list" | "li" | "lis" => {
                let (_, opts_part) = split_comma(after.trim());
                let opts = split_option_tokens(opts_part);
                if let Some(opt) = opts.first() {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
                if !self.options.quiet && !self.s_results.is_empty() {
                    println!("macros:");
                    let mut keys: Vec<&String> = self.s_results.keys().collect();
                    keys.sort();
                    for k in keys {
                        println!(
                            "  s({k}) : \"{}\"",
                            format_cell_for_display(&self.s_results[k])
                        );
                    }
                }
                Ok(())
            }
            "local" | "loc" | "loca" => {
                let (raw_name, val_part) = split_word(after.trim());
                let (name, colon_attached, eq_attached) = if let Some(s) = raw_name.strip_suffix(':') {
                    (s, true, false)
                } else if let Some(s) = raw_name.strip_suffix('=') {
                    (s, false, true)
                } else {
                    (raw_name, false, false)
                };
                let trimmed_val = val_part.trim();
                let s = if colon_attached {
                    self.eval_extended_macro_fn(trimmed_val)?
                } else if eq_attached {
                    let env = self.scalar_env();
                    match evaluate(trimmed_val, &env)? {
                        Cell::String(s) => s,
                        other => format_cell_for_display(&other),
                    }
                } else if let Some(ext) = trimmed_val.strip_prefix(':') {
                    self.eval_extended_macro_fn(ext.trim())?
                } else if let Some(expr) = trimmed_val.strip_prefix('=') {
                    let env = self.scalar_env();
                    match evaluate(expr.trim(), &env)? {
                        Cell::String(s) => s,
                        other => format_cell_for_display(&other),
                    }
                } else {
                    strip_quotes(trimmed_val).to_string()
                };
                let val = Cell::String(s);
                self.s_results.insert(name.to_string(), val);
                Ok(())
            }
            other => Err(subcommand_err("sreturn", other)),
        }
    }

    pub(super) fn exec_syntax(&mut self, spec: &str) -> Result<(), String> {
        let raw_args = self
            .locals
            .get("0")
            .cloned()
            .or_else(|| self.program_raw_args.clone())
            .ok_or_else(|| "syntax may only be used inside a program".to_string())?;
        let (spec_main, spec_opts) = split_syntax_comma(spec);
        let (arg_main, arg_opts) = split_comma(&raw_args);

        // Parse main spec tokens: varlist / [varlist] / varname / [varname] / namelist / [namelist] / name / [name] / anything / [anything] / [if] / [in]
        let mut allow_if = false;
        let mut if_no_keyword = false;
        let mut allow_in = false;
        let mut in_no_keyword = false;
        let mut allow_using = false;
        let mut using_no_keyword = false;
        let mut require_using = false;
        let mut main_kind: Option<(&str, bool, bool)> = None; // (kind, optional, default_none)
        let mut main_local_name: Option<String> = None;
        let mut main_min: Option<usize> = None;
        let mut main_max: Option<usize> = None;
        let parse_main_parens = |spec_str: &str| -> (Option<usize>, Option<usize>, Option<String>) {
            let mut mn = None;
            let mut mx = None;
            let mut lname = None;
            if let (Some(l), Some(r)) = (spec_str.find('('), spec_str.rfind(')')) {
                for tok in spec_str[l + 1..r].split_whitespace() {
                    let low = tok.to_ascii_lowercase();
                    if let Some(v) = low.strip_prefix("min=") {
                        mn = v.parse::<usize>().ok();
                    } else if let Some(v) = low.strip_prefix("max=") {
                        mx = v.parse::<usize>().ok();
                    } else if low.starts_with("name=") {
                        let raw_n = &tok[5..];
                        if !raw_n.is_empty() {
                            lname = Some(raw_n.to_string());
                        }
                    }
                }
            }
            (mn, mx, lname)
        };
        let mut weight_types: Vec<String> = Vec::new();
        let mut weight_slash = false;
        let mut allow_eq_exp = false;
        let mut eq_exp_slash = false;
        let mut main_allow_fv_ts = false;
        let mut main_require_str = false;
        let mut main_require_num = false;
        let mut main_generate = false;
        // Merge standalone parenthesized modifiers onto the preceding token so
        // `syntax varlist (fv ts)` parses identically to `syntax varlist(fv ts)`.
        let mut merged_tokens: Vec<String> = Vec::new();
        for tok in split_syntax_tokens(spec_main) {
            let trimmed = tok.trim();
            if trimmed.starts_with('(') && trimmed.ends_with(')') {
                if let Some(prev) = merged_tokens.last_mut() {
                    prev.push_str(trimmed);
                    continue;
                }
            }
            merged_tokens.push(tok);
        }
        for tok in merged_tokens {
            let trimmed = tok.trim();
            let (opt, inner) = if trimmed.starts_with('[') && trimmed.ends_with(']') {
                (true, trimmed[1..trimmed.len() - 1].trim())
            } else {
                (false, trimmed)
            };
            let lower = inner.to_ascii_lowercase();
            if lower == "if" || lower == "if/" {
                allow_if = true;
                if_no_keyword = lower == "if/";
            } else if lower == "in" || lower == "in/" {
                allow_in = true;
                in_no_keyword = lower == "in/";
            } else if lower == "=exp" || lower == "=/exp" || lower == "=" || lower == "/exp" || lower == "exp" {
                allow_eq_exp = true;
                if lower.contains('/') {
                    eq_exp_slash = true;
                }
            } else if lower == "using" || lower == "using/" {
                allow_using = true;
                using_no_keyword = lower == "using/";
                require_using = !opt;
            } else if is_weight_spec(&lower) {
                weight_slash = lower.ends_with('/');
                for w in lower.trim_end_matches('/').split_whitespace() {
                    let canon = match w {
                        "aw" | "aweight" => "aweight",
                        "fw" | "fweight" => "fweight",
                        "pw" | "pweight" => "pweight",
                        _ => "iweight",
                    };
                    weight_types.push(canon.to_string());
                }
            } else if lower.starts_with("newvarlist") {
                let (mn, mx, lname) = parse_main_parens(inner);
                main_min = mn;
                main_max = mx;
                main_local_name = lname;
                if let (Some(lp), Some(rp)) = (lower.find('('), lower.rfind(')')) {
                    for w in lower[lp + 1..rp].split_whitespace() {
                        if matches!(w, "gen" | "gene" | "gener" | "genera" | "generat" | "generate") {
                            main_generate = true;
                        }
                    }
                }
                main_kind = Some(("newvarlist", opt, true));
            } else if lower.starts_with("newvarname") {
                let (_, _, lname) = parse_main_parens(inner);
                main_local_name = lname;
                if let (Some(lp), Some(rp)) = (lower.find('('), lower.rfind(')')) {
                    for w in lower[lp + 1..rp].split_whitespace() {
                        if matches!(w, "gen" | "gene" | "gener" | "genera" | "generat" | "generate") {
                            main_generate = true;
                        }
                    }
                }
                main_kind = Some(("newvarname", opt, true));
            } else if lower.starts_with("varlist") {
                let default_none = lower.contains("default=none");
                if let (Some(lp), Some(rp)) = (lower.find('('), lower.rfind(')')) {
                    for w in lower[lp + 1..rp].split_whitespace() {
                        if matches!(w, "fv" | "ts") {
                            main_allow_fv_ts = true;
                        } else if matches!(w, "str" | "string") {
                            main_require_str = true;
                        } else if matches!(w, "num" | "numeric") {
                            main_require_num = true;
                        }
                    }
                }
                let (mn, mx, lname) = parse_main_parens(inner);
                main_min = mn;
                main_max = mx;
                main_local_name = lname;
                main_kind = Some(("varlist", opt, default_none));
            } else if lower.starts_with("varname") {
                if let (Some(lp), Some(rp)) = (lower.find('('), lower.rfind(')')) {
                    for w in lower[lp + 1..rp].split_whitespace() {
                        if matches!(w, "fv" | "ts") {
                            main_allow_fv_ts = true;
                        } else if matches!(w, "str" | "string") {
                            main_require_str = true;
                        } else if matches!(w, "num" | "numeric") {
                            main_require_num = true;
                        }
                    }
                }
                let (_, _, lname) = parse_main_parens(inner);
                main_local_name = lname;
                main_kind = Some(("varname", opt, true));
            } else if lower.starts_with("namelist") {
                let (mn, mx, lname) = parse_main_parens(inner);
                main_min = mn;
                main_max = mx;
                main_local_name = lname;
                main_kind = Some(("namelist", opt, true));
            } else if lower == "name" || lower.starts_with("name(") {
                let (_, _, lname) = parse_main_parens(inner);
                main_local_name = lname;
                main_kind = Some(("name", opt, true));
            } else if lower.starts_with("anything") {
                let (_, _, lname) = parse_main_parens(inner);
                main_local_name = lname;
                main_kind = Some(("anything", opt, true));
            }
        }

        let (arg_main_no_using, using_clause): (String, Option<String>) = if allow_using {
            let (before, u_opt) = split_optional_using(arg_main);
            if let Some(u_raw) = u_opt {
                let ut = u_raw.trim();
                let (fname, trailing) = if let Some(rest_q) = ut.strip_prefix('"') {
                    if let Some(end_q) = rest_q.find('"') {
                        (&rest_q[..end_q], rest_q[end_q + 1..].trim())
                    } else {
                        (strip_quotes(ut), "")
                    }
                } else {
                    let (f, r) = split_word(ut);
                    (f, r.trim())
                };
                let combined = if trailing.is_empty() {
                    before.trim().to_string()
                } else if before.trim().is_empty() {
                    trailing.to_string()
                } else {
                    format!("{} {}", before.trim(), trailing)
                };
                (combined, Some(fname.to_string()))
            } else {
                (before.trim().to_string(), None)
            }
        } else {
            (arg_main.trim().to_string(), None)
        };
        if require_using && using_clause.is_none() {
            return Err("using required".to_string());
        }
        let mut arg_main_no_using = arg_main_no_using;
        if !weight_types.is_empty() {
            let mut wtype = String::new();
            let mut wexp = String::new();
            if let (Some(open), Some(close)) = (arg_main_no_using.find('['), arg_main_no_using.find(']')) {
                if close > open {
                    let inside = arg_main_no_using[open + 1..close].trim().to_string();
                    if let Some(eq) = inside.find('=') {
                        let tname = inside[..eq].trim().to_ascii_lowercase();
                        let e = inside[eq + 1..].trim();
                        let canon = match tname.as_str() {
                            "aw" | "aweight" => "aweight",
                            "fw" | "fweight" => "fweight",
                            "pw" | "pweight" => "pweight",
                            "iw" | "iweight" => "iweight",
                            "w" | "weight" | "" => "",
                            other => return Err(rc_err(101, format!("{other} weights not allowed"))),
                        };
                        let ctype = if canon.is_empty() { weight_types[0].clone() } else { canon.to_string() };
                        if !weight_types.contains(&ctype) {
                            return Err(rc_err(101, format!("{ctype}s not allowed")));
                        }
                        wtype = ctype;
                        wexp = if weight_slash { e.to_string() } else { format!("= {e}") };
                    }
                    arg_main_no_using.replace_range(open..=close, "");
                }
            }
            self.locals.insert("weight".to_string(), wtype);
            self.locals.insert("exp".to_string(), wexp);
        }
        if allow_using {
            let uval = using_clause
                .as_deref()
                .map(|u| {
                    let unq = strip_quotes(u);
                    if using_no_keyword {
                        unq.to_string()
                    } else if unq.contains(char::is_whitespace) {
                        format!("using \"{unq}\"")
                    } else {
                        format!("using {unq}")
                    }
                })
                .unwrap_or_default();
            self.locals.insert("using".to_string(), uval);
        }

        let (arg_body, qualifiers) = if allow_if || allow_in {
            split_qualifiers(&arg_main_no_using)?
        } else {
            (arg_main_no_using.trim().to_string(), Qualifiers::default())
        };
        if qualifiers.condition.is_some() && !allow_if {
            return Err("if not allowed".to_string());
        }
        if qualifiers.in_range.is_some() && !allow_in {
            return Err("in not allowed".to_string());
        }
        if allow_if {
            let if_val = qualifiers
                .condition
                .map(|c| if if_no_keyword { c } else { format!("if {c}") })
                .unwrap_or_default();
            self.locals.insert("if".to_string(), if_val);
        }
        if allow_in {
            let in_val = qualifiers
                .in_range
                .map(|r| if in_no_keyword { r } else { format!("in {r}") })
                .unwrap_or_default();
            self.locals.insert("in".to_string(), in_val);
        }

        let arg_body = if allow_eq_exp {
            if let Some((lhs, rhs)) = arg_body.split_once('=') {
                let rhs_t = rhs.trim();
                // Strip a single outer pair of parens when `=/exp` comes from `egen` (`= (expr)`).
                let cleaned_rhs = if rhs_t.starts_with('(') && rhs_t.ends_with(')') {
                    let inner_r = &rhs_t[1..rhs_t.len() - 1];
                    let mut depth = 0i32;
                    let mut balanced = true;
                    for ch in inner_r.chars() {
                        match ch {
                            '(' => depth += 1,
                            ')' => {
                                depth -= 1;
                                if depth < 0 {
                                    balanced = false;
                                    break;
                                }
                            }
                            _ => {}
                        }
                    }
                    if balanced && depth == 0 {
                        inner_r.trim()
                    } else {
                        rhs_t
                    }
                } else {
                    rhs_t
                };
                let exp_val = if eq_exp_slash {
                    cleaned_rhs.to_string()
                } else {
                    format!("= {cleaned_rhs}")
                };
                self.locals.insert("exp".to_string(), exp_val);
                lhs.trim().to_string()
            } else {
                self.locals.insert("exp".to_string(), String::new());
                arg_body
            }
        } else {
            arg_body
        };

        if let Some((kind, optional, default_none)) = main_kind {
            let body = arg_body.trim();
            match kind {
                "newvarlist" | "newvarname" => {
                    if body.is_empty() {
                        if !optional {
                            return Err(rc_err(100, format!("{kind} required")));
                        }
                        self.locals.insert("varlist".to_string(), String::new());
                        self.locals.insert("typlist".to_string(), String::new());
                    } else {
                        let toks = split_names(body);
                        let mut types = Vec::new();
                        let mut vars = Vec::new();
                        let mut cur_type = "float".to_string();
                        for tok in toks {
                            let low = tok.to_ascii_lowercase();
                            let is_type = matches!(
                                low.as_str(),
                                "byte" | "int" | "long" | "float" | "double" | "strl"
                            ) || (low.starts_with("str")
                                && low.len() > 3
                                && low[3..].chars().all(|c| c.is_ascii_digit()));
                            if is_type {
                                cur_type = tok;
                            } else {
                                types.push(cur_type.clone());
                                vars.push(tok);
                            }
                        }
                        if vars.is_empty() && !optional {
                            return Err(rc_err(100, format!("{kind} required")));
                        }
                        if kind == "newvarname" && vars.len() > 1 {
                            return Err(rc_err(103, "too many variables specified for newvarname"));
                        }
                        if let Some(mn) = main_min {
                            if vars.len() < mn {
                                return Err(rc_err(102, "too few variables specified"));
                            }
                        }
                        if let Some(mx) = main_max {
                            if vars.len() > mx {
                                return Err(rc_err(103, "too many variables specified"));
                            }
                        }
                        if main_generate {
                            let ds = self
                                .dataset
                                .as_mut()
                                .ok_or_else(|| "no data in memory".to_string())?;
                            let n = ds.row_count();
                            for (vname, vty) in vars.iter().zip(types.iter()) {
                                let low_ty = vty.to_ascii_lowercase();
                                let stype = match low_ty.as_str() {
                                    "byte" => VariableType::Byte,
                                    "int" => VariableType::Int,
                                    "long" => VariableType::Long,
                                    "double" => VariableType::Double,
                                    "strl" => VariableType::LongString,
                                    s if s.starts_with("str") => {
                                        let w = s[3..].parse::<u16>().unwrap_or(1).max(1);
                                        VariableType::FixedString(w)
                                    }
                                    _ => VariableType::Float,
                                };
                                let fill = if matches!(
                                    stype,
                                    VariableType::FixedString(_) | VariableType::LongString
                                ) {
                                    Cell::String(String::new())
                                } else {
                                    Cell::Missing
                                };
                                ds.add_variable(vname.clone(), stype, vec![fill; n])?;
                            }
                        }
                        self.locals.insert("varlist".to_string(), vars.join(" "));
                        self.locals.insert("typlist".to_string(), types.join(" "));
                    }
                }
                "varlist" | "varname" => {
                    if body.is_empty() && optional && default_none && self.dataset.is_none() {
                        self.locals.insert("varlist".to_string(), String::new());
                    } else {
                        let dataset = self
                            .dataset
                            .as_ref()
                            .ok_or_else(|| "no data in memory".to_string())?;
                        let vars: Vec<String> = if body.is_empty() {
                        if !optional {
                            return Err(format!("{kind} required"));
                        } else if default_none {
                            Vec::new()
                        } else {
                            dataset.variables.iter().map(|v| v.name.clone()).collect()
                        }
                    } else if main_allow_fv_ts {
                        expand_fv_ts_varlist(dataset, body, main_require_num, main_require_str)?
                    } else {
                        let cols = expand_varlist_columns(dataset, body)?;
                        for &c in &cols {
                            let is_str = matches!(
                                dataset.variables[c].storage_type,
                                VariableType::FixedString(_) | VariableType::LongString
                            );
                            if main_require_str && !is_str {
                                return Err(rc_err(
                                    109,
                                    format!("string variable required: {}", dataset.variables[c].name),
                                ));
                            }
                            if main_require_num && is_str {
                                return Err(rc_err(
                                    109,
                                    format!("numeric variable required: {}", dataset.variables[c].name),
                                ));
                            }
                        }
                        cols.into_iter()
                            .map(|c| dataset.variables[c].name.clone())
                            .collect()
                    };
                    if kind == "varname" && vars.len() > 1 {
                        return Err(rc_err(103, "too many variables specified for varname"));
                    }
                    if !vars.is_empty() || !optional {
                        if let Some(mn) = main_min {
                            if vars.len() < mn {
                                return Err(rc_err(102, "too few variables specified"));
                            }
                        }
                    }
                    if let Some(mx) = main_max {
                        if vars.len() > mx {
                            return Err(rc_err(103, "too many variables specified"));
                        }
                    }
                    self.locals.insert("varlist".to_string(), vars.join(" "));
                    }
                }
                "namelist" | "name" => {
                    if body.is_empty() && !optional {
                        return Err(rc_err(100, format!("{kind} required")));
                    }
                    let names = split_names(body);
                    if kind == "name" && names.len() > 1 {
                        return Err(rc_err(103, "too many names specified for name"));
                    }
                    if !names.is_empty() || !optional {
                        if let Some(mn) = main_min {
                            if names.len() < mn {
                                return Err(rc_err(102, "too few names specified"));
                            }
                        }
                    }
                    if let Some(mx) = main_max {
                        if names.len() > mx {
                            return Err(rc_err(103, "too many names specified"));
                        }
                    }
                    let lname = main_local_name.unwrap_or_else(|| "namelist".to_string());
                    self.locals.insert(lname, names.join(" "));
                }
                "anything" => {
                    if body.is_empty() && !optional {
                        return Err("argument required".to_string());
                    }
                    let lname = main_local_name.unwrap_or_else(|| "anything".to_string());
                    self.locals.insert(lname, body.to_string());
                }
                _ => {}
            }
        }

        // Parse option specifications: required options outside [...], optional inside [...]
        let starts_optional = spec_main.trim_end().ends_with('[');
        let (opt_specs, allow_star) = parse_syntax_option_specs(spec_opts, starts_optional)?;
        let mut provided: HashMap<String, Option<String>> = HashMap::new();
        let mut extra_opts: Vec<String> = Vec::new();
        for tok in split_option_tokens(arg_opts) {
            let (raw_name, raw_val) = if let Some(open) = tok.find('(') {
                if !tok.ends_with(')') {
                    return Err(format!("unclosed option parenthesis: {tok}"));
                }
                (
                    tok[..open].trim().to_ascii_lowercase(),
                    Some(tok[open + 1..tok.len() - 1].trim().to_string()),
                )
            } else {
                (tok.trim().to_ascii_lowercase(), None)
            };
            let matched = opt_specs
                .iter()
                .find(|s| {
                    s.arg_kind.is_some() == raw_val.is_some()
                        && raw_name.len() >= s.min_abbrev
                        && s.full_lower.starts_with(&raw_name)
                })
                .or_else(|| {
                    if allow_star {
                        None
                    } else {
                        opt_specs.iter().find(|s| {
                            raw_name.len() >= s.min_abbrev && s.full_lower.starts_with(&raw_name)
                        })
                    }
                });
            let Some(spec_entry) = matched else {
                if allow_star {
                    extra_opts.push(tok);
                    continue;
                }
                return Err(format!("option {raw_name} not allowed"));
            };
            provided.insert(spec_entry.full_lower.clone(), raw_val);
        }
        if allow_star {
            self.locals
                .insert("options".to_string(), extra_opts.join(" "));
        }

        for spec_entry in &opt_specs {
            if let Some(val_opt) = provided.get(&spec_entry.full_lower) {
                if let Some(ref arg_kind) = spec_entry.arg_kind {
                    let raw = val_opt.as_deref().ok_or_else(|| {
                        format!("option {}() requires an argument", spec_entry.full_lower)
                    })?;
                    let validated = match arg_kind.as_str() {
                        "integer" | "int" => {
                            let n: i64 = raw.parse().map_err(|_| {
                                format!("option {}() requires an integer", spec_entry.full_lower)
                            })?;
                            n.to_string()
                        }
                        "real" | "cilevel" => {
                            let trimmed_raw = raw.trim();
                            if trimmed_raw == "."
                                || (trimmed_raw.len() == 2
                                    && trimmed_raw.starts_with('.')
                                    && trimmed_raw
                                        .chars()
                                        .nth(1)
                                        .is_some_and(|c| c.is_ascii_lowercase()))
                            {
                                trimmed_raw.to_string()
                            } else {
                                let x: f64 = trimmed_raw.parse().map_err(|_| {
                                    format!("option {}() requires a real number", spec_entry.full_lower)
                                })?;
                                format_stata_number(x)
                            }
                        }
                        "varname" => {
                            if raw.trim().is_empty() && !spec_entry.required {
                                String::new()
                            } else {
                                let ds = self
                                    .dataset
                                    .as_ref()
                                    .ok_or_else(|| "no data in memory".to_string())?;
                                let col = ds.column_index(raw)?;
                                ds.variables[col].name.clone()
                            }
                        }
                        "varlist" => {
                            if raw.trim().is_empty() && !spec_entry.required {
                                String::new()
                            } else {
                                let ds = self
                                    .dataset
                                    .as_ref()
                                    .ok_or_else(|| "no data in memory".to_string())?;
                                let cols = expand_varlist_columns(ds, raw)?;
                                cols.into_iter()
                                    .map(|c| ds.variables[c].name.clone())
                                    .collect::<Vec<_>>()
                                    .join(" ")
                            }
                        }
                        "varlist_fv" | "varname_fv" => {
                            if raw.trim().is_empty() && !spec_entry.required {
                                String::new()
                            } else {
                                let ds = self
                                    .dataset
                                    .as_ref()
                                    .ok_or_else(|| "no data in memory".to_string())?;
                                let vars = expand_fv_ts_varlist(ds, raw, false, false)?;
                                vars.join(" ")
                            }
                        }
                        "numlist" | "numlist_sort" | "numlist_miss" | "numlist_miss_sort" => {
                            if raw.trim().is_empty() && !spec_entry.required {
                                String::new()
                            } else {
                                let k = spec_entry.arg_kind.as_deref().unwrap_or("");
                                let allow_miss = k == "numlist_miss" || k == "numlist_miss_sort";
                                let do_sort = k == "numlist_sort" || k == "numlist_miss_sort";
                                let mut items = parse_numlist_with_missing(raw.trim(), allow_miss)?;
                                if do_sort {
                                    items.sort_by(|a, b| {
                                        let fa = a.parse::<f64>().unwrap_or(f64::INFINITY);
                                        let fb = b.parse::<f64>().unwrap_or(f64::INFINITY);
                                        fa.total_cmp(&fb)
                                    });
                                }
                                items.join(" ")
                            }
                        }
                        "passthru" => {
                            if raw.trim().is_empty() && !spec_entry.required {
                                String::new()
                            } else {
                                format!("{}({raw})", spec_entry.local_name)
                            }
                        }
                        "string_asis" => raw.to_string(),
                        _ => strip_quotes(raw).to_string(),
                    };
                    self.locals
                        .insert(spec_entry.local_name.clone(), validated);
                } else {
                    self.locals
                        .insert(spec_entry.local_name.clone(), spec_entry.full_lower.clone());
                }
            } else if spec_entry.required {
                return Err(format!("option {}() required", spec_entry.full_lower));
            } else {
                let default_val = spec_entry.default.clone().unwrap_or_default();
                self.locals
                    .insert(spec_entry.local_name.clone(), default_val);
            }
        }
        Ok(())
    }

    pub(super) fn call_user_program(
        &mut self,
        prog: &UserProgram,
        arg_str: &str,
        quiet: bool,
    ) -> Result<Flow, String> {
        if self.depth >= MAX_NESTING_DEPTH {
            return Err(format!("program call nesting limit ({MAX_NESTING_DEPTH}) exceeded"));
        }
        self.depth += 1;
        let saved_locals = std::mem::take(&mut self.locals);
        self.caller_locals_stack.push(saved_locals);
        let saved_quiet = self.options.quiet;
        let saved_active_version = self.active_version;
        let saved_caller_version = self.caller_version;
        self.caller_version = saved_active_version;
        let saved_staged_r = self.staged_return.take();
        let saved_staged_rm = self.staged_r_matrices.take();
        let saved_staged_e = self.staged_ereturn.take();
        let saved_staged_em = self.staged_e_matrices.take();
        let saved_staged_s = self.staged_sreturn.take();
        let saved_raw_args = self.program_raw_args.replace(arg_str.trim().to_string());
        let preserve_depth = self.preserves.len();
        let saved_sort_preserve = if prog.sortpreserve {
            self.dataset.as_mut().map(|ds| ds.push_sort_preserve())
        } else {
            None
        };
        self.program_tempvars.push(Vec::new());
        self.program_tempnames.push(Vec::new());
        self.held_restore_stack.push(Vec::new());
        if prog.sortpreserve {
            if let Some(n) = self.dataset.as_ref().map(|ds| ds.row_count()) {
                self.temp_counter += 1;
                let si_name = format!("__{:06}", self.temp_counter);
                let vals: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
                if let Some(ds) = self.dataset.as_mut() {
                    let _ = ds.add_variable(si_name.clone(), VariableType::Long, vals);
                }
                if let Some(frame_vars) = self.program_tempvars.last_mut() {
                    frame_vars.push(si_name.clone());
                }
                self.locals.insert("_sortindex".to_string(), si_name);
            }
        }
        self.active_ado_ns.push(prog.ado_namespace.clone());
        self.options.quiet = quiet || self.options.quiet;
        if prog.rclass {
            self.staged_return = Some(HashMap::new());
            self.staged_r_matrices = Some(HashMap::new());
        }
        if prog.eclass {
            self.staged_ereturn = Some(HashMap::new());
            self.staged_e_matrices = Some(HashMap::new());
        }
        if prog.sclass {
            self.staged_sreturn = Some(HashMap::new());
        }

        self.locals.insert("0".to_string(), arg_str.trim().to_string());
        for (i, tok) in split_quoted_tokens(arg_str.trim()).into_iter().enumerate() {
            self.locals.insert((i + 1).to_string(), tok);
        }

        let exec_res = self.exec_block(&prog.body);

        // Stata auto-restores any preserve created inside a program unless cancelled by `restore, not`.
        while self.preserves.len() > preserve_depth {
            if let Some((dataset, svy_design)) = self.preserves.pop() {
                self.dataset = dataset;
                self.svy_design = svy_design;
            }
        }

        // Stata automatically unholds `_estimates hold ..., restore` when the program exits.
        if let Some(held_names) = self.held_restore_stack.pop() {
            for hname in held_names.into_iter().rev() {
                if let Some(snap_opt) = self.held_eclass.remove(&hname) {
                    self.held_estimates.remove(&hname);
                    if let Some(snap) = snap_opt {
                        self.restore_eclass(snap);
                    } else {
                        self.last_regression = None;
                        self.last_lasso = None;
                        self.last_erm = None;
                        self.spatial.last_model = None;
                        self.e_results.clear();
                        self.e_matrices.clear();
                        self.b_coefs = None;
                        self.se_coefs = None;
                    }
                }
            }
        }

        // Stata automatically drops tempvars created by a program when it exits.
        if let Some(tvs) = self.program_tempvars.pop() {
            if let Some(ds) = self.dataset.as_mut() {
                for tv in tvs {
                    let _ = ds.drop_variable(&tv);
                }
            }
        }
        // Stata automatically drops tempname scalars/matrices created by a program when it exits.
        if let Some(tns) = self.program_tempnames.pop() {
            for tn in tns {
                self.scalars.remove(&tn);
                self.matrices.remove(&tn);
            }
        }
        if let Some(saved_so) = saved_sort_preserve {
            if let Some(ds) = self.dataset.as_mut() {
                ds.pop_sort_preserve(saved_so);
            }
        }

        self.active_ado_ns.pop();
        self.options.quiet = saved_quiet;
        self.active_version = saved_active_version;
        self.caller_version = saved_caller_version;
        self.locals = self.caller_locals_stack.pop().unwrap_or_default();
        self.depth -= 1;
        self.program_raw_args = saved_raw_args;
        let finished_r = self.staged_return.take();
        let finished_rm = self.staged_r_matrices.take();
        let finished_e = self.staged_ereturn.take();
        let finished_em = self.staged_e_matrices.take();
        let finished_s = self.staged_sreturn.take();
        self.staged_return = saved_staged_r;
        self.staged_r_matrices = saved_staged_rm;
        self.staged_ereturn = saved_staged_e;
        self.staged_e_matrices = saved_staged_em;
        self.staged_sreturn = saved_staged_s;

        if prog.rclass {
            if exec_res.is_ok() {
                if let Some(map) = finished_r {
                    self.r_results = map;
                }
                if let Some(map) = finished_rm {
                    self.r_matrices = map;
                }
            } else {
                // In Stata, `r()` items already stored via `return local/scalar`
                // before an error exit (e.g., `cap metan` checking `r(metan_version)`)
                // remain available to the caller.
                if let Some(map) = finished_r {
                    if !map.is_empty() {
                        self.r_results.extend(map);
                    }
                }
                if let Some(map) = finished_rm {
                    if !map.is_empty() {
                        self.r_matrices.extend(map);
                    }
                }
            }
        }
        if exec_res.is_ok() {
            if prog.eclass {
                if let Some(map) = finished_e {
                    if !map.is_empty() {
                        self.e_results.extend(map);
                    }
                }
                if let Some(map) = finished_em {
                    if !map.is_empty() {
                        self.e_matrices.extend(map);
                    }
                }
            }
            if prog.sclass {
                if let Some(map) = finished_s {
                    if !map.is_empty() {
                        self.s_results.extend(map);
                    }
                }
            }
        }
        match exec_res? {
            Flow::Normal | Flow::Exit(0) => Ok(Flow::Normal),
            Flow::Exit(code) => Err(rc_err(code, format!("program exited with status {code}"))),
            other => Ok(other),
        }
    }

    pub(super) fn define_scalar(&mut self, assignment: &str) -> Result<(), String> {
        let trimmed = assignment.trim();
        let Some(eq_pos) = trimmed.find('=') else {
            return Err(format!("scalar '{trimmed}' requires '='"));
        };
        let name = trimmed[..eq_pos].trim();
        if name.is_empty() {
            return Err("scalar requires a name".to_string());
        }
        let expr = trimmed[eq_pos + 1..].trim();
        let env = self.scalar_env();
        let val = evaluate(expr, &env)?;
        self.scalars.insert(name.to_string(), val);
        Ok(())
    }

    pub(super) fn format_display(&self, rest: &str) -> Result<String, String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            return Ok(String::new());
        }
        if let Some(problem) = display_syntax_problem(trimmed) {
            return Err(crate::errors::rc_err(198, format!("invalid syntax: {problem}")));
        }
        let env = self.scalar_env();
        // Handle leading Stata numeric/string format directive: e.g. `%9.3f 2.0` or `%9.0g 1.234`
        let (first_tok, after_fmt) = split_word(trimmed);
        if first_tok.starts_with('%') && !after_fmt.trim().is_empty() {
            match evaluate(after_fmt.trim(), &env) {
                Ok(cell) => {
                    return Ok(format_cell_with_stata_fmt_in_dir(
                        &cell,
                        first_tok,
                        Some(&self.cwd),
                    ));
                }
                Err(msg) if msg.contains("is not supported") || msg.contains("unknown function") => return Err(msg),
                Err(_) => {}
            }
        }
        let first_low = first_tok.to_ascii_lowercase();
        let starts_with_directive = first_low == "as"
            || first_low == "in"
            || first_low == "_n"
            || first_low == "_newline"
            || first_low == "_c"
            || first_low == "_continue"
            || first_low.starts_with("_skip(")
            || first_low.starts_with("_s(")
            || first_low.starts_with("_col(")
            || first_low.starts_with("_n(")
            || first_low.starts_with("_newline(")
            || first_low.starts_with("_dup(")
            || first_low.starts_with("_d(");
        if !starts_with_directive {
            match evaluate(trimmed, &env) {
                Ok(Cell::Number(n)) => return Ok(coef_table::fmt_g(n, 10)),
                Ok(cell) => return Ok(format_cell_for_display(&cell)),
                Err(msg) if msg.contains("is not supported") || msg.contains("unknown function") => return Err(msg),
                Err(_) => {}
            }
        }

        // Handle mixed string literals and expressions such as `display "result=" %9.3f 3 * 4`,
        // including Stata display directives (`as txt`, `as res`, `_n`, `_col(#)`, `_skip(#)`)
        // and compound double quotes (`"..."').
        let eval_seg = |seg: &str| -> Option<String> {
            let mut s = seg.trim();
            if s.is_empty() {
                return None;
            }
            let mut prefix_out = String::new();
            // Strip leading display directives (`as <style>`, `_n`, `_newline`, `_n(#)`, `_col(#)`, `_skip(#)`, `_c`, `_continue`)
            loop {
                let st = s.trim_start();
                if st.is_empty() {
                    s = "";
                    break;
                }
                let (tok, after) = split_word(st);
                let low = tok.to_ascii_lowercase();
                if low == "as" || low == "in" {
                    let (_, after_style) = split_word(after.trim_start());
                    s = after_style;
                    continue;
                }
                if tok == "_n" || tok == "_newline" {
                    prefix_out.push('\n');
                    s = after;
                    continue;
                }
                if let Some(inner) = tok
                    .strip_prefix("_n(")
                    .or_else(|| tok.strip_prefix("_newline("))
                    .and_then(|r| r.strip_suffix(')'))
                {
                    if let Ok(n) = inner.trim().parse::<usize>() {
                        prefix_out.push_str(&"\n".repeat(n));
                    }
                    s = after;
                    continue;
                }
                if low == "_c" || low == "_continue" {
                    s = after;
                    continue;
                }
                if let Some(inner) = low
                    .strip_prefix("_skip(")
                    .or_else(|| low.strip_prefix("_s("))
                    .and_then(|r| r.strip_suffix(')'))
                {
                    if let Ok(n) = inner.trim().parse::<usize>() {
                        prefix_out.push_str(&" ".repeat(n));
                    }
                    s = after;
                    continue;
                }
                if low.starts_with("_col(") && low.ends_with(')') {
                    s = after;
                    continue;
                }
                s = st;
                break;
            }
            // Strip trailing display directives (`as <style>`, `_c`, `_continue`, `_col(#)`)
            loop {
                let st = s.trim_end();
                if st.is_empty() {
                    s = "";
                    break;
                }
                let toks: Vec<&str> = st.split_whitespace().collect();
                if toks.len() >= 2
                    && (toks[toks.len() - 2].eq_ignore_ascii_case("as")
                        || toks[toks.len() - 2].eq_ignore_ascii_case("in"))
                {
                    let kw = toks[toks.len() - 2].to_ascii_lowercase();
                    let style = toks[toks.len() - 1].to_ascii_lowercase();
                    let ok_as = kw == "as"
                        && matches!(
                            style.as_str(),
                            "txt" | "text" | "res" | "result" | "err" | "error" | "inp" | "input"
                                | "smcl" | "asis"
                        );
                    let ok_in = kw == "in"
                        && matches!(
                            style.as_str(),
                            "g" | "gr" | "gre" | "gree" | "green" | "y" | "ye" | "yel" | "yell"
                                | "yello" | "yellow" | "w" | "wh" | "whi" | "whit" | "white"
                                | "r" | "re" | "red" | "b" | "bl" | "blu" | "blue" | "smcl"
                                | "asis"
                        );
                    if ok_as || ok_in {
                        let cut1 = st.rfind(toks[toks.len() - 1]).unwrap_or(st.len());
                        let before1 = st[..cut1].trim_end();
                        let cut2 = before1.rfind(toks[toks.len() - 2]).unwrap_or(before1.len());
                        s = before1[..cut2].trim_end();
                        continue;
                    }
                }
                if let Some(&last) = toks.last() {
                    let llow = last.to_ascii_lowercase();
                    if llow == "_c"
                        || llow == "_continue"
                        || (llow.starts_with("_col(") && llow.ends_with(')'))
                    {
                        let cut = st.rfind(last).unwrap_or(st.len());
                        s = st[..cut].trim_end();
                        continue;
                    }
                }
                s = st;
                break;
            }
            let s = s.trim();
            if s.is_empty() {
                return if prefix_out.is_empty() {
                    None
                } else {
                    Some(prefix_out)
                };
            }
            let (tok, after) = split_word(s);
            if tok.starts_with('%') && !after.trim().is_empty() {
                if let Ok(cell) = evaluate(after.trim(), &env) {
                    return Some(format!(
                        "{prefix_out}{}",
                        format_cell_with_stata_fmt_in_dir(&cell, tok, Some(&self.cwd))
                    ));
                }
            }
            if let Ok(c) = evaluate(s, &env) {
                return Some(format!("{prefix_out}{}", format_cell_for_display(&c)));
            }
            if !prefix_out.is_empty() {
                Some(prefix_out)
            } else {
                None
            }
        };
        let mut output = String::new();
        let mut expr_buf = String::new();
        let mut str_buf = String::new();
        let mut in_string = false;
        let mut comp_depth: usize = 0;
        let mut paren_depth: usize = 0;
        let mut matched_any = false;
        let mut pending_dup: Option<usize> = None;
        let chars: Vec<char> = trimmed.chars().collect();
        let mut idx = 0usize;
        while idx < chars.len() {
            let ch = chars[idx];
            if comp_depth > 0 {
                if ch == '`' && chars.get(idx + 1) == Some(&'"') {
                    comp_depth += 1;
                    str_buf.push('`');
                    str_buf.push('"');
                    idx += 2;
                    continue;
                }
                if ch == '"' && chars.get(idx + 1) == Some(&'\'') {
                    comp_depth -= 1;
                    idx += 2;
                    if comp_depth == 0 {
                        let rep = pending_dup.take().unwrap_or(1);
                        output.push_str(&str_buf.repeat(rep));
                        str_buf.clear();
                    } else {
                        str_buf.push('"');
                        str_buf.push('\'');
                    }
                    continue;
                }
                str_buf.push(ch);
                idx += 1;
                continue;
            }
            if in_string {
                if ch == '"' {
                    in_string = false;
                    let rep = pending_dup.take().unwrap_or(1);
                    output.push_str(&str_buf.repeat(rep));
                    str_buf.clear();
                } else {
                    str_buf.push(ch);
                }
                idx += 1;
                continue;
            }
            if paren_depth > 0 {
                expr_buf.push(ch);
                if ch == '(' {
                    paren_depth += 1;
                } else if ch == ')' {
                    paren_depth -= 1;
                }
                idx += 1;
                continue;
            }
            if ch == '`' && chars.get(idx + 1) == Some(&'"') {
                let seg = expr_buf.trim();
                if let Some(inner) = seg
                    .strip_prefix("_dup(")
                    .or_else(|| seg.strip_prefix("_d("))
                    .and_then(|r| r.strip_suffix(')'))
                {
                    if let Ok(Cell::Number(v)) = evaluate(inner.trim(), &env) {
                        pending_dup = Some(v.max(0.0).floor() as usize);
                    }
                } else if let Some(formatted) = eval_seg(&expr_buf) {
                    output.push_str(&formatted);
                }
                expr_buf.clear();
                comp_depth = 1;
                matched_any = true;
                idx += 2;
                continue;
            }
            if ch == '"' {
                let seg = expr_buf.trim();
                if let Some(inner) = seg
                    .strip_prefix("_dup(")
                    .or_else(|| seg.strip_prefix("_d("))
                    .and_then(|r| r.strip_suffix(')'))
                {
                    if let Ok(Cell::Number(v)) = evaluate(inner.trim(), &env) {
                        pending_dup = Some(v.max(0.0).floor() as usize);
                    }
                } else if let Some(formatted) = eval_seg(&expr_buf) {
                    output.push_str(&formatted);
                }
                expr_buf.clear();
                in_string = true;
                matched_any = true;
                idx += 1;
                continue;
            }
            if ch == '(' {
                paren_depth += 1;
            }
            expr_buf.push(ch);
            idx += 1;
        }
        if let Some(formatted) = eval_seg(&expr_buf) {
            output.push_str(&formatted);
            matched_any = true;
        }
        if matched_any {
            Ok(output)
        } else {
            Ok(display_text(rest))
        }
    }

    pub(super) fn exec_log(&mut self, rest: &str) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        let sub_low = subcmd.to_ascii_lowercase();
        let dashes = "-".repeat(79);
        match sub_low.as_str() {
            "using" => {
                let (file_part, options) = split_comma(after_sub.trim());
                let raw = strip_quotes(file_part.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "log using requires a filename"));
                }
                let mut replace = false;
                let mut append = false;
                let mut opt_text = false;
                let mut opt_smcl = false;
                let mut opt_nomsg = false;
                let mut opt_msg = false;
                let mut log_key: Option<String> = None;
                let mut display_name = "<unnamed>".to_string();
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "replace" {
                        replace = true;
                    } else if !low.is_empty() && "append".starts_with(&low) {
                        append = true;
                    } else if !low.is_empty() && "text".starts_with(&low) {
                        opt_text = true;
                    } else if !low.is_empty() && "smcl".starts_with(&low) {
                        opt_smcl = true;
                    } else if low == "nomsg" {
                        opt_nomsg = true;
                    } else if low == "msg" {
                        opt_msg = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
                        let nm = inner.trim();
                        let valid = !nm.is_empty()
                            && nm != "_all"
                            && nm
                                .chars()
                                .next()
                                .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
                            && nm.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
                        if !valid {
                            return Err(rc_err(198, format!("invalid log name '{nm}'")));
                        }
                        log_key = Some(nm.to_string());
                        display_name = nm.to_string();
                    } else {
                        return Err(rc_err(198, format!("log using option is not implemented: {opt}")));
                    }
                }
                if replace && append {
                    return Err(rc_err(198, "options replace and append may not be combined"));
                }
                if opt_text && opt_smcl {
                    return Err(rc_err(198, "options text and smcl may not be combined"));
                }
                if opt_nomsg && opt_msg {
                    return Err(rc_err(198, "options nomsg and msg may not be combined"));
                }
                if self.output.borrow().open_logs.iter().any(|l| l.key == log_key) {
                    return Err(rc_err(604, format!("log file {display_name} already open")));
                }
                let mut path = self.resolve_path(raw)?;
                let ext_low = path
                    .extension()
                    .and_then(|e| e.to_str())
                    .map(|s| s.to_ascii_lowercase());
                let format = if opt_text {
                    crate::output::LogFormat::Text
                } else if opt_smcl {
                    crate::output::LogFormat::Smcl
                } else {
                    match ext_low.as_deref() {
                        Some("smcl") => crate::output::LogFormat::Smcl,
                        Some("log") => crate::output::LogFormat::Text,
                        _ => self.default_logtype,
                    }
                };
                if path.extension().is_none() {
                    path.set_extension(if format == crate::output::LogFormat::Text {
                        "log"
                    } else {
                        "smcl"
                    });
                }
                let canon_path = crate::output::canonical_target_path(&path);
                if self.is_log_path_open(&canon_path) {
                    return Err(rc_err(604, format!("log file {} already open", path.display())));
                }
                if path.exists() && !replace && !append {
                    return Err(rc_err(602, format!("file {} already exists", path.display())));
                }
                let mut file = crate::output::open_log_file(&path, append).map_err(|err| {
                    rc_err(603, format!("file {} could not be opened: {err}", path.display()))
                })?;
                let canon_path = path.canonicalize().unwrap_or(canon_path);
                if self.is_log_path_open(&canon_path) {
                    return Err(rc_err(
                        604,
                        format!("log file {} already open", path.display()),
                    ));
                }
                let show_msg_opt = if opt_nomsg {
                    Some(false)
                } else if opt_msg {
                    Some(true)
                } else {
                    None
                };
                let show_banner = show_msg_opt.unwrap_or(self.logmsg) && !self.options.quiet;
                let log_type = format.as_str();
                let timestamp = crate::output::current_log_timestamp();
                let path_str = path.display().to_string();
                let header = match format {
                    crate::output::LogFormat::Text => {
                        if show_banner {
                            format!(
                                "{dashes}\n      name:  {display_name}\n       log:  {path_str}\n  log type:  {log_type}\n opened on:  {timestamp}\n\n"
                            )
                        } else {
                            String::new()
                        }
                    }
                    crate::output::LogFormat::Smcl => {
                        if show_banner {
                            format!(
                                "{{smcl}}\n{{com}}{{sf}}{{ul off}}{{txt}}{{.-}}\n      name:  {{res}}{display_name}\n       {{txt}}log:  {{res}}{path_str}\n  {{txt}}log type:  {{res}}{log_type}\n {{txt}}opened on:  {{res}}{timestamp}\n{{txt}}\n"
                            )
                        } else {
                            "{smcl}\n".to_string()
                        }
                    }
                };
                if !header.is_empty() {
                    use std::io::Write;
                    file.write_all(header.as_bytes()).map_err(|err| {
                        rc_err(603, format!("file {} could not be written: {err}", path.display()))
                    })?;
                    file.flush().map_err(|err| {
                        rc_err(603, format!("file {} could not be flushed: {err}", path.display()))
                    })?;
                }
                // Print before inserting so the newly opened log does not get a duplicate banner.
                if show_banner {
                    println!("{dashes}");
                    println!("      name:  {display_name}");
                    println!("       log:  {path_str}");
                    println!("  log type:  {log_type}");
                    println!(" opened on:  {timestamp}");
                }
                self.output.borrow_mut().open_logs.push(crate::output::OpenLog {
                    key: log_key,
                    display_name: display_name.clone(),
                    path,
                    canon_path,
                    file,
                    format,
                    paused: false,
                    show_msg: show_msg_opt,
                });
                self.r_results.clear();
                self.r_results.insert("name".to_string(), Cell::String(display_name));
                self.r_results.insert("filename".to_string(), Cell::String(path_str));
                self.r_results.insert("status".to_string(), Cell::String("on".to_string()));
                self.r_results.insert("type".to_string(), Cell::String(log_type.to_string()));
                Ok(())
            }
            s if !s.is_empty() && "close".starts_with(s) => {
                let target = after_sub.trim();
                let timestamp = crate::output::current_log_timestamp();
                let has_literal_all = self
                    .output
                    .borrow()
                    .open_logs
                    .iter()
                    .any(|l| l.key.as_deref() == Some("all"));
                if target == "_all" || (target == "all" && !has_literal_all) {
                    let entries: Vec<crate::output::OpenLog> =
                        std::mem::take(&mut self.output.borrow_mut().open_logs);
                    for mut entry in entries {
                        let show_banner =
                            entry.show_msg.unwrap_or(self.logmsg) && !self.options.quiet;
                        let log_type = entry.format.as_str();
                        let path_str = entry.path.display().to_string();
                        if show_banner {
                            use std::io::Write;
                            match entry.format {
                                crate::output::LogFormat::Smcl => {
                                    let _ = write!(
                                        entry.file,
                                        "\n      name:  {{res}}{}\n       {{txt}}log:  {{res}}{path_str}\n  {{txt}}log type:  {{res}}{log_type}\n {{txt}}closed on:  {{res}}{timestamp}\n{{txt}}{{.-}}\n",
                                        entry.display_name
                                    );
                                }
                                crate::output::LogFormat::Text => {
                                    let _ = write!(
                                        entry.file,
                                        "\n      name:  {}\n       log:  {path_str}\n  log type:  {log_type}\n closed on:  {timestamp}\n{dashes}\n",
                                        entry.display_name
                                    );
                                }
                            }
                        }
                        {
                            use std::io::Write;
                            let _ = entry.file.flush();
                        }
                        drop(entry.file);
                        if show_banner {
                            println!("      name:  {}", entry.display_name);
                            println!("       log:  {path_str}");
                            println!("  log type:  {log_type}");
                            println!(" closed on:  {timestamp}");
                            println!("{dashes}");
                        }
                    }
                    self.r_results.clear();
                    self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                    return Ok(());
                }
                let is_default = target.is_empty();
                let key = if is_default { None } else { Some(target) };
                let entry_opt = {
                    let mut out = self.output.borrow_mut();
                    out.open_logs
                        .iter()
                        .position(|l| l.key.as_deref() == key)
                        .map(|idx| out.open_logs.remove(idx))
                };
                let Some(mut entry) = entry_opt else {
                    return if is_default {
                        Err(rc_err(606, "no log file open"))
                    } else {
                        Err(rc_err(111, format!("log file {target} not found")))
                    };
                };
                let show_banner = entry.show_msg.unwrap_or(self.logmsg) && !self.options.quiet;
                let log_type = entry.format.as_str();
                let path_str = entry.path.display().to_string();
                if show_banner {
                    use std::io::Write;
                    match entry.format {
                        crate::output::LogFormat::Smcl => {
                            let _ = write!(
                                entry.file,
                                "\n      name:  {{res}}{}\n       {{txt}}log:  {{res}}{path_str}\n  {{txt}}log type:  {{res}}{log_type}\n {{txt}}closed on:  {{res}}{timestamp}\n{{txt}}{{.-}}\n",
                                entry.display_name
                            );
                        }
                        crate::output::LogFormat::Text => {
                            let _ = write!(
                                entry.file,
                                "\n      name:  {}\n       log:  {path_str}\n  log type:  {log_type}\n closed on:  {timestamp}\n{dashes}\n",
                                entry.display_name
                            );
                        }
                    }
                }
                {
                    use std::io::Write;
                    let _ = entry.file.flush();
                }
                drop(entry.file);
                self.r_results.clear();
                self.r_results
                    .insert("name".to_string(), Cell::String(entry.display_name.clone()));
                self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                self.r_results.insert("type".to_string(), Cell::String(log_type.to_string()));
                if show_banner {
                    println!("      name:  {}", entry.display_name);
                    println!("       log:  {path_str}");
                    println!("  log type:  {log_type}");
                    println!(" closed on:  {timestamp}");
                    println!("{dashes}");
                }
                Ok(())
            }
            "off" => {
                let target = after_sub.trim();
                let is_default = target.is_empty();
                let key = if is_default { None } else { Some(target) };
                let timestamp = crate::output::current_log_timestamp();
                let info = {
                    let mut out = self.output.borrow_mut();
                    let Some(entry) = out.open_logs.iter_mut().find(|l| l.key.as_deref() == key) else {
                        return if is_default {
                            Err(rc_err(606, "no log file open"))
                        } else {
                            Err(rc_err(111, format!("log file {target} not found")))
                        };
                    };
                    let show_banner =
                        !entry.paused && entry.show_msg.unwrap_or(self.logmsg) && !self.options.quiet;
                    entry.paused = true;
                    let log_type = entry.format.as_str();
                    let path_str = entry.path.display().to_string();
                    if show_banner {
                        use std::io::Write;
                        match entry.format {
                            crate::output::LogFormat::Smcl => {
                                let _ = write!(
                                    entry.file,
                                    "\n      name:  {{res}}{}\n       {{txt}}log:  {{res}}{path_str}\n  {{txt}}log type:  {{res}}{log_type}\n {{txt}}paused on:  {{res}}{timestamp}\n{{txt}}{{.-}}\n",
                                    entry.display_name
                                );
                            }
                            crate::output::LogFormat::Text => {
                                let _ = write!(
                                    entry.file,
                                    "\n      name:  {}\n       log:  {path_str}\n  log type:  {log_type}\n paused on:  {timestamp}\n{dashes}\n",
                                    entry.display_name
                                );
                            }
                        }
                    }
                    use std::io::Write;
                    let _ = entry.file.flush();
                    (entry.display_name.clone(), path_str, log_type, show_banner)
                };
                let (display_name, path_str, log_type, show_banner) = info;
                if show_banner {
                    println!("      name:  {display_name}");
                    println!("       log:  {path_str}");
                    println!("  log type:  {log_type}");
                    println!(" paused on:  {timestamp}");
                    println!("{dashes}");
                }
                self.r_results.clear();
                self.r_results.insert("name".to_string(), Cell::String(display_name));
                self.r_results.insert("filename".to_string(), Cell::String(path_str));
                self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                self.r_results.insert("type".to_string(), Cell::String(log_type.to_string()));
                Ok(())
            }
            "on" => {
                let target = after_sub.trim();
                let is_default = target.is_empty();
                let key = if is_default { None } else { Some(target) };
                let timestamp = crate::output::current_log_timestamp();
                let info = {
                    let mut out = self.output.borrow_mut();
                    let Some(entry) = out.open_logs.iter_mut().find(|l| l.key.as_deref() == key) else {
                        return if is_default {
                            Err(rc_err(606, "no log file open"))
                        } else {
                            Err(rc_err(111, format!("log file {target} not found")))
                        };
                    };
                    let show_banner =
                        entry.paused && entry.show_msg.unwrap_or(self.logmsg) && !self.options.quiet;
                    let log_type = entry.format.as_str();
                    let path_str = entry.path.display().to_string();
                    if show_banner {
                        use std::io::Write;
                        match entry.format {
                            crate::output::LogFormat::Smcl => {
                                let _ = write!(
                                    entry.file,
                                    "\n{{.-}}\n      name:  {{res}}{}\n       {{txt}}log:  {{res}}{path_str}\n  {{txt}}log type:  {{res}}{log_type}\n{{txt}}resumed on:  {{res}}{timestamp}\n{{txt}}\n",
                                    entry.display_name
                                );
                            }
                            crate::output::LogFormat::Text => {
                                let _ = write!(
                                    entry.file,
                                    "\n{dashes}\n      name:  {}\n       log:  {path_str}\n  log type:  {log_type}\nresumed on:  {timestamp}\n\n",
                                    entry.display_name
                                );
                            }
                        }
                        let _ = entry.file.flush();
                    }
                    (entry.display_name.clone(), path_str, log_type, show_banner)
                };
                let (display_name, path_str, log_type, show_banner) = info;
                // Print while still paused so this log does not receive a duplicate banner.
                if show_banner {
                    println!("{dashes}");
                    println!("      name:  {display_name}");
                    println!("       log:  {path_str}");
                    println!("  log type:  {log_type}");
                    println!("resumed on:  {timestamp}");
                }
                if let Some(entry) = self
                    .output
                    .borrow_mut()
                    .open_logs
                    .iter_mut()
                    .find(|l| l.key.as_deref() == key)
                {
                    entry.paused = false;
                }
                self.r_results.clear();
                self.r_results.insert("name".to_string(), Cell::String(display_name));
                self.r_results.insert("filename".to_string(), Cell::String(path_str));
                self.r_results.insert("status".to_string(), Cell::String("on".to_string()));
                self.r_results.insert("type".to_string(), Cell::String(log_type.to_string()));
                Ok(())
            }
            s if s.is_empty() || "query".starts_with(s) => {
                let target = after_sub.trim();
                let has_literal_all = self
                    .output
                    .borrow()
                    .open_logs
                    .iter()
                    .any(|l| l.key.as_deref() == Some("all"));
                if target == "_all" || (target == "all" && !has_literal_all) {
                    let snapshot: Vec<(String, String, bool, &'static str)> = self
                        .output
                        .borrow()
                        .open_logs
                        .iter()
                        .map(|l| {
                            (
                                l.display_name.clone(),
                                l.path.display().to_string(),
                                l.paused,
                                l.format.as_str(),
                            )
                        })
                        .collect();
                    self.r_results.clear();
                    self.r_results
                        .insert("numlogs".to_string(), Cell::Number(snapshot.len() as f64));
                    for (idx, (display_name, path_str, paused, log_type)) in
                        snapshot.iter().enumerate()
                    {
                        let n = idx + 1;
                        let status = if *paused { "off" } else { "on" };
                        self.r_results
                            .insert(format!("name{n}"), Cell::String(display_name.clone()));
                        self.r_results
                            .insert(format!("filename{n}"), Cell::String(path_str.clone()));
                        self.r_results
                            .insert(format!("status{n}"), Cell::String(status.to_string()));
                        self.r_results
                            .insert(format!("type{n}"), Cell::String((*log_type).to_string()));
                    }
                    if !self.options.quiet {
                        if snapshot.is_empty() {
                            println!("(no log files open)");
                        } else {
                            for (idx, (display_name, path_str, paused, log_type)) in
                                snapshot.iter().enumerate()
                            {
                                if idx > 0 {
                                    println!();
                                }
                                let status_label = if *paused { "paused" } else { "on" };
                                println!("      name:  {display_name}");
                                println!("       log:  {path_str}");
                                println!("  log type:  {log_type}");
                                println!("    status:  {status_label}");
                            }
                        }
                    }
                    return Ok(());
                }
                let is_default = target.is_empty();
                let key = if is_default { None } else { Some(target) };
                let found = self
                    .output
                    .borrow()
                    .open_logs
                    .iter()
                    .find(|l| l.key.as_deref() == key)
                    .map(|l| {
                    (
                        l.display_name.clone(),
                        l.path.display().to_string(),
                        l.paused,
                        l.format.as_str(),
                    )
                });
                self.r_results.clear();
                if let Some((display_name, path_str, paused, log_type)) = found {
                    let status = if paused { "off" } else { "on" };
                    let status_label = if paused { "paused" } else { "on" };
                    self.r_results.insert("name".to_string(), Cell::String(display_name.clone()));
                    self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                    self.r_results.insert("status".to_string(), Cell::String(status.to_string()));
                    self.r_results.insert("type".to_string(), Cell::String(log_type.to_string()));
                    if !self.options.quiet {
                        println!("      name:  {display_name}");
                        println!("       log:  {path_str}");
                        println!("  log type:  {log_type}");
                        println!("    status:  {status_label}");
                    }
                } else if is_default {
                    self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                    if !self.options.quiet {
                        println!("(no log file open)");
                    }
                } else {
                    return Err(rc_err(111, format!("log file {target} not found")));
                }
                Ok(())
            }
            other => Err(subcommand_err("log", other)),
        }
    }

    pub(super) fn exec_cmdlog(&mut self, rest: &str) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        let sub_low = subcmd.to_ascii_lowercase();
        let reject_trailing = |extra: &str| -> Result<(), String> {
            let trimmed = extra.trim();
            if trimmed.is_empty() {
                Ok(())
            } else {
                Err(rc_err(198, format!("invalid syntax: unexpected '{trimmed}'")))
            }
        };
        match sub_low.as_str() {
            "using" => {
                let (file_part, options) = split_comma(after_sub.trim());
                let raw = strip_quotes(file_part.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "cmdlog using requires a filename"));
                }
                let mut replace = false;
                let mut append = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "replace" {
                        replace = true;
                    } else if !low.is_empty() && "append".starts_with(&low) {
                        append = true;
                    } else {
                        return Err(rc_err(
                            198,
                            format!("cmdlog using option is not implemented: {opt}"),
                        ));
                    }
                }
                if replace && append {
                    return Err(rc_err(198, "options replace and append may not be combined"));
                }
                if self.cmd_log.is_some() {
                    return Err(rc_err(604, "command log file already open"));
                }
                let mut path = self.resolve_path(raw)?;
                if path.extension().is_none() {
                    path.set_extension("txt");
                }
                let canon_path = crate::output::canonical_target_path(&path);
                if self.is_log_path_open(&canon_path) {
                    return Err(rc_err(604, format!("log file {} already open", path.display())));
                }
                if path.exists() && !replace && !append {
                    return Err(rc_err(602, format!("file {} already exists", path.display())));
                }
                let file = crate::output::open_log_file(&path, append).map_err(|err| {
                    rc_err(603, format!("file {} could not be opened: {err}", path.display()))
                })?;
                let canon_path = path.canonicalize().unwrap_or(canon_path);
                if self.is_log_path_open(&canon_path) {
                    return Err(rc_err(
                        604,
                        format!("log file {} already open", path.display()),
                    ));
                }
                let path_str = path.display().to_string();
                self.cmd_log = Some(CmdLog {
                    path,
                    canon_path,
                    file,
                    paused: false,
                });
                self.r_results.clear();
                self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                self.r_results.insert("status".to_string(), Cell::String("on".to_string()));
                self.r_results.insert("type".to_string(), Cell::String("text".to_string()));
                if !self.options.quiet {
                    println!("(cmdlog {path_str} opened)");
                }
                Ok(())
            }
            s if !s.is_empty() && "close".starts_with(s) => {
                reject_trailing(after_sub)?;
                let Some(mut cl) = self.cmd_log.take() else {
                    return Err(rc_err(606, "no command log file open"));
                };
                {
                    use std::io::Write;
                    let _ = cl.file.flush();
                }
                drop(cl.file);
                let path_str = cl.path.display().to_string();
                self.r_results.clear();
                self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                self.r_results.insert("type".to_string(), Cell::String("text".to_string()));
                if !self.options.quiet {
                    println!("(cmdlog {path_str} closed)");
                }
                Ok(())
            }
            "off" => {
                reject_trailing(after_sub)?;
                let Some(ref mut cl) = self.cmd_log else {
                    return Err(rc_err(606, "no command log file open"));
                };
                cl.paused = true;
                let path_str = cl.path.display().to_string();
                self.r_results.clear();
                self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                self.r_results.insert("type".to_string(), Cell::String("text".to_string()));
                if !self.options.quiet {
                    println!("(cmdlog {path_str} paused)");
                }
                Ok(())
            }
            "on" => {
                reject_trailing(after_sub)?;
                let Some(ref mut cl) = self.cmd_log else {
                    return Err(rc_err(606, "no command log file open"));
                };
                cl.paused = false;
                let path_str = cl.path.display().to_string();
                self.r_results.clear();
                self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                self.r_results.insert("status".to_string(), Cell::String("on".to_string()));
                self.r_results.insert("type".to_string(), Cell::String("text".to_string()));
                if !self.options.quiet {
                    println!("(cmdlog {path_str} resumed)");
                }
                Ok(())
            }
            s if s.is_empty() || "query".starts_with(s) => {
                reject_trailing(after_sub)?;
                self.r_results.clear();
                if let Some(ref cl) = self.cmd_log {
                    let status = if cl.paused { "off" } else { "on" };
                    let status_label = if cl.paused { "paused" } else { "on" };
                    let path_str = cl.path.display().to_string();
                    self.r_results.insert("filename".to_string(), Cell::String(path_str.clone()));
                    self.r_results.insert("status".to_string(), Cell::String(status.to_string()));
                    self.r_results.insert("type".to_string(), Cell::String("text".to_string()));
                    if !self.options.quiet {
                        println!("    cmdlog:  {path_str}");
                        println!("    status:  {status_label}");
                    }
                } else {
                    self.r_results.insert("status".to_string(), Cell::String("off".to_string()));
                    if !self.options.quiet {
                        println!("(no command log file open)");
                    }
                }
                Ok(())
            }
            other => Err(subcommand_err("cmdlog", other)),
        }
    }

    pub(super) fn exec_confirm(&self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after_first) = split_word(trimmed);
        let first_lower = first.to_ascii_lowercase();
        let after_first = after_first.trim();

        match first_lower.as_str() {
            "name" | "names" => {
                let names = split_names(after_first);
                if names.is_empty() {
                    return Err("confirm name requires a name".to_string());
                }
                for n in names {
                    let valid = n.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
                        && n.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
                    if !valid {
                        return Err(format!("{n} invalid name"));
                    }
                }
                Ok(())
            }
            "number" | "num" => {
                let raw = strip_quotes(after_first);
                if raw.parse::<f64>().is_ok_and(f64::is_finite) {
                    Ok(())
                } else {
                    Err(format!("'{raw}' found where number expected"))
                }
            }
            "integer" | "int" => {
                let (second, after_second) = split_word(after_first);
                if first_lower == "int"
                    && matches!(second.to_ascii_lowercase().as_str(), "variable" | "var" | "v")
                {
                    return self.confirm_storage_type(after_second.trim(), VariableType::Int);
                }
                let raw = if matches!(
                    second.to_ascii_lowercase().as_str(),
                    "n" | "nu" | "num" | "numb" | "numbe" | "number"
                ) {
                    strip_quotes(after_second.trim())
                } else {
                    strip_quotes(after_first)
                };
                if raw.parse::<i64>().is_ok() {
                    Ok(())
                } else {
                    Err(format!("'{raw}' found where integer expected"))
                }
            }
            "matrix" | "mat" => {
                let name = strip_quotes(after_first);
                if resolve_matrix(
                    name,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
                .is_some()
                {
                    Ok(())
                } else {
                    Err(format!("matrix {name} not found"))
                }
            }
            "scalar" | "sca" => {
                let name = strip_quotes(after_first);
                if self.scalars.contains_key(name) {
                    Ok(())
                } else {
                    Err(format!("scalar {name} not found"))
                }
            }
            "frame" | "fra" => {
                let name = strip_quotes(after_first);
                if name.is_empty() {
                    return Err("confirm frame requires a frame name".to_string());
                }
                if name == self.current_frame || self.frames.contains_key(name) {
                    Ok(())
                } else {
                    Err(crate::errors::rc_err(111, format!("frame {name} not found")))
                }
            }
            "file" | "fil" | "fi" | "f" => {
                let raw = strip_quotes(after_first);
                if raw.is_empty() {
                    return Err("confirm file requires a filename".to_string());
                }
                // Classic Windows Stata idiom: `confirm file "<dir>/nul"` tests directory existence.
                let normalized = raw.replace('\\', "/");
                if let Some((parent, tail)) = normalized.rsplit_once('/') {
                    if tail.eq_ignore_ascii_case("nul") {
                        let dir_raw = if parent.is_empty() { "/" } else { parent };
                        let dir_path = self.resolve_path(dir_raw)?;
                        if dir_path.is_dir() {
                            return Ok(());
                        } else {
                            return Err(format!("file not found: {}", dir_path.display()));
                        }
                    }
                }
                let path = self.resolve_path(raw)?;
                if path.is_file() {
                    Ok(())
                } else {
                    Err(format!("file not found: {}", path.display()))
                }
            }
            "new" => {
                let (second, after_second) = split_word(after_first);
                if matches!(second.to_ascii_lowercase().as_str(), "file" | "fil" | "fi" | "f") {
                    let raw = strip_quotes(after_second.trim());
                    let path = self.resolve_path(raw)?;
                    if path.exists() {
                        Err(format!("file already exists: {}", path.display()))
                    } else {
                        Ok(())
                    }
                } else if second.eq_ignore_ascii_case("frame") || second.eq_ignore_ascii_case("fra") {
                    let name = strip_quotes(after_second.trim());
                    let valid = name
                        .chars()
                        .next()
                        .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
                        && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
                    if !valid {
                        return Err(format!("{name} invalid name"));
                    }
                    if name == self.current_frame || self.frames.contains_key(name) {
                        Err(crate::errors::rc_err(110, format!("frame {name} already defined")))
                    } else {
                        Ok(())
                    }
                } else if matches!(
                    second.to_ascii_lowercase().as_str(),
                    "variable" | "var" | "v"
                ) {
                    let (vpart, _vopts) = split_comma(after_second.trim());
                    let names = split_names(vpart.trim());
                    if names.is_empty() {
                        return Err("confirm new variable requires a variable name".to_string());
                    }
                    for n in names {
                        let valid = n
                            .chars()
                            .next()
                            .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
                            && n.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
                        if !valid {
                            return Err(format!("{n} invalid name"));
                        }
                        if let Some(ref ds) = self.dataset {
                            if ds.variable_index(&n).is_some() {
                                return Err(format!("variable {n} already defined"));
                            }
                        }
                    }
                    Ok(())
                } else {
                    Err(format!("confirm new {second} is not implemented"))
                }
            }
            "variable" | "var" | "v" => self.confirm_variables(after_first, None),
            "numeric" => {
                let (second, after_second) = split_word(after_first);
                if matches!(second.to_ascii_lowercase().as_str(), "variable" | "var" | "v") {
                    self.confirm_variables(after_second.trim(), Some(true))
                } else {
                    Err(format!("confirm numeric {second} is not implemented"))
                }
            }
            "string" | "str" => {
                let (second, after_second) = split_word(after_first);
                if matches!(second.to_ascii_lowercase().as_str(), "variable" | "var" | "v") {
                    self.confirm_variables(after_second.trim(), Some(false))
                } else {
                    Err(format!("confirm string {second} is not implemented"))
                }
            }
            "byte" | "long" | "float" | "double" | "strl" => {
                let (second, after_second) = split_word(after_first);
                if matches!(second.to_ascii_lowercase().as_str(), "variable" | "var" | "v") {
                    let expected = storage_type_from_name(Some(&first_lower))?;
                    self.confirm_storage_type(after_second.trim(), expected)
                } else {
                    Err(format!("confirm {first_lower} {second} is not implemented"))
                }
            }
            other if other.starts_with("str") && other[3..].parse::<u16>().is_ok() => {
                let (second, after_second) = split_word(after_first);
                if matches!(second.to_ascii_lowercase().as_str(), "variable" | "var" | "v") {
                    let expected = storage_type_from_name(Some(other))?;
                    self.confirm_storage_type(after_second.trim(), expected)
                } else {
                    Err(format!("confirm {other} {second} is not implemented"))
                }
            }
            other => Err(subcommand_err("confirm", other)),
        }
    }

    fn confirm_storage_type(&self, varlist: &str, expected: VariableType) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, _opts) = split_comma(varlist);
        let cols = expand_varlist_columns(dataset, main.trim())?;
        if cols.is_empty() {
            return Err("confirm requires a variable name".to_string());
        }
        for col in cols {
            if dataset.variables[col].storage_type != expected {
                return Err(rc_err(
                    7,
                    format!(
                        "{} is {:?}, expected {:?}",
                        dataset.variables[col].name, dataset.variables[col].storage_type, expected
                    ),
                ));
            }
        }
        Ok(())
    }

    pub(super) fn confirm_variables(&self, varlist: &str, expect_numeric: Option<bool>) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, opts) = split_comma(varlist);
        let mut exact = false;
        for opt in split_option_tokens(opts) {
            if opt.eq_ignore_ascii_case("exact") || opt.eq_ignore_ascii_case("ex") {
                exact = true;
            } else {
                return Err(rc_err(198, format!("confirm variable option is not implemented: {opt}")));
            }
        }
        let names = split_names(main.trim());
        if names.is_empty() {
            if exact {
                return Ok(());
            }
            return Err(rc_err(100, "varlist required"));
        }
        for name in names {
            let idx = if exact {
                dataset
                    .variable_index(&name)
                    .ok_or_else(|| rc_err(111, format!("variable '{name}' not found")))?
            } else {
                dataset.column_index(&name)?
            };
            if let Some(want_numeric) = expect_numeric {
                let is_string = matches!(
                    dataset.variables[idx].storage_type,
                    VariableType::FixedString(_) | VariableType::LongString
                );
                if want_numeric && is_string {
                    return Err(format!("variable '{name}' is string, not numeric"));
                }
                if !want_numeric && !is_string {
                    return Err(format!("variable '{name}' is numeric, not string"));
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_mata(&mut self, lines: &[String], quiet: bool) -> Result<(), String> {
        // Lines of the form `mata <subcommand>` are Stata-level commands that may appear
        // inside a `mata:` block (e.g. `mata set matastrict on`); run them in order and
        // feed everything else to the Mata engine.
        let mut buf: Vec<String> = Vec::new();
        for raw in lines {
            let expanded = self.expand_macros(raw);
            let line = expanded.trim();
            let mut body = line;
            let mut was_prefixed = false;
            loop {
                if let Some(rest) = body.strip_prefix("mata:").or_else(|| body.strip_prefix("MATA:")) {
                    body = rest.trim_start();
                    was_prefixed = true;
                    continue;
                }
                if let Some(rest) = body.strip_prefix("mata ").or_else(|| body.strip_prefix("MATA ")) {
                    let trimmed_rest = rest.trim_start();
                    let (next_w, _) = split_word(trimmed_rest);
                    let next_l = next_w.to_ascii_lowercase();
                    if matches!(
                        next_l.as_str(),
                        "clear" | "drop" | "rename" | "mlib" | "set" | "describe" | "query" | "which" | "memory"
                    ) {
                        body = trimmed_rest;
                        was_prefixed = true;
                        continue;
                    }
                }
                break;
            }
            let lower = body.to_ascii_lowercase();
            if lower.starts_with("pragma ") {
                continue;
            }
            let (first, after) = split_word(body);
            let sub = first.to_ascii_lowercase();
            let is_stata_level = matches!(
                sub.as_str(),
                "clear" | "drop" | "rename" | "mlib" | "set" | "describe" | "query" | "which" | "memory"
            ) && (was_prefixed || buf.is_empty() && lines.len() == 1)
                && (!body.contains('(') || sub == "mlib" || sub == "drop" || sub == "which");
            if is_stata_level {
                if !buf.is_empty() {
                    let src = buf.join("\n");
                    buf.clear();
                    self.run_mata_source(&src, quiet)?;
                }
                match sub.as_str() {
                    "clear" if after.trim().is_empty() => {
                        if let Some(m) = self.mata.as_mut() {
                            m.clear();
                        }
                    }
                    "drop" => {
                        let names: Vec<String> =
                            after.split_whitespace().map(str::to_string).collect();
                        if let Some(m) = self.mata.as_mut() {
                            m.drop_names(&names);
                        }
                    }
                    "rename" => {
                        let parts: Vec<&str> = after.split_whitespace().collect();
                        if parts.len() != 2 {
                            return Err(crate::errors::rc_err(
                                3000,
                                "mata rename requires oldname and newname",
                            ));
                        }
                        if let Some(m) = self.mata.as_mut() {
                            m.rename_global(parts[0], parts[1])?;
                        }
                    }
                    "which" => {
                        for tok in after.split_whitespace() {
                            let found = self
                                .mata
                                .as_ref()
                                .is_some_and(|m| m.has_function(tok));
                            if !found {
                                return Err(crate::errors::rc_err(
                                    111,
                                    format!("function {tok} not found"),
                                ));
                            }
                            if !quiet && !self.options.quiet {
                                println!("  {tok}:  in-memory");
                            }
                        }
                    }
                    // library management / display-only subcommands: Mata sources are
                    // interpreted directly rather than compiled into .mlib files
                    _ => {}
                }
                continue;
            }
            buf.push(if was_prefixed { body.to_string() } else { expanded });
        }
        if buf.is_empty() {
            return Ok(());
        }
        let src = buf.join("\n");
        self.run_mata_source(&src, quiet)
    }

    /// `[P] _iv_parse depvar [exog] (endog = inst) [if] [in] [weight] [, options]`:
    /// parses an instrumental-variables equation into `s(lhs)`, `s(exog)`, `s(endog)`,
    /// `s(inst)`, and `s(zero)`.
    pub(super) fn exec_iv_parse(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        let mut split_at = trimmed.len();
        let bytes = trimmed.as_bytes();
        let mut depth = 0usize;
        let mut in_quotes = false;
        let mut i = 0usize;
        while i < bytes.len() {
            let ch = bytes[i] as char;
            if ch == '"' {
                in_quotes = !in_quotes;
                i += 1;
                continue;
            }
            if !in_quotes {
                if ch == '(' {
                    depth += 1;
                } else if ch == ')' {
                    depth = depth.saturating_sub(1);
                } else if depth == 0 {
                    if ch == ',' || ch == '[' {
                        split_at = i;
                        break;
                    }
                    let at_word_start = i == 0 || bytes[i - 1].is_ascii_whitespace();
                    if at_word_start {
                        let rem = &trimmed[i..];
                        if rem.starts_with("if ")
                            || rem.starts_with("if\t")
                            || rem.starts_with("in ")
                            || rem.starts_with("in\t")
                        {
                            split_at = i;
                            break;
                        }
                    }
                }
            }
            i += 1;
        }
        let eq_part = trimmed[..split_at].trim();
        let zero_part = trimmed[split_at..].trim();

        let mut before_paren = String::new();
        let mut endog_list = Vec::new();
        let mut inst_list = Vec::new();
        let mut cur = eq_part;
        while let Some(open) = cur.find('(') {
            before_paren.push_str(&cur[..open]);
            before_paren.push(' ');
            let rest_after = &cur[open + 1..];
            let Some(close) = rest_after.find(')') else {
                return Err(crate::errors::rc_err(198, "_iv_parse: unmatched '('"));
            };
            let inside = rest_after[..close].trim();
            if let Some((e_str, i_str)) = inside.split_once('=') {
                if !e_str.trim().is_empty() {
                    endog_list.push(e_str.trim().to_string());
                }
                if !i_str.trim().is_empty() {
                    inst_list.push(i_str.trim().to_string());
                }
            } else if !inside.is_empty() {
                inst_list.push(inside.to_string());
            }
            cur = &rest_after[close + 1..];
        }
        before_paren.push_str(cur);
        let tokens: Vec<&str> = before_paren.split_whitespace().collect();
        let lhs = tokens.first().copied().unwrap_or("").to_string();
        let exog = if tokens.len() > 1 {
            tokens[1..].join(" ")
        } else {
            String::new()
        };
        let endog = endog_list.join(" ");
        let inst = inst_list.join(" ");

        self.s_results.clear();
        self.s_results.insert("lhs".to_string(), Cell::String(lhs));
        self.s_results
            .insert("exog".to_string(), Cell::String(exog));
        self.s_results
            .insert("endog".to_string(), Cell::String(endog));
        self.s_results
            .insert("inst".to_string(), Cell::String(inst));
        self.s_results
            .insert("zero".to_string(), Cell::String(zero_part.to_string()));
        Ok(())
    }

    /// `[P] fvexpand varlist [if] [in]`: expand factor-variable / varlist notation into `r(varlist)`.
    pub(super) fn exec_fvexpand(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (var_part, _qualifiers) = split_qualifiers(main.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut expanded = Vec::new();
        let mut fvops = false;
        let mut tsops = false;
        let mask = self.selected_mask(ds, &_qualifiers)?;
        for tok in var_part.split_whitespace() {
            let low = tok.to_ascii_lowercase();
            let simple_i = tok
                .strip_prefix("i.")
                .or_else(|| tok.strip_prefix("I."))
                .map(|v| (None::<f64>, v))
                .or_else(|| {
                    tok.strip_prefix("ib")
                        .or_else(|| tok.strip_prefix("IB"))
                        .or_else(|| tok.strip_prefix("Ib"))
                        .or_else(|| tok.strip_prefix("iB"))
                        .and_then(|r| {
                            let (b, v) = r.split_once('.')?;
                            Some((b.parse::<f64>().ok(), v))
                        })
                });
            if let Some((base_opt, vname)) = simple_i {
                if !vname.contains('#') && !vname.contains('.') {
                    if let Ok(col) = ds.column_index(vname) {
                        fvops = true;
                        let canon = ds.variables[col].name.clone();
                        let mut level_bits = std::collections::BTreeSet::new();
                        let mut levels = Vec::new();
                        for (r, &keep) in mask.iter().enumerate() {
                            if !keep {
                                continue;
                            }
                            if let Some(val) = ds.rows[r][col].as_number() {
                                let norm = if val == 0.0 { 0.0 } else { val };
                                if level_bits.insert(norm.to_bits()) {
                                    levels.push(norm);
                                }
                            }
                        }
                        levels.sort_by(|a, b| a.total_cmp(b));
                        let omit = base_opt.or_else(|| levels.first().copied());
                        for lv in levels {
                            if omit.is_some_and(|b| (lv - b).abs() == 0.0) {
                                continue;
                            }
                            if lv.fract() == 0.0 {
                                expanded.push(format!("{lv:.0}.{canon}"));
                            } else {
                                expanded.push(format!("{lv}.{canon}"));
                            }
                        }
                        continue;
                    }
                }
            }
            if tok.contains('#') || low.starts_with("i.") || low.starts_with("c.")
                || low.starts_with("ib") || low.starts_with("o.")
            {
                fvops = true;
                expanded.push(tok.to_string());
            } else if tok.contains('.') {
                tsops = true;
                expanded.push(tok.to_string());
            } else {
                let cols = expand_varlist_columns(ds, tok)?;
                for c in cols {
                    expanded.push(ds.variables[c].name.clone());
                }
            }
        }
        self.r_results.clear();
        self.r_results
            .insert("varlist".to_string(), Cell::String(expanded.join(" ")));
        self.r_results.insert(
            "fvops".to_string(),
            Cell::String(if fvops { "true" } else { "false" }.to_string()),
        );
        self.r_results.insert(
            "tsops".to_string(),
            Cell::String(if tsops { "true" } else { "false" }.to_string()),
        );
        Ok(())
    }

    /// `[P] fvrevar varlist [if] [in] [, list stub(stub)]`:
    /// resolves factor/time-series/varlist terms to concrete variable names in `r(varlist)`.
    /// Without `, list`, factor/interaction terms are materialized as temporary variables.
    pub(super) fn exec_fvrevar(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let opts = split_option_tokens(options);
        let list_only = opts.iter().any(|o| o.eq_ignore_ascii_case("list"));
        let tsonly = opts.iter().any(|o| o.eq_ignore_ascii_case("tsonly"));
        let (var_part, qualifiers) = split_qualifiers(main.trim())?;
        let mask = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            self.selected_mask(ds, &qualifiers)?
        };
        let row_indices: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(i, &m)| m.then_some(i))
            .collect();
        let mut out = Vec::new();
        for tok in var_part.split_whitespace() {
            let stripped = tok
                .strip_prefix("c.")
                .or_else(|| tok.strip_prefix("C."))
                .unwrap_or(tok);
            if list_only {
                if stripped.contains('#') || stripped.contains('.') {
                    let ds = self.dataset.as_ref().unwrap();
                    for piece in stripped.split('#').filter(|p| !p.is_empty()) {
                        let base = piece.rsplit('.').next().unwrap_or(piece);
                        if let Ok(cols) = expand_varlist_columns(ds, base) {
                            for c in cols {
                                let nm = ds.variables[c].name.clone();
                                if !out.contains(&nm) {
                                    out.push(nm);
                                }
                            }
                        }
                    }
                    continue;
                }
                let ds = self.dataset.as_ref().unwrap();
                let cols = expand_varlist_columns(ds, stripped)?;
                for c in cols {
                    let nm = ds.variables[c].name.clone();
                    if !out.contains(&nm) {
                        out.push(nm);
                    }
                }
                continue;
            }
            if let Some((op, order, base_var)) = crate::dataset::parse_ts_op(tok) {
                let panel_var = self.panel_var.clone();
                let time_var = self.time_var.clone();
                let vals: Vec<Cell> = {
                    let ds = self.dataset.as_ref().unwrap();
                    let vcol = ds.column_index(base_var)?;
                    (0..ds.row_count())
                        .map(|r| {
                            if !mask[r] {
                                Cell::Missing
                            } else {
                                crate::dataset::eval_ts_op(
                                    ds,
                                    r,
                                    panel_var.as_deref(),
                                    time_var.as_deref(),
                                    vcol,
                                    op,
                                    order,
                                )
                                .unwrap_or(Cell::Missing)
                            }
                        })
                        .collect()
                };
                self.temp_counter += 1;
                let tname = format!("__00{:04}", self.temp_counter);
                let ds = self.dataset.as_mut().unwrap();
                ds.add_variable(tname.clone(), VariableType::Double, vals)?;
                if let Some(frame) = self.program_tempvars.last_mut() {
                    frame.push(tname.clone());
                }
                out.push(tname);
                continue;
            }
            if stripped.contains('#') || stripped.contains('.') {
                let eff_tok = if !stripped.contains('#') {
                    if let Some(rest_v) = stripped.strip_prefix("i.").or_else(|| stripped.strip_prefix("I.")) {
                        format!("ibn.{rest_v}")
                    } else {
                        tok.to_string()
                    }
                } else {
                    tok.to_string()
                };
                let (names, terms) = {
                    let ds = self.dataset.as_ref().unwrap();
                    expand_rhs_design(ds, &[eff_tok], &row_indices)?
                };
                if tsonly {
                    for nm in names {
                        out.push(nm);
                    }
                    continue;
                }
                for term in terms {
                    self.temp_counter += 1;
                    let tname = format!("__00{:04}", self.temp_counter);
                    let vals: Vec<Cell> = {
                        let ds = self.dataset.as_ref().unwrap();
                        (0..ds.row_count())
                            .map(|r| {
                                if !mask[r] {
                                    Cell::Missing
                                } else {
                                    term.eval(&ds.rows[r])
                                        .map(Cell::Number)
                                        .unwrap_or(Cell::Missing)
                                }
                            })
                            .collect()
                    };
                    let ds = self.dataset.as_mut().unwrap();
                    ds.add_variable(tname.clone(), VariableType::Double, vals)?;
                    if let Some(frame) = self.program_tempvars.last_mut() {
                        frame.push(tname.clone());
                    }
                    out.push(tname);
                }
                continue;
            }
            let ds = self.dataset.as_ref().unwrap();
            let cols = expand_varlist_columns(ds, stripped)?;
            for c in cols {
                out.push(ds.variables[c].name.clone());
            }
        }
        self.r_results.clear();
        self.r_results
            .insert("varlist".to_string(), Cell::String(out.join(" ")));
        Ok(())
    }

    pub(super) fn exec_frame_change(&mut self, target: &str) -> Result<(), String> {
        let target = target.trim();
        if target.is_empty() {
            return Err("frame change requires a frame name".to_string());
        }
        if target == self.current_frame {
            return Ok(());
        }
        if !self.frames.contains_key(target) {
            return Err(format!("frame {target} not found"));
        }
        self.sync_mi_chars();
        let current_ds = self.dataset.take();
        self.frames.insert(self.current_frame.clone(), current_ds);
        self.dataset = self.frames.remove(target).unwrap_or(None);
        self.current_frame = target.to_string();
        if let Some(ds) = self.dataset.clone() {
            self.hydrate_mi_from_characteristics(&ds);
        } else {
            self.mi.reset();
        }
        Ok(())
    }

    pub(super) fn exec_frame(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Check prefix form: `frame <name>: <cmd>`
        if let Some(colon_pos) = find_top_level_char(trimmed, ':') {
            let fname = trimmed[..colon_pos].trim();
            let subcmd = trimmed[colon_pos + 1..].trim();
            if !fname.is_empty() && !fname.contains(char::is_whitespace) {
                let orig = self.current_frame.clone();
                self.exec_frame_change(fname)?;
                let res = self.exec_command(subcmd, quiet);
                let _ = self.exec_frame_change(&orig);
                res?;
                return Ok(());
            }
        }
        let (raw_sub, raw_after) = split_word(trimmed);
        let (sub, after_owned) = if let Some(stripped) = raw_sub.strip_suffix(',') {
            (stripped, format!(",{raw_after}"))
        } else {
            (raw_sub, raw_after.to_string())
        };
        let after = after_owned.as_str();
        match sub.to_ascii_lowercase().as_str() {
            "create" => {
                let (fname, varlist_spec) = split_word(after.trim());
                if fname.is_empty() {
                    return Err("frame create requires a frame name".to_string());
                }
                if fname == self.current_frame || self.frames.contains_key(fname) {
                    return Err(format!("frame {fname} already exists"));
                }
                let varlist_spec = varlist_spec.trim();
                let ds_opt = if varlist_spec.is_empty() {
                    None
                } else {
                    let vars = parse_postfile_varlist(varlist_spec)?;
                    Some(Dataset {
                        release: Release::V118,
                        byte_order: ByteOrder::LittleEndian,
                        dataset_label: String::new(),
                        timestamp: None,
                        variables: vars,
                        rows: Vec::new(),
                        value_labels: Vec::new(),
                        characteristics: Vec::new(),
                        sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
                    })
                };
                self.frames.insert(fname.to_string(), ds_opt);
                Ok(())
            }
            "change" => self.exec_frame_change(after.trim()),
            "drop" => {
                let raw = after.trim();
                if raw.is_empty() {
                    return Err(rc_err(198, "frame drop requires a frame name"));
                }
                let tokens = split_names(raw);
                let mut to_drop: Vec<String> = Vec::new();
                for tok in &tokens {
                    if tok.contains('*') || tok.contains('?') {
                        let mut matched = false;
                        let mut keys: Vec<String> = self.frames.keys().cloned().collect();
                        keys.sort();
                        for k in keys {
                            if dm_utils::glob_match(tok, &k) && k != self.current_frame {
                                to_drop.push(k);
                                matched = true;
                            }
                        }
                        if !matched {
                            return Err(rc_err(111, format!("frame {tok} not found")));
                        }
                    } else {
                        if tok == &self.current_frame {
                            return Err(rc_err(198, format!("cannot drop current frame {tok}")));
                        }
                        if !self.frames.contains_key(tok) {
                            return Err(rc_err(111, format!("frame {tok} not found")));
                        }
                        to_drop.push(tok.clone());
                    }
                }
                for name in to_drop {
                    self.frames.remove(&name);
                }
                Ok(())
            }
            "rename" => {
                let toks = split_names(after.trim());
                if toks.len() != 2 {
                    return Err(rc_err(198, "frame rename requires <old> <new>"));
                }
                let (old_name, new_name) = (&toks[0], &toks[1]);
                if old_name == new_name {
                    return Ok(());
                }
                if new_name == &self.current_frame || self.frames.contains_key(new_name) {
                    return Err(rc_err(110, format!("frame {new_name} already exists")));
                }
                if old_name == &self.current_frame {
                    self.current_frame = new_name.clone();
                } else if let Some(ds_opt) = self.frames.remove(old_name) {
                    self.frames.insert(new_name.clone(), ds_opt);
                } else {
                    return Err(rc_err(111, format!("frame {old_name} not found")));
                }
                Ok(())
            }
            "copy" => {
                let (main, options) = split_comma(after);
                let replace = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                let toks = split_names(main);
                if toks.len() != 2 {
                    return Err("frame copy requires <from> <to>".to_string());
                }
                let src_ds = if toks[0] == self.current_frame {
                    self.dataset.clone()
                } else {
                    self.frames
                        .get(&toks[0])
                        .ok_or_else(|| format!("frame {} not found", toks[0]))?
                        .clone()
                };
                if toks[1] == self.current_frame {
                    if !replace {
                        return Err(format!("frame {} already exists", toks[1]));
                    }
                    self.dataset = src_ds;
                } else {
                    if self.frames.contains_key(&toks[1]) && !replace {
                        return Err(format!("frame {} already exists", toks[1]));
                    }
                    self.frames.insert(toks[1].clone(), src_ds);
                }
                Ok(())
            }
            "post" => {
                let (fname, exprs_str) = split_word(after.trim());
                if fname.is_empty() {
                    return Err("frame post requires a frame name".to_string());
                }
                let exprs = split_parenthesized_exprs(exprs_str.trim())?;
                let target_vars: Vec<VariableMeta> = if fname == self.current_frame {
                    self.dataset
                        .as_ref()
                        .ok_or_else(|| format!("frame {fname} has no variables"))?
                        .variables
                        .clone()
                } else {
                    self.frames
                        .get(fname)
                        .ok_or_else(|| format!("frame {fname} not found"))?
                        .as_ref()
                        .ok_or_else(|| format!("frame {fname} has no variables"))?
                        .variables
                        .clone()
                };
                if exprs.len() != target_vars.len() {
                    return Err(format!(
                        "frame post {fname}: expected {} expressions, got {}",
                        target_vars.len(),
                        exprs.len()
                    ));
                }
                let mut row = Vec::with_capacity(exprs.len());
                for (expr, vmeta) in exprs.iter().zip(&target_vars) {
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
                    row.push(crate::dataset::coerce_cell(cell, vmeta.storage_type));
                }
                if fname == self.current_frame {
                    if let Some(ds) = self.dataset.as_mut() {
                        ds.rows.push(row);
                    }
                } else if let Some(Some(ds)) = self.frames.get_mut(fname) {
                    ds.rows.push(row);
                }
                Ok(())
            }
            "putlabel" => {
                let (main, options) = split_comma(after);
                let mut into_frames: Vec<String> = Vec::new();
                let mut replace = false;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["into"]) {
                        into_frames = split_names(&inner);
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if into_frames.is_empty() {
                    return Err(rc_err(198, "option into() required"));
                }
                let lbl_tokens = split_names(main.trim());
                if lbl_tokens.is_empty() {
                    return Err(rc_err(198, "frame putlabel requires label names or _all"));
                }
                let to_copy: Vec<(String, Vec<(i32, String)>)> = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    if lbl_tokens.len() == 1 && lbl_tokens[0] == "_all" {
                        ds.value_labels
                            .iter()
                            .map(|vl| {
                                (
                                    vl.name().to_string(),
                                    vl.entries()
                                        .iter()
                                        .map(|e| (e.value(), e.label().to_string()))
                                        .collect(),
                                )
                            })
                            .collect()
                    } else {
                        let mut out = Vec::new();
                        for name in &lbl_tokens {
                            let vl = ds
                                .value_labels
                                .iter()
                                .find(|v| v.name() == name)
                                .ok_or_else(|| {
                                    rc_err(111, format!("value label {name} not found"))
                                })?;
                            out.push((
                                vl.name().to_string(),
                                vl.entries()
                                    .iter()
                                    .map(|e| (e.value(), e.label().to_string()))
                                    .collect(),
                            ));
                        }
                        out
                    }
                };
                for fname in &into_frames {
                    if fname == &self.current_frame {
                        continue;
                    }
                    let slot = self
                        .frames
                        .get_mut(fname)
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
                    for (name, entries) in &to_copy {
                        if target_ds.value_labels.iter().any(|v| v.name() == name) && !replace {
                            return Err(rc_err(
                                110,
                                format!("value label {name} already defined in frame {fname}"),
                            ));
                        }
                        target_ds.define_value_label(name, entries, replace);
                    }
                }
                Ok(())
            }
            "dir" => {
                let mut names: Vec<String> = self.frames.keys().cloned().collect();
                names.push(self.current_frame.clone());
                names.sort();
                self.r_results.clear();
                self.r_results.insert(
                    "currentframe".to_string(),
                    Cell::String(self.current_frame.clone()),
                );
                self.r_results
                    .insert("frames".to_string(), Cell::String(names.join(" ")));
                if !quiet {
                    for name in &names {
                        let (r, c, label) = if name == &self.current_frame {
                            self.dataset
                                .as_ref()
                                .map(|d| (d.row_count(), d.variables.len(), d.dataset_label.as_str()))
                                .unwrap_or((0, 0, ""))
                        } else {
                            self.frames
                                .get(name)
                                .and_then(|o| o.as_ref())
                                .map(|d| (d.row_count(), d.variables.len(), d.dataset_label.as_str()))
                                .unwrap_or((0, 0, ""))
                        };
                        let star = if name == &self.current_frame { "*" } else { " " };
                        if label.is_empty() {
                            println!("  {star} {name:<16} {r} x {c}");
                        } else {
                            println!("  {star} {name:<16} {r} x {c}; {label}");
                        }
                    }
                    println!();
                    println!("Note: Frames marked with * contain unsaved data.");
                }
                Ok(())
            }
            "put" => {
                // `[D] frame put [varlist] [if] [in], into(newframename)`
                let (main, options) = split_comma(after);
                let mut into_name: Option<String> = None;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["into"]) {
                        into_name = Some(strip_quotes(inner.trim()).to_string());
                    } else {
                        return Err(format!("frame put option is not implemented: {opt}"));
                    }
                }
                let target_name = into_name
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| crate::errors::rc_err(198, "frame put requires into(newframename)"))?;
                if target_name == self.current_frame || self.frames.contains_key(&target_name) {
                    return Err(crate::errors::rc_err(
                        110,
                        format!("frame {target_name} already exists"),
                    ));
                }
                let (var_part, qualifiers) = split_qualifiers(main.trim())?;
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let cols: Vec<usize> = if var_part.trim().is_empty() {
                    (0..ds.variables.len()).collect()
                } else {
                    expand_varlist_columns(ds, var_part.trim())?
                };
                let mask = self.selected_mask(ds, &qualifiers)?;
                let row_indices: Vec<usize> = mask
                    .into_iter()
                    .enumerate()
                    .filter_map(|(i, keep)| keep.then_some(i))
                    .collect();
                let mut new_vars = Vec::with_capacity(cols.len());
                let mut needed_vlbls = std::collections::HashSet::new();
                let mut kept_names = std::collections::HashSet::new();
                for &c in &cols {
                    let vm = ds.variables[c].clone();
                    if !vm.value_label.is_empty() {
                        needed_vlbls.insert(vm.value_label.clone());
                    }
                    kept_names.insert(vm.name.clone());
                    new_vars.push(vm);
                }
                let mut new_rows = Vec::with_capacity(row_indices.len());
                for &r in &row_indices {
                    let mut row = Vec::with_capacity(cols.len());
                    for &c in &cols {
                        row.push(ds.rows[r][c].clone());
                    }
                    new_rows.push(row);
                }
                let new_vlbls: Vec<_> = ds
                    .value_labels
                    .iter()
                    .filter(|vl| needed_vlbls.contains(vl.name()))
                    .cloned()
                    .collect();
                let new_chars: Vec<_> = ds
                    .characteristics
                    .iter()
                    .filter(|ch| match ch.target() {
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset => true,
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(v) => {
                            kept_names.contains(v)
                        }
                    })
                    .cloned()
                    .collect();
                let new_ds = Dataset {
                    release: ds.release,
                    byte_order: ds.byte_order,
                    dataset_label: ds.dataset_label.clone(),
                    timestamp: ds.timestamp,
                    variables: new_vars,
                    rows: new_rows,
                    value_labels: new_vlbls,
                    characteristics: new_chars,
                    sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
                };
                self.frames.insert(target_name, Some(new_ds));
                Ok(())
            }
            "describe" | "des" | "d" => {
                let (main, options) = split_comma(after);
                let mut only_frames: Option<Vec<String>> = None;
                let mut short = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "short" || low == "sh" || low == "sho" || low == "shor" {
                        short = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["frames", "frame", "fr"]) {
                        only_frames = Some(split_names(&inner));
                    } else if low == "varlist" || low == "simple" || low == "numbers" {
                        // accepted
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let (varlist_part, using_file) = if let Ok((before, after_u)) = split_using_clause(main.trim()) {
                    (before.trim().to_string(), Some(strip_quotes(after_u.trim()).to_string()))
                } else {
                    (main.trim().to_string(), None)
                };
                let entries: Vec<(String, Option<Dataset>)> = if let Some(raw_fn) = using_file {
                    let mut p = self.resolve_path(&raw_fn)?;
                    if p.extension().is_none() {
                        p.set_extension("dtas");
                    }
                    read_dtas(&p)?
                } else {
                    let mut names: Vec<String> = self.frames.keys().cloned().collect();
                    names.push(self.current_frame.clone());
                    names.sort();
                    names
                        .into_iter()
                        .map(|n| {
                            let ds = if n == self.current_frame {
                                self.dataset.clone()
                            } else {
                                self.frames.get(&n).cloned().flatten()
                            };
                            (n, ds)
                        })
                        .collect()
                };
                let filtered: Vec<(String, Option<Dataset>)> = entries
                    .into_iter()
                    .filter(|(n, _)| match &only_frames {
                        Some(list) => list.iter().any(|f| f == n),
                        None => true,
                    })
                    .collect();
                if !quiet {
                    for (fname, ds_opt) in &filtered {
                        describe_frame_dataset(fname, ds_opt.as_ref(), &varlist_part, short)?;
                    }
                }
                Ok(())
            }
            "save" => {
                let (main, options) = split_comma(after);
                let raw_fn = strip_quotes(main.trim());
                if raw_fn.is_empty() {
                    return Err(rc_err(198, "frames save requires a filename"));
                }
                let mut path = self.resolve_path(raw_fn)?;
                if path.extension().is_none() {
                    path.set_extension("dtas");
                }
                let display_fn = path
                    .file_name()
                    .map(|n| n.to_string_lossy().to_string())
                    .unwrap_or_else(|| raw_fn.to_string());
                let mut replace = false;
                let mut linked = false;
                let mut relaxed = false;
                let mut req_frames: Option<Vec<String>> = None;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "replace" {
                        replace = true;
                    } else if low == "linked" || low == "link" {
                        linked = true;
                    } else if low == "relaxed" || low == "relax" {
                        relaxed = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["frames", "frame", "fr"]) {
                        req_frames = Some(split_names(&inner));
                    } else if parse_paren_option(&opt, &["complevel", "comp"]).is_some()
                        || low == "emptyok"
                        || low == "high"
                        || low == "low"
                    {
                        // accepted
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let existed = path.exists();
                if existed && !replace {
                    return Err(rc_err(602, format!("file {display_fn} already exists")));
                }
                let mut frame_names: Vec<String> = if let Some(list) = req_frames {
                    list
                } else {
                    let mut all: Vec<String> = self.frames.keys().cloned().collect();
                    all.push(self.current_frame.clone());
                    all.sort();
                    all
                };
                if linked {
                    let mut idx = 0usize;
                    while idx < frame_names.len() {
                        let cur = frame_names[idx].clone();
                        idx += 1;
                        let ds_opt = if cur == self.current_frame {
                            self.dataset.as_ref()
                        } else {
                            self.frames.get(&cur).and_then(|o| o.as_ref())
                        };
                        if let Some(ds) = ds_opt {
                            for ch in &ds.characteristics {
                                if ch.name() == "_frlink_frame" {
                                    let target = ch.value().trim().to_string();
                                    if !target.is_empty() && !frame_names.contains(&target) {
                                        let exists = target == self.current_frame
                                            || self.frames.contains_key(&target);
                                        if !exists {
                                            if !relaxed {
                                                if !quiet {
                                                    println!("linked frame does not exist");
                                                    println!("    Frame {target} is linked from frame {cur}, but frame {target} does not exist.");
                                                    println!("    Use option relaxed if you wish to ignore this error and proceed anyway.");
                                                }
                                                return Err(rc_err(111, format!("frame {target} not found")));
                                            }
                                        } else {
                                            frame_names.push(target);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                let mut entries: Vec<(String, Option<Dataset>)> = Vec::new();
                for fname in &frame_names {
                    if fname == &self.current_frame {
                        entries.push((fname.clone(), self.dataset.clone()));
                    } else if let Some(slot) = self.frames.get(fname) {
                        entries.push((fname.clone(), slot.clone()));
                    } else {
                        return Err(rc_err(111, format!("frame {fname} not found")));
                    }
                }
                if !existed && !quiet {
                    println!("(file {display_fn} not found)");
                }
                write_dtas(&path, &entries)?;
                self.r_results.clear();
                self.r_results
                    .insert("frames".to_string(), Cell::String(frame_names.join(" ")));
                if let Some(first) = frame_names.first() {
                    self.r_results
                        .insert("first".to_string(), Cell::String(first.clone()));
                }
                self.r_results
                    .insert("complevel".to_string(), Cell::Number(1.0));
                self.r_results
                    .insert("fn".to_string(), Cell::String(display_fn.clone()));
                if !quiet {
                    println!("file {display_fn} saved");
                }
                Ok(())
            }
            "use" => {
                let (main, options) = split_comma(after);
                let raw_fn = strip_quotes(main.trim());
                if raw_fn.is_empty() {
                    return Err(rc_err(198, "frames use requires a filename"));
                }
                let mut path = self.resolve_path(raw_fn)?;
                if path.extension().is_none() {
                    path.set_extension("dtas");
                }
                let display_fn = path
                    .file_name()
                    .map(|n| n.to_string_lossy().to_string())
                    .unwrap_or_else(|| raw_fn.to_string());
                if !path.exists() {
                    return Err(rc_err(601, format!("file {display_fn} not found")));
                }
                let mut clear = false;
                let mut replace = false;
                let mut req_frames: Option<Vec<String>> = None;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "clear" {
                        clear = true;
                    } else if low == "replace" {
                        replace = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["frames", "frame", "fr"]) {
                        req_frames = Some(split_names(&inner));
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let all_entries: Vec<(String, Option<Dataset>)> = read_dtas(&path)?;
                if let Some(ref list) = req_frames {
                    for rf in list {
                        if !all_entries.iter().any(|(n, _)| n == rf) {
                            return Err(rc_err(
                                111,
                                format!("frame {rf} not found in {}", path.display()),
                            ));
                        }
                    }
                }
                let loaded: Vec<(String, Option<Dataset>)> = all_entries
                    .into_iter()
                    .filter(|(n, _)| match &req_frames {
                        Some(list) => list.iter().any(|f| f == n),
                        None => true,
                    })
                    .collect();
                if !clear && !replace {
                    for (fname, _) in &loaded {
                        if fname == &self.current_frame || self.frames.contains_key(fname) {
                            if !quiet {
                                println!("frames in memory are in conflict with frames on disk");
                                println!("    Frame {fname} is already in memory. Specify option clear to clear all");
                                println!("    frames or option replace to replace only the frames in conflict.");
                            }
                            return Err(rc_err(4, format!("frame {fname} already in memory")));
                        }
                    }
                }
                let mut loaded_names = Vec::new();
                if clear {
                    self.frames.clear();
                    if let Some((first_name, first_ds)) = loaded.first() {
                        self.current_frame = first_name.clone();
                        self.dataset = first_ds.clone();
                        loaded_names.push(first_name.clone());
                        for (fname, ds_opt) in loaded.iter().skip(1) {
                            self.frames.insert(fname.clone(), ds_opt.clone());
                            loaded_names.push(fname.clone());
                        }
                    }
                } else {
                    for (fname, ds_opt) in &loaded {
                        if fname == &self.current_frame {
                            self.dataset = ds_opt.clone();
                        } else {
                            self.frames.insert(fname.clone(), ds_opt.clone());
                        }
                        loaded_names.push(fname.clone());
                    }
                }
                if !quiet {
                    for (fname, ds_opt) in &loaded {
                        let (r, c, lbl) = ds_opt
                            .as_ref()
                            .map(|d| (d.row_count(), d.variables.len(), d.dataset_label.as_str()))
                            .unwrap_or((0, 0, ""));
                        if lbl.is_empty() {
                            println!("  {:<12} {} x {}", fname, r, c);
                        } else {
                            println!("  {:<12} {} x {}; {}", fname, r, c, lbl);
                        }
                    }
                }
                self.r_results.clear();
                self.r_results
                    .insert("frames".to_string(), Cell::String(loaded_names.join(" ")));
                self.r_results
                    .insert("fn".to_string(), Cell::String(display_fn));
                Ok(())
            }
            "modify" => {
                let (main, options) = split_comma(after);
                let raw_fn = if let Ok((_, after_u)) = split_using_clause(main.trim()) {
                    strip_quotes(after_u.trim()).to_string()
                } else {
                    strip_quotes(main.trim()).to_string()
                };
                if raw_fn.is_empty() {
                    return Err(rc_err(198, "frames modify requires 'using filename'"));
                }
                let mut path = self.resolve_path(&raw_fn)?;
                if path.extension().is_none() {
                    path.set_extension("dtas");
                }
                let display_fn = path
                    .file_name()
                    .map(|n| n.to_string_lossy().to_string())
                    .unwrap_or_else(|| raw_fn.to_string());
                let mut add_frames: Vec<String> = Vec::new();
                let mut add_replace = false;
                let mut drop_frames: Vec<String> = Vec::new();
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                        let (a_main, a_opts) = split_comma(&inner);
                        add_frames.extend(split_names(a_main.trim()));
                        if split_option_tokens(a_opts)
                            .iter()
                            .any(|o| o.eq_ignore_ascii_case("replace"))
                        {
                            add_replace = true;
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["drop"]) {
                        drop_frames.extend(split_names(inner.trim()));
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let mut entries = read_dtas(&path)?;
                let mut added: Vec<String> = Vec::new();
                let mut replaced: Vec<String> = Vec::new();
                let mut dropped: Vec<String> = Vec::new();
                for fname in &add_frames {
                    let ds_opt = if fname == &self.current_frame {
                        self.dataset.clone()
                    } else {
                        self.frames
                            .get(fname)
                            .ok_or_else(|| rc_err(111, format!("frame {fname} not found")))?
                            .clone()
                    };
                    if let Some(pos) = entries.iter().position(|(n, _)| n == fname) {
                        if !add_replace {
                            return Err(rc_err(
                                110,
                                format!("frame {fname} already exists in {display_fn}"),
                            ));
                        }
                        entries[pos].1 = ds_opt;
                        replaced.push(fname.clone());
                        if !quiet {
                            println!("  frame {fname} replaced");
                        }
                    } else {
                        entries.push((fname.clone(), ds_opt));
                        added.push(fname.clone());
                        if !quiet {
                            println!("  frame {fname} added");
                        }
                    }
                }
                for fname in &drop_frames {
                    if let Some(pos) = entries.iter().position(|(n, _)| n == fname) {
                        entries.remove(pos);
                        dropped.push(fname.clone());
                        if !quiet {
                            println!("  frame {fname} dropped");
                        }
                    }
                }
                write_dtas(&path, &entries)?;
                self.r_results.clear();
                if !added.is_empty() {
                    self.r_results
                        .insert("added".to_string(), Cell::String(added.join(" ")));
                }
                if !replaced.is_empty() {
                    self.r_results
                        .insert("replaced".to_string(), Cell::String(replaced.join(" ")));
                }
                if !dropped.is_empty() {
                    self.r_results
                        .insert("dropped".to_string(), Cell::String(dropped.join(" ")));
                }
                self.r_results
                    .insert("fn".to_string(), Cell::String(display_fn.clone()));
                if !quiet {
                    println!("file {display_fn} saved");
                }
                Ok(())
            }
            "reset" => {
                self.frames.clear();
                self.current_frame = "default".to_string();
                self.dataset = None;
                Ok(())
            }
            "" | "pwf" => {
                self.r_results.clear();
                self.r_results.insert(
                    "currentframe".to_string(),
                    Cell::String(self.current_frame.clone()),
                );
                if !quiet {
                    println!("  (current frame is {})", self.current_frame);
                }
                Ok(())
            }
            other => Err(subcommand_err("frame", other)),
        }
    }

    /// `[D] frlink`: link observations in the current frame to another frame without reordering.
    pub(super) fn exec_frlink(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (sub, varlist_str) = split_word(main.trim());
        let sub_low = sub.to_ascii_lowercase();
        if !matches!(sub_low.as_str(), "1:1" | "m:1") {
            return Err(subcommand_err("frlink", sub));
        }
        let is_one_to_one = sub_low == "1:1";

        let mut target_frame: Option<String> = None;
        let mut target_vars_spec: Option<String> = None;
        let mut gen_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["frame", "fr"]) {
                let (fname, rem) = split_word(inner.trim());
                target_frame = Some(fname.to_string());
                if !rem.trim().is_empty() {
                    target_vars_spec = Some(rem.trim().to_string());
                }
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_name = Some(inner.trim().to_string());
            } else {
                return Err(format!("frlink option is not implemented: {opt}"));
            }
        }
        let target_frame = target_frame
            .filter(|s| !s.is_empty())
            .ok_or_else(|| crate::errors::rc_err(198, "frlink requires frame(framename)"))?;
        let link_var = gen_name
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| target_frame.clone());

        let target_ds = if target_frame == self.current_frame {
            self.dataset
                .as_ref()
                .ok_or_else(|| crate::errors::rc_err(111, format!("frame {target_frame} is empty")))?
                .clone()
        } else {
            self.frames
                .get(&target_frame)
                .ok_or_else(|| {
                    crate::errors::rc_err(111, format!("frame {target_frame} not found"))
                })?
                .as_ref()
                .ok_or_else(|| crate::errors::rc_err(111, format!("frame {target_frame} is empty")))?
                .clone()
        };

        let cur_ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if cur_ds.variable_index(&link_var).is_some() {
            return Err(crate::errors::rc_err(
                110,
                format!("variable {link_var} already defined"),
            ));
        }
        let cur_cols = expand_varlist_columns(cur_ds, varlist_str.trim())?;
        if cur_cols.is_empty() {
            return Err(crate::errors::rc_err(100, "frlink requires a varlist"));
        }
        let tgt_spec = target_vars_spec.as_deref().unwrap_or(varlist_str.trim());
        let tgt_cols = expand_varlist_columns(&target_ds, tgt_spec)?;
        if cur_cols.len() != tgt_cols.len() {
            return Err(crate::errors::rc_err(
                198,
                "frlink varlist and frame matchvarlist must have the same number of variables",
            ));
        }

        let cell_key = |c: &Cell| -> String {
            match c {
                Cell::Number(v) => {
                    let b = if *v == 0.0 { 0u64 } else { v.to_bits() };
                    format!("N:{b:016x}")
                }
                Cell::String(s) => format!("S:{s}"),
                Cell::Missing => "M:.".to_string(),
                Cell::ExtendedMissing(mv) => format!("M:{}", mv.code()),
            }
        };

        // Index target frame rows; enforce uniqueness in target frame (required by both 1:1 and m:1)
        let mut tgt_map: HashMap<Vec<String>, usize> =
            HashMap::with_capacity(target_ds.row_count());
        for (r, row) in target_ds.rows.iter().enumerate() {
            let key: Vec<String> = tgt_cols.iter().map(|&c| cell_key(&row[c])).collect();
            if tgt_map.insert(key, r + 1).is_some() {
                return Err(crate::errors::rc_err(
                    459,
                    format!(
                        "variables do not uniquely identify observations in frame {target_frame}"
                    ),
                ));
            }
        }

        let mut seen_cur: std::collections::HashSet<Vec<String>> = std::collections::HashSet::new();
        let mut link_vals = Vec::with_capacity(cur_ds.row_count());
        let mut unmatched = 0usize;
        let mut matched = 0usize;
        for row in &cur_ds.rows {
            let key: Vec<String> = cur_cols.iter().map(|&c| cell_key(&row[c])).collect();
            if is_one_to_one && !seen_cur.insert(key.clone()) {
                return Err(crate::errors::rc_err(
                    459,
                    "variables do not uniquely identify observations in current frame",
                ));
            }
            if let Some(&tgt_row_1based) = tgt_map.get(&key) {
                link_vals.push(Cell::Number(tgt_row_1based as f64));
                matched += 1;
            } else {
                link_vals.push(Cell::Missing);
                unmatched += 1;
            }
        }

        let ds = self.dataset.as_mut().unwrap();
        let link_ty = if target_ds.row_count() <= 100 {
            VariableType::Byte
        } else if target_ds.row_count() <= 32_740 {
            VariableType::Int
        } else {
            VariableType::Long
        };
        ds.add_variable(link_var.clone(), link_ty, link_vals)?;
        if let Some(v) = ds.variables.last_mut() {
            v.format = "%10.0g".to_string();
        }
        let tgt_key_names: String = tgt_cols
            .iter()
            .map(|&c| target_ds.variables[c].name.as_str())
            .collect::<Vec<_>>()
            .join(" ");
        let _ = ds.set_characteristic(
            dta::stata::dta::characteristic::CharacteristicTarget::Variable(link_var.clone()),
            "_frlink_frame",
            &target_frame,
        );
        let _ = ds.set_characteristic(
            dta::stata::dta::characteristic::CharacteristicTarget::Variable(link_var.clone()),
            "_frlink_keys",
            &tgt_key_names,
        );
        self.r_results.clear();
        self.r_results
            .insert("unmatched".to_string(), Cell::Number(unmatched as f64));
        self.r_results
            .insert("matched".to_string(), Cell::Number(matched as f64));
        if !quiet && !self.options.quiet {
            if unmatched == 0 {
                println!(
                    "  (all observations in frame {} matched)",
                    self.current_frame
                );
            } else {
                println!(
                    "  ({unmatched} observations in frame {} unmatched)",
                    self.current_frame
                );
            }
        }
        Ok(())
    }

    /// `[D] frget`: copy variables from a linked frame into the current frame.
    pub(super) fn exec_frget(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut from_var: Option<String> = None;
        let mut prefix = String::new();
        let mut suffix = String::new();
        let mut exclude_spec = String::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["from"]) {
                from_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["prefix", "pre"]) {
                prefix = strip_quotes(inner.trim()).to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["suffix", "suf"]) {
                suffix = strip_quotes(inner.trim()).to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["exclude", "excl"]) {
                exclude_spec = inner.trim().to_string();
            } else {
                return Err(format!("frget option is not implemented: {opt}"));
            }
        }
        let link_var = from_var
            .filter(|s| !s.is_empty())
            .ok_or_else(|| crate::errors::rc_err(198, "frget requires from(linkvar)"))?;

        let (link_col, target_frame, link_keys) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&link_var)?;
            let canonical_link = ds.variables[col].name.clone();
            let frame_name = ds
                .characteristics
                .iter()
                .find(|c| {
                    matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(v)
                            if v == &canonical_link
                    ) && c.name() == "_frlink_frame"
                })
                .map(|c| c.value().trim().to_string())
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| canonical_link.clone());
            let keys: std::collections::HashSet<String> = ds
                .characteristics
                .iter()
                .find(|c| {
                    matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Variable(v)
                            if v == &canonical_link
                    ) && c.name() == "_frlink_keys"
                })
                .map(|c| {
                    c.value()
                        .split_whitespace()
                        .map(|s| s.to_string())
                        .collect()
                })
                .unwrap_or_default();
            (col, frame_name, keys)
        };

        let target_ds = if target_frame == self.current_frame {
            self.dataset
                .as_ref()
                .ok_or_else(|| crate::errors::rc_err(111, format!("frame {target_frame} is empty")))?
                .clone()
        } else {
            self.frames
                .get(&target_frame)
                .ok_or_else(|| {
                    crate::errors::rc_err(111, format!("frame {target_frame} not found"))
                })?
                .as_ref()
                .ok_or_else(|| crate::errors::rc_err(111, format!("frame {target_frame} is empty")))?
                .clone()
        };

        let excluded: std::collections::HashSet<usize> = if exclude_spec.trim().is_empty() {
            std::collections::HashSet::new()
        } else {
            expand_varlist_columns(&target_ds, exclude_spec.trim())?
                .into_iter()
                .collect()
        };

        // Parse pairs: either `newvar=oldvar` or varlist tokens in target frame.
        // Normalize spaces around `=` so `a = b` is treated as `a=b`.
        let raw_tokens: Vec<&str> = main.split_whitespace().collect();
        let mut combined: Vec<String> = Vec::new();
        let mut idx = 0usize;
        while idx < raw_tokens.len() {
            if raw_tokens[idx] == "=" && !combined.is_empty() && idx + 1 < raw_tokens.len() {
                let prev = combined.pop().unwrap();
                combined.push(format!("{prev}={}", raw_tokens[idx + 1]));
                idx += 2;
            } else if raw_tokens[idx].ends_with('=') && idx + 1 < raw_tokens.len() {
                combined.push(format!("{}{}", raw_tokens[idx], raw_tokens[idx + 1]));
                idx += 2;
            } else {
                combined.push(raw_tokens[idx].to_string());
                idx += 1;
            }
        }
        if combined.is_empty() {
            return Err(crate::errors::rc_err(100, "frget requires a varlist or newvar=oldvar"));
        }

        // Resolve (new_name, target_col_idx) pairs
        let mut copy_plan: Vec<(String, usize)> = Vec::new();
        for item in &combined {
            if let Some((lhs, rhs)) = item.split_once('=') {
                let new_name = lhs.trim().to_string();
                let old_name = rhs.trim();
                let tcol = target_ds.column_index(old_name)?;
                copy_plan.push((new_name, tcol));
            } else {
                let cols = expand_varlist_columns(&target_ds, item)?;
                for c in cols {
                    let orig = &target_ds.variables[c].name;
                    if orig.starts_with('_') || excluded.contains(&c) || link_keys.contains(orig) {
                        continue;
                    }
                    let new_name = format!("{prefix}{orig}{suffix}");
                    copy_plan.push((new_name, c));
                }
            }
        }

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut created: Vec<String> = Vec::new();
        let mut sources: Vec<String> = Vec::new();
        let nrows = ds.row_count();
        for (new_name, tcol) in copy_plan {
            if ds.variable_index(&new_name).is_some() {
                return Err(crate::errors::rc_err(
                    110,
                    format!("variable {new_name} already defined"),
                ));
            }
            let tmeta = &target_ds.variables[tcol];
            let is_str = matches!(
                tmeta.storage_type,
                VariableType::FixedString(_) | VariableType::LongString
            );
            let mut vals = Vec::with_capacity(nrows);
            for r in 0..nrows {
                let cell = match ds.rows[r][link_col].as_number() {
                    Some(pos) if pos >= 1.0 && (pos as usize) <= target_ds.row_count() => {
                        target_ds.rows[(pos as usize) - 1][tcol].clone()
                    }
                    _ => {
                        if is_str {
                            Cell::String(String::new())
                        } else {
                            Cell::Missing
                        }
                    }
                };
                vals.push(cell);
            }
            ds.add_variable(new_name.clone(), tmeta.storage_type, vals)?;
            let new_idx = ds.variables.len() - 1;
            ds.variables[new_idx].format = tmeta.format.clone();
            ds.variables[new_idx].label = tmeta.label.clone();
            if !tmeta.value_label.is_empty() {
                ds.variables[new_idx].value_label = tmeta.value_label.clone();
                if !ds
                    .value_labels
                    .iter()
                    .any(|vl| vl.name() == tmeta.value_label)
                {
                    if let Some(vl) = target_ds
                        .value_labels
                        .iter()
                        .find(|vl| vl.name() == tmeta.value_label)
                    {
                        ds.value_labels.push(vl.clone());
                    }
                }
            }
            sources.push(tmeta.name.clone());
            created.push(new_name);
        }

        self.r_results.clear();
        self.r_results
            .insert("k".to_string(), Cell::Number(created.len() as f64));
        self.r_results
            .insert("newlist".to_string(), Cell::String(created.join(" ")));
        self.r_results
            .insert("srclist".to_string(), Cell::String(sources.join(" ")));
        if !quiet && !self.options.quiet {
            let noun = if created.len() == 1 {
                "variable"
            } else {
                "variables"
            };
            println!("  ({} {noun} copied from linked frame)", created.len());
        }
        Ok(())
    }

    pub(super) fn exec_mark(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut zeroweight = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("zeroweight") {
                zeroweight = true;
            } else {
                return Err(format!("mark option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let vname = var_str.trim();
        if vname.is_empty() {
            return Err("mark requires a variable name".to_string());
        }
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
        let (mask, w_vals) = {
            let ds = self.dataset.as_ref().unwrap();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let wv: Option<Vec<Option<f64>>> = match weight_raw {
                Some((_, ref wvar)) => {
                    let wcol = ds.column_index(wvar)?;
                    Some(ds.rows.iter().map(|r| r[wcol].as_number()).collect())
                }
                None => None,
            };
            (mask, wv)
        };
        let ds = self.dataset.as_mut().unwrap();
        let existing_col = ds.variable_index(vname);
        let col_idx = match existing_col {
            Some(c) => c,
            None => {
                ds.variables.push(VariableMeta {
                    name: vname.to_string(),
                    storage_type: VariableType::Byte,
                    format: default_format(VariableType::Byte).to_string(),
                    value_label: String::new(),
                    label: String::new(),
                });
                for row in &mut ds.rows {
                    row.push(Cell::Number(0.0));
                }
                ds.variables.len() - 1
            }
        };
        for (i, row) in ds.rows.iter_mut().enumerate() {
            let mut keep = mask[i];
            if keep {
                if let Some(ref wv) = w_vals {
                    match wv[i] {
                        Some(w) if zeroweight || w > 0.0 => {}
                        _ => keep = false,
                    }
                }
            }
            row[col_idx] = Cell::Number(if keep { 1.0 } else { 0.0 });
        }
        Ok(())
    }

    pub(super) fn exec_markout(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut strok = false;
        let mut sysmissok = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("strok") {
                strok = true;
            } else if opt.eq_ignore_ascii_case("sysmissok") {
                sysmissok = true;
            } else {
                return Err(format!("markout option is not implemented: {opt}"));
            }
        }
        let tokens = split_names(main);
        let Some((markvar, varlist)) = tokens.split_first() else {
            return Err("markout requires a mark variable name".to_string());
        };
        let Some(ds) = self.dataset.as_mut() else {
            return Ok(());
        };
        if ds.row_count() == 0 {
            return Ok(());
        }
        let mcol = ds.column_index(markvar)?;
        let check_cols = if varlist.is_empty() {
            Vec::new()
        } else {
            // Strip factor-variable / time-series prefixes (`i.x`, `c.x`, `1.x`, `i.a#c.b`)
            let mut plain_tokens = Vec::new();
            for tok in varlist {
                for part in tok.split('#').filter(|s| !s.is_empty()) {
                    let base = part.rsplit('.').next().unwrap_or(part);
                    if !base.is_empty() {
                        plain_tokens.push(base.to_string());
                    }
                }
            }
            expand_varlist_columns(ds, &plain_tokens.join(" "))?
        };
        for row in &mut ds.rows {
            if row[mcol].as_number().unwrap_or(0.0) == 0.0 {
                continue;
            }
            let mut bad = false;
            for &c in &check_cols {
                match &row[c] {
                    Cell::Missing => {
                        if !sysmissok {
                            bad = true;
                            break;
                        }
                    }
                    Cell::ExtendedMissing(_) => {
                        bad = true;
                        break;
                    }
                    Cell::String(s) => {
                        if !strok && s.is_empty() {
                            bad = true;
                            break;
                        }
                    }
                    Cell::Number(_) => {}
                }
            }
            if bad {
                row[mcol] = Cell::Number(0.0);
            }
        }
        Ok(())
    }

    pub(super) fn exec_marksample(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let vname = main.trim();
        if vname.is_empty() {
            return Err("marksample requires a variable name".to_string());
        }
        let mut strok = false;
        let mut novarlist = false;
        let mut zeroweight = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low.len() >= 3 && "strok".starts_with(&low) {
                strok = true;
            } else if low.len() >= 3 && "novarlist".starts_with(&low) {
                novarlist = true;
            } else if low.len() >= 5 && "zeroweight".starts_with(&low) {
                zeroweight = true;
            } else {
                return Err(format!("marksample option is not implemented: {opt}"));
            }
        }
        self.temp_counter += 1;
        let temp_name = format!("__00{:04}", self.temp_counter);
        if let Some(frame) = self.program_tempvars.last_mut() {
            frame.push(temp_name.clone());
        }
        self.locals.insert(vname.to_string(), temp_name.clone());
        let if_cl = self.locals.get("if").cloned().unwrap_or_default();
        let in_cl = self.locals.get("in").cloned().unwrap_or_default();
        let wt = self.locals.get("weight").cloned().unwrap_or_default();
        let ex = self.locals.get("exp").cloned().unwrap_or_default();
        let mut mark_cmd = format!("{temp_name} {if_cl} {in_cl}");
        if !wt.trim().is_empty() && !ex.trim().is_empty() {
            mark_cmd.push_str(&format!(" [{wt}{ex}]"));
        }
        if zeroweight {
            mark_cmd.push_str(", zeroweight");
        }
        self.exec_mark(&mark_cmd)?;

        if !novarlist {
            let vlist = self.locals.get("varlist").cloned().unwrap_or_default();
            if !vlist.trim().is_empty() {
                let mut mo_cmd = format!("{temp_name} {vlist}");
                if strok {
                    mo_cmd.push_str(", strok");
                }
                self.exec_markout(&mo_cmd)?;
            }
        }
        Ok(())
    }

    pub(super) fn exec_char(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let trimmed = rest.trim();
        let (first, after) = split_word(trimmed);
        let lower = first.to_ascii_lowercase();
        if lower == "list" || lower == "l" {
            let _ = quiet;
            return Ok(());
        }
        if lower == "rename" {
            let parts = split_quoted_tokens(after.trim());
            if parts.len() == 2 {
                if let Some(ds) = self.dataset.as_mut() {
                    let old_t = if parts[0].eq_ignore_ascii_case("_dta") {
                        CharacteristicTarget::Dataset
                    } else {
                        CharacteristicTarget::Variable(parts[0].clone())
                    };
                    let new_t = if parts[1].eq_ignore_ascii_case("_dta") {
                        CharacteristicTarget::Dataset
                    } else {
                        CharacteristicTarget::Variable(parts[1].clone())
                    };
                    let moved: Vec<(String, String)> = ds
                        .characteristics
                        .iter()
                        .filter(|c| c.target() == &old_t)
                        .map(|c| (c.name().to_string(), c.value().to_string()))
                        .collect();
                    ds.characteristics.retain(|c| c.target() != &old_t);
                    for (cname, val) in moved {
                        ds.set_characteristic(new_t.clone(), &cname, &val)?;
                    }
                }
            }
            return Ok(());
        }
        if lower == "copy" {
            let parts = split_quoted_tokens(after.trim());
            if parts.len() == 2 {
                if let Some(ds) = self.dataset.as_mut() {
                    let old_t = if parts[0].eq_ignore_ascii_case("_dta") {
                        CharacteristicTarget::Dataset
                    } else {
                        CharacteristicTarget::Variable(parts[0].clone())
                    };
                    let new_t = if parts[1].eq_ignore_ascii_case("_dta") {
                        CharacteristicTarget::Dataset
                    } else {
                        CharacteristicTarget::Variable(parts[1].clone())
                    };
                    let copied: Vec<(String, String)> = ds
                        .characteristics
                        .iter()
                        .filter(|c| c.target() == &old_t)
                        .map(|c| (c.name().to_string(), c.value().to_string()))
                        .collect();
                    for (cname, val) in copied {
                        ds.set_characteristic(new_t.clone(), &cname, &val)?;
                    }
                }
            }
            return Ok(());
        }
        let spec = if lower == "define" || lower == "def" {
            after.trim()
        } else {
            trimmed
        };
        let (lhs, val) = split_word(spec);
        if let (Some(lb), Some(rb)) = (lhs.find('['), lhs.rfind(']')) {
            if rb > lb {
                let var = lhs[..lb].trim().to_string();
                let cname = lhs[lb + 1..rb].trim().to_string();
                let text = strip_quotes(val.trim()).to_string();
                if let Some(ds) = self.dataset.as_mut() {
                    let target = if var.eq_ignore_ascii_case("_dta") {
                        CharacteristicTarget::Dataset
                    } else {
                        let resolved = ds
                            .column_index(&var)
                            .map(|i| ds.variables[i].name.clone())
                            .unwrap_or(var);
                        CharacteristicTarget::Variable(resolved)
                    };
                    ds.set_characteristic(target, &cname, &text)?;
                }
            }
        }
        Ok(())
    }

    /// `[D] notes` / `note`: attach, list, or drop dataset and variable notes
    /// (stored as `note0`, `note1`, ... characteristics per Stata specification).
    pub(super) fn exec_notes(
        &mut self,
        command: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let strip_smcl_display = |s: &str| -> String {
            let mut out = String::with_capacity(s.len());
            let mut chars = s.chars().peekable();
            while let Some(ch) = chars.next() {
                if ch == '{' {
                    let mut buf = String::new();
                    let mut found_close = false;
                    for c in chars.by_ref() {
                        if c == '}' {
                            found_close = true;
                            break;
                        }
                        buf.push(c);
                    }
                    if found_close {
                        if let Some(colon) = buf.find(':') {
                            out.push_str(buf[colon + 1..].trim());
                        } else {
                            out.push('{');
                            out.push_str(&buf);
                            out.push('}');
                        }
                    } else {
                        out.push('{');
                        out.push_str(&buf);
                    }
                } else {
                    out.push(ch);
                }
            }
            out
        };
        let expand_ts = |s: &str| -> String {
            if s.starts_with("TS ") || s == "TS" {
                let secs = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map(|d| d.as_secs())
                    .unwrap_or(0);
                let days = secs / 86_400;
                let sod = secs % 86_400;
                let hour = sod / 3_600;
                let min = (sod % 3_600) / 60;
                let z = days as i64 + 719_468;
                let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
                let doe = (z - era * 146_097) as u64;
                let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
                let y = yoe as i64 + era * 400;
                let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
                let mp = (5 * doy + 2) / 153;
                let d = doy - (153 * mp + 2) / 5 + 1;
                let m = if mp < 10 { mp + 3 } else { mp - 9 };
                let y = if m <= 2 { y + 1 } else { y };
                const MONTHS: [&str; 12] = [
                    "Jan", "Feb", "Mar", "Apr", "May", "Jun",
                    "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
                ];
                let ts = format!("{d} {} {y} {hour:02}:{min:02}", MONTHS[(m - 1) as usize]);
                if s == "TS" {
                    ts
                } else {
                    format!("{ts} {}", &s[3..])
                }
            } else {
                s.to_string()
            }
        };
        let resolve_target = |ds: &Dataset, tok: &str| -> Result<CharacteristicTarget, String> {
            if tok.eq_ignore_ascii_case("_dta") {
                Ok(CharacteristicTarget::Dataset)
            } else if let Ok(idx) = ds.column_index(tok) {
                Ok(CharacteristicTarget::Variable(ds.variables[idx].name.clone()))
            } else if tok.eq_ignore_ascii_case("dta") {
                Ok(CharacteristicTarget::Dataset)
            } else {
                Err(rc_err(111, format!("variable {tok} not found")))
            }
        };
        let collect_notes = |ds: &Dataset, filter_target: Option<&CharacteristicTarget>| -> Vec<(String, Vec<(usize, String)>)> {
            let mut order: Vec<String> = Vec::new();
            let mut map: HashMap<String, Vec<(usize, String)>> = HashMap::new();
            for c in &ds.characteristics {
                if !c.name().starts_with("note") || c.name() == "note0" {
                    continue;
                }
                if let Some(ft) = filter_target {
                    if c.target() != ft {
                        continue;
                    }
                }
                if let Ok(num) = c.name()[4..].parse::<usize>() {
                    let tname = c.target().as_variable_name().to_string();
                    if !map.contains_key(&tname) {
                        order.push(tname.clone());
                    }
                    map.entry(tname).or_default().push((num, c.value().to_string()));
                }
            }
            let mut out = Vec::with_capacity(order.len());
            for t in order {
                let mut items = map.remove(&t).unwrap_or_default();
                items.sort_by_key(|(n, _)| *n);
                out.push((t, items));
            }
            out
        };

        let cmd_low = command.to_ascii_lowercase();
        let trimmed = rest.trim();
        let (sub, after_sub) = split_word(trimmed);
        let sub_low = sub.to_ascii_lowercase();

        // Handle `notes replace <target> in <num>: <text>`
        if sub_low == "replace" || sub_low == "repl" || sub_low == "rep" {
            let colon_pos = after_sub
                .find(':')
                .ok_or_else(|| rc_err(198, "notes replace requires ':'"))?;
            let lhs = after_sub[..colon_pos].trim();
            let rhs = expand_ts(after_sub[colon_pos + 1..].trim());
            let parts: Vec<&str> = lhs.split_whitespace().collect();
            if parts.len() != 3 || !parts[1].eq_ignore_ascii_case("in") {
                return Err(rc_err(198, "notes replace syntax: notes replace <var|_dta> in <#> : <text>"));
            }
            let num: usize = parts[2]
                .parse()
                .map_err(|_| rc_err(198, format!("invalid note number: {}", parts[2])))?;
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let target = resolve_target(ds, parts[0])?;
            let tlabel = target.as_variable_name().to_string();
            ds.set_characteristic(target, &format!("note{num}"), &rhs)?;
            if !quiet {
                println!("  (note {num} for {tlabel} replaced)");
            }
            return Ok(());
        }

        // Handle `notes drop <target> [in <num>]`
        if sub_low == "drop" {
            if let Some(ds) = self.dataset.as_mut() {
                let arg = after_sub.trim();
                if arg.is_empty() || arg.eq_ignore_ascii_case("_all") {
                    ds.characteristics
                        .retain(|c| !c.name().starts_with("note"));
                } else {
                    let parts: Vec<&str> = arg.split_whitespace().collect();
                    if parts.len() == 3 && parts[1].eq_ignore_ascii_case("in") {
                        let target = resolve_target(ds, parts[0])?;
                        let note_name = format!("note{}", parts[2]);
                        ds.characteristics.retain(|c| {
                            !(c.target() == &target && c.name() == note_name)
                        });
                    } else {
                        for tok in split_names(arg) {
                            let target = resolve_target(ds, &tok)?;
                            ds.characteristics.retain(|c| {
                                !(c.target() == &target && c.name().starts_with("note"))
                            });
                        }
                    }
                }
            }
            return Ok(());
        }

        // Handle `notes renumber [<var|_dta>]`
        if sub_low == "renumber" || sub_low == "renum" || sub_low == "renu" || sub_low == "ren" {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let arg = after_sub.trim();
            let targets: Vec<CharacteristicTarget> = if arg.is_empty() || arg.eq_ignore_ascii_case("_all") {
                let mut seen: Vec<CharacteristicTarget> = Vec::new();
                for c in &ds.characteristics {
                    if c.name().starts_with("note") && c.name() != "note0" && !seen.contains(c.target()) {
                        seen.push(c.target().clone());
                    }
                }
                seen
            } else {
                let mut v = Vec::new();
                for tok in split_names(arg) {
                    v.push(resolve_target(ds, &tok)?);
                }
                v
            };
            for target in targets {
                let mut notes: Vec<(usize, String)> = ds
                    .characteristics
                    .iter()
                    .filter(|c| c.target() == &target && c.name().starts_with("note") && c.name() != "note0")
                    .filter_map(|c| c.name()[4..].parse::<usize>().ok().map(|n| (n, c.value().to_string())))
                    .collect();
                notes.sort_by_key(|(n, _)| *n);
                ds.characteristics
                    .retain(|c| !(c.target() == &target && c.name().starts_with("note")));
                if !notes.is_empty() {
                    ds.set_characteristic(target.clone(), "note0", &notes.len().to_string())?;
                    for (i, (_, txt)) in notes.into_iter().enumerate() {
                        ds.set_characteristic(target.clone(), &format!("note{}", i + 1), &txt)?;
                    }
                }
            }
            return Ok(());
        }

        // Handle `notes search <text>`
        if sub_low == "search" {
            let needle = strip_quotes(after_sub.trim()).to_ascii_lowercase();
            if let Some(ds) = &self.dataset {
                if !quiet {
                    for (tname, items) in collect_notes(ds, None) {
                        let matches: Vec<_> = items
                            .into_iter()
                            .filter(|(_, txt)| txt.to_ascii_lowercase().contains(&needle))
                            .collect();
                        if !matches.is_empty() {
                            println!("{tname}:");
                            for (n, txt) in matches {
                                println!("{:>4}.  {}", n, strip_smcl_display(&txt));
                            }
                        }
                    }
                }
            }
            return Ok(());
        }

        // Handle `note: text` / `notes: text` / `note var: text`
        let (target_opt, text_opt) = if cmd_low.ends_with(':') {
            (Some("_dta".to_string()), Some(trimmed.to_string()))
        } else if trimmed.is_empty() {
            (None, None)
        } else if let Some(after_colon) = trimmed.strip_prefix(':') {
            (Some("_dta".to_string()), Some(after_colon.trim().to_string()))
        } else if let Some(colon_pos) = trimmed.find(':') {
            let lhs = trimmed[..colon_pos].trim();
            let rhs = trimmed[colon_pos + 1..].trim();
            if !lhs.contains(' ') {
                (Some(lhs.to_string()), Some(rhs.to_string()))
            } else {
                (None, None)
            }
        } else {
            (None, None)
        };

        if let (Some(target_name), Some(raw_text)) = (target_opt, text_opt) {
            let note_text = expand_ts(&raw_text);
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let target = resolve_target(ds, &target_name)?;
            let current_n: usize = ds
                .characteristics
                .iter()
                .filter(|c| c.target() == &target && c.name().starts_with("note") && c.name() != "note0")
                .filter_map(|c| c.name()[4..].parse::<usize>().ok())
                .max()
                .unwrap_or(0);
            let next_n = current_n + 1;
            ds.set_characteristic(target.clone(), "note0", &next_n.to_string())?;
            ds.set_characteristic(target, &format!("note{next_n}"), &note_text)?;
            return Ok(());
        }

        // Handle `notes`, `notes list`, `notes <var|_dta> [in <#>]`
        if let Some(ds) = &self.dataset {
            if sub_low.is_empty() || sub_low == "list" || sub_low == "l" {
                let arg = if sub_low.is_empty() { "" } else { after_sub.trim() };
                let (ft, only_num) = if arg.is_empty() {
                    (None, None)
                } else {
                    let parts: Vec<&str> = arg.split_whitespace().collect();
                    let t = resolve_target(ds, parts[0])?;
                    let n = if parts.len() == 3 && parts[1].eq_ignore_ascii_case("in") {
                        Some(
                            parts[2]
                                .parse::<usize>()
                                .map_err(|_| rc_err(198, format!("invalid note number: {}", parts[2])))?,
                        )
                    } else if parts.len() > 1 {
                        return Err(rc_err(198, format!("invalid notes list syntax: {arg}")));
                    } else {
                        None
                    };
                    (Some(t), n)
                };
                if !quiet {
                    for (tname, items) in collect_notes(ds, ft.as_ref()) {
                        let shown: Vec<_> = match only_num {
                            Some(n) => items.into_iter().filter(|(k, _)| *k == n).collect(),
                            None => items,
                        };
                        if !shown.is_empty() {
                            println!("{tname}:");
                            for (n, txt) in shown {
                                println!("{:>4}.  {}", n, strip_smcl_display(&txt));
                            }
                        }
                    }
                }
            } else {
                let parts: Vec<&str> = trimmed.split_whitespace().collect();
                let t = resolve_target(ds, parts[0]).map_err(|_| {
                    rc_err(198, format!("unknown notes subcommand or variable: {}", parts[0]))
                })?;
                let only_num = if parts.len() == 3 && parts[1].eq_ignore_ascii_case("in") {
                    Some(
                        parts[2]
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid note number: {}", parts[2])))?,
                    )
                } else if parts.len() > 1 {
                    return Err(rc_err(198, format!("invalid notes syntax: {trimmed}")));
                } else {
                    None
                };
                if !quiet {
                    for (tname, items) in collect_notes(ds, Some(&t)) {
                        let shown: Vec<_> = match only_num {
                            Some(n) => items.into_iter().filter(|(k, _)| *k == n).collect(),
                            None => items,
                        };
                        if !shown.is_empty() {
                            println!("{tname}:");
                            for (n, txt) in shown {
                                println!("{:>4}.  {}", n, strip_smcl_display(&txt));
                            }
                        }
                    }
                }
            }
        } else if !sub_low.is_empty() && sub_low != "list" && sub_low != "l" {
            return Err(rc_err(3, "no data in memory"));
        }
        Ok(())
    }

    pub(super) fn exec_assert(&mut self, rest: &str) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest);
        let mut custom_rc: i32 = 9;
        let mut custom_msg: Option<String> = None;
        let mut fast = false;
        for opt in split_option_tokens(opts_part) {
            if let Some(inner) = parse_paren_option(&opt, &["rc"]) {
                if let Ok(code) = inner.trim().parse::<i32>() {
                    custom_rc = code;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["msg", "message"]) {
                custom_msg = Some(strip_quotes(inner.trim()).to_string());
            } else if opt.eq_ignore_ascii_case("fast") {
                fast = true;
            }
        }
        let trimmed = main_part.trim();
        if trimmed.is_empty() {
            return Err("assert requires an expression".to_string());
        }
        let (condition, qualifiers) = split_qualifiers(trimmed)?;
        let condition = condition.trim();
        if condition.is_empty() {
            return Err("assert requires an expression".to_string());
        }
        if let Some(dataset) = self.dataset.as_ref() {
            if dataset.row_count() == 0
                && qualifiers.condition.is_none()
                && qualifiers.in_range.is_none()
            {
                let env = self.scalar_env();
                if evaluate(condition, &env)?.truthy() {
                    return Ok(());
                }
                let msg = custom_msg.unwrap_or_else(|| "assertion is false".to_string());
                return Err(rc_err(custom_rc, msg));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut checked = 0usize;
            let mut failures = 0usize;
            for (row, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                checked += 1;
                let env = self.row_env(dataset, row);
                if !evaluate(condition, &env)?.truthy() {
                    failures += 1;
                    if fast {
                        let msg = custom_msg.unwrap_or_else(|| "assertion is false".to_string());
                        return Err(rc_err(custom_rc, msg));
                    }
                }
            }
            if failures > 0 {
                let msg = custom_msg.unwrap_or_else(|| {
                    let word = if failures == 1 {
                        "contradiction"
                    } else {
                        "contradictions"
                    };
                    format!(
                        "{} {word} in {} observations\nassertion is false",
                        coef_table::fmt_int_commas(failures),
                        coef_table::fmt_int_commas(checked)
                    )
                });
                return Err(rc_err(custom_rc, msg));
            }
            Ok(())
        } else {
            let env = self.scalar_env();
            if evaluate(condition, &env)?.truthy() {
                Ok(())
            } else {
                let msg = custom_msg.unwrap_or_else(|| "assertion is false".to_string());
                Err(rc_err(custom_rc, msg))
            }
        }
    }
}

impl Interpreter {
    /// `_dots #i #rc` progress indicator used by many ado-files (`_dots 0` prints the
    /// ruler; later calls print `.` for rc 0 and `x` otherwise, 50 per line).
    pub(super) fn exec_dots(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _opts) = split_comma(rest);
        let toks: Vec<&str> = main.split_whitespace().collect();
        if toks.is_empty() {
            if !quiet {
                println!();
            }
            return Ok(());
        }
        let i: f64 = toks[0]
            .parse()
            .map_err(|_| rc_err(198, format!("_dots: invalid repetition number {}", toks[0])))?;
        let rc: f64 = toks.get(1).and_then(|t| t.parse().ok()).unwrap_or(0.0);
        if quiet || self.options.quiet {
            return Ok(());
        }
        use std::io::Write;
        if i == 0.0 {
            println!("----+--- 1 ---+--- 2 ---+--- 3 ---+--- 4 ---+--- 5 ");
            self.dots_open = false;
        } else {
            print!("{}", if rc == 0.0 { "." } else { "x" });
            if (i as i64) % 50 == 0 {
                println!(" {:>4}", i as i64);
                self.dots_open = false;
            } else {
                self.dots_open = true;
            }
        }
        let _ = std::io::stdout().flush();
        Ok(())
    }

    /// `[P] matlist matexp [, options]` — formatted display of a Stata matrix.
    pub(super) fn exec_matlist(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let expr = main.trim();
        if expr.is_empty() {
            return Err(rc_err(198, "matlist requires a matrix expression"));
        }
        let mut fmt_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(val) = parse_paren_option(&opt, &["format", "form", "for"]) {
                fmt_opt = Some(val.trim().to_string());
            }
        }
        let col_width: usize = fmt_opt
            .as_deref()
            .and_then(|f| {
                let s = f.trim().strip_prefix('%')?;
                let s = s.trim_start_matches(['-', '0']);
                let digits: String = s.chars().take_while(|c| c.is_ascii_digit()).collect();
                digits.parse::<usize>().ok()
            })
            .map(|w| w.clamp(11, 50))
            .unwrap_or(11);
        let mat = if let Some(m) = resolve_matrix(
            expr,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        ) {
            m
        } else {
            self.eval_matrix_expr(expr)?
        };
        if !quiet && !self.options.quiet {
            let mut header = format!("{:>14} |", "");
            for c in 0..mat.cols {
                let cn = mat.col_names.get(c).map(String::as_str).unwrap_or("");
                let lbl = if cn.is_empty() { format!("c{}", c + 1) } else { cn.to_string() };
                header.push_str(&format!(" {:>col_width$}", lbl));
            }
            println!("{header}");
            for r in 0..mat.rows {
                let rn = mat.row_names.get(r).map(String::as_str).unwrap_or("");
                let lbl = if rn.is_empty() { format!("r{}", r + 1) } else { rn.to_string() };
                let mut line = format!("{:>14} |", lbl);
                for c in 0..mat.cols {
                    let v = mat.data[r * mat.cols + c];
                    if crate::matrix::is_mat_missing(v) {
                        line.push_str(&format!(" {:>col_width$}", crate::mata::miss_str(v)));
                    } else if let Some(ref fmt) = fmt_opt {
                        let s = crate::expression::format_with_stata_fmt(v, fmt);
                        let trimmed = s.trim();
                        let stripped = if fmt.ends_with('g') || fmt.ends_with('G') {
                            if let Some(rest_s) = trimmed.strip_prefix("0.") {
                                format!(".{rest_s}")
                            } else if let Some(rest_s) = trimmed.strip_prefix("-0.") {
                                format!("-.{rest_s}")
                            } else {
                                trimmed.to_string()
                            }
                        } else {
                            trimmed.to_string()
                        };
                        line.push_str(&format!(" {:>col_width$}", stripped));
                    } else {
                        line.push_str(&format!(" {:>col_width$.6}", v));
                    }
                }
                println!("{line}");
            }
        }
        Ok(())
    }
}

/// Expand a `syntax varlist(... fv ts ...)` body, supporting factor/time-series operators
/// (`i.x`, `c.x`, `ib#.x`, `L.y`, `x#c.z`, `x##c.(z w)`), unabbreviating variable names,
/// and enforcing `numeric` / `string` storage constraints.
fn expand_fv_ts_varlist(
    dataset: &Dataset,
    body: &str,
    require_num: bool,
    require_str: bool,
) -> Result<Vec<String>, String> {
    // Split body into top-level whitespace tokens while keeping parenthesized groups like `c.(z w)` intact.
    let mut raw_tokens: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    for ch in body.chars() {
        match ch {
            '(' => {
                depth += 1;
                cur.push(ch);
            }
            ')' => {
                depth = depth.saturating_sub(1);
                cur.push(ch);
            }
            c if c.is_whitespace() && depth == 0 => {
                if !cur.is_empty() {
                    raw_tokens.push(std::mem::take(&mut cur));
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.is_empty() {
        raw_tokens.push(cur);
    }

    let check_var = |col: usize| -> Result<String, String> {
        let is_str = matches!(
            dataset.variables[col].storage_type,
            VariableType::FixedString(_) | VariableType::LongString
        );
        if require_str && !is_str {
            return Err(rc_err(
                109,
                format!("string variable required: {}", dataset.variables[col].name),
            ));
        }
        if require_num && is_str {
            return Err(rc_err(
                109,
                format!("numeric variable required: {}", dataset.variables[col].name),
            ));
        }
        Ok(dataset.variables[col].name.clone())
    };

    // Expand one factor atom (possibly `op.(v1 v2)` or `op.var` or `var`) into concrete terms.
    let expand_atom = |atom: &str, default_i: bool| -> Result<Vec<String>, String> {
        let a = atom.trim();
        if a.is_empty() {
            return Ok(Vec::new());
        }
        if let Some(dot_pos) = a.rfind('.') {
            let prefix = &a[..=dot_pos];
            let rhs = a[dot_pos + 1..].trim();
            let inner = if rhs.starts_with('(') && rhs.ends_with(')') {
                &rhs[1..rhs.len() - 1]
            } else {
                rhs
            };
            let cols = expand_varlist_columns(dataset, inner)?;
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let nm = check_var(c)?;
                out.push(format!("{prefix}{nm}"));
            }
            Ok(out)
        } else {
            let inner = if a.starts_with('(') && a.ends_with(')') {
                &a[1..a.len() - 1]
            } else {
                a
            };
            let cols = expand_varlist_columns(dataset, inner)?;
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let nm = check_var(c)?;
                if default_i {
                    out.push(format!("i.{nm}"));
                } else {
                    out.push(nm);
                }
            }
            Ok(out)
        }
    };

    let mut result = Vec::new();
    for tok in raw_tokens {
        if !tok.contains('#') && !tok.contains('.') {
            let cols = expand_varlist_columns(dataset, &tok)?;
            for c in cols {
                result.push(check_var(c)?);
            }
            continue;
        }
        if !tok.contains('#') {
            result.extend(expand_atom(&tok, false)?);
            continue;
        }
        // Split on `##` (full factorial) vs `#` (interaction).
        // Parse sequence of `(atom, is_double_hash_before)` segments outside parens.
        let mut segments: Vec<(String, bool)> = Vec::new();
        let bytes = tok.as_bytes();
        let mut pdepth = 0usize;
        let mut seg_start = 0usize;
        let mut prev_double = false;
        let mut i = 0usize;
        while i < bytes.len() {
            match bytes[i] {
                b'(' => pdepth += 1,
                b')' => pdepth = pdepth.saturating_sub(1),
                b'#' if pdepth == 0 => {
                    segments.push((tok[seg_start..i].to_string(), prev_double));
                    if bytes.get(i + 1) == Some(&b'#') {
                        prev_double = true;
                        i += 2;
                    } else {
                        prev_double = false;
                        i += 1;
                    }
                    seg_start = i;
                    continue;
                }
                _ => {}
            }
            i += 1;
        }
        segments.push((tok[seg_start..].to_string(), prev_double));

        // Expand each segment's atoms (bare vars in `#` interactions default to `i.`).
        let mut expanded_segs: Vec<(Vec<String>, bool)> = Vec::with_capacity(segments.len());
        for (seg, is_dbl) in segments {
            expanded_segs.push((expand_atom(&seg, true)?, is_dbl));
        }

        // Combine left-to-right: `#` -> cartesian product `a#b`; `##` -> `a`, `b`, `a#b`.
        let mut acc: Vec<String> = expanded_segs[0].0.clone();
        for (rhs, is_dbl) in expanded_segs.into_iter().skip(1) {
            if is_dbl {
                let mut next = acc.clone();
                next.extend(rhs.iter().cloned());
                for a in &acc {
                    for b in &rhs {
                        next.push(format!("{a}#{b}"));
                    }
                }
                acc = next;
            } else {
                let mut next = Vec::with_capacity(acc.len() * rhs.len());
                for a in &acc {
                    for b in &rhs {
                        next.push(format!("{a}#{b}"));
                    }
                }
                acc = next;
            }
        }
        result.extend(acc);
    }
    Ok(result)
}

fn is_safe_dtas_frame_name(name: &str) -> bool {
    let mut chars = name.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    name.len() <= 32
        && (first.is_ascii_alphabetic() || first == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
}

fn write_dtas(path: &Path, entries: &[(String, Option<Dataset>)]) -> Result<(), String> {
    use std::io::Write;
    for (name, _) in entries {
        if !is_safe_dtas_frame_name(name) {
            return Err(rc_err(198, format!("invalid frame name '{name}'")));
        }
    }
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let pid = std::process::id();
    let parent = path.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
    let tmp_archive = parent.join(format!(".dodo_dtas_{pid}_{nonce}.tmp"));
    let write_res = (|| -> Result<(), String> {
        let file = std::fs::File::create(&tmp_archive)
            .map_err(|e| rc_err(603, format!("could not create {}: {e}", path.display())))?;
        let mut zw = zip::ZipWriter::new(file);
        let opts = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Deflated);
        let manifest: String = entries
            .iter()
            .map(|(n, _)| n.as_str())
            .collect::<Vec<_>>()
            .join("\n");
        zw.start_file("frames.manifest", opts)
            .map_err(|e| format!("zip error: {e}"))?;
        zw.write_all(manifest.as_bytes())
            .map_err(|e| format!("zip error: {e}"))?;
        for (idx, (name, ds_opt)) in entries.iter().enumerate() {
            if let Some(ds) = ds_opt {
                let tmp_path = parent.join(format!(".dodo_dtas_w_{pid}_{nonce}_{idx}.dta.tmp"));
                let ds_res = ds.to_dta(&tmp_path);
                let bytes_res = ds_res.and_then(|_| {
                    std::fs::read(&tmp_path).map_err(|e| format!("tmp read error: {e}"))
                });
                let _ = std::fs::remove_file(&tmp_path);
                let bytes = bytes_res?;
                zw.start_file(format!("{name}.dta"), opts)
                    .map_err(|e| format!("zip error: {e}"))?;
                zw.write_all(&bytes)
                    .map_err(|e| format!("zip error: {e}"))?;
            }
        }
        zw.finish().map_err(|e| format!("zip error: {e}"))?;
        Ok(())
    })();
    if let Err(err) = write_res {
        let _ = std::fs::remove_file(&tmp_archive);
        return Err(err);
    }
    std::fs::rename(&tmp_archive, path).map_err(|e| {
        let _ = std::fs::remove_file(&tmp_archive);
        rc_err(603, format!("could not replace {}: {e}", path.display()))
    })?;
    Ok(())
}

fn read_dtas(path: &Path) -> Result<Vec<(String, Option<Dataset>)>, String> {
    use std::io::Read;
    const MAX_MANIFEST_BYTES: u64 = 64 * 1024;
    const MAX_DTAS_ENTRY_BYTES: u64 = 256 * 1024 * 1024;
    const MAX_DTAS_TOTAL_BYTES: u64 = 1024 * 1024 * 1024;

    let file = std::fs::File::open(path)
        .map_err(|_| rc_err(601, format!("file {} not found", path.display())))?;
    let mut za = zip::ZipArchive::new(file)
        .map_err(|e| rc_err(610, format!("file {} not a valid .dtas archive: {e}", path.display())))?;
    let mut manifest = String::new();
    {
        let entry = za
            .by_name("frames.manifest")
            .map_err(|_| rc_err(610, format!("file {} missing frames.manifest", path.display())))?;
        if entry.size() > MAX_MANIFEST_BYTES {
            return Err(rc_err(610, "frames.manifest exceeds size limit"));
        }
        let mut limited = entry.take(MAX_MANIFEST_BYTES + 1);
        limited
            .read_to_string(&mut manifest)
            .map_err(|e| rc_err(610, format!("zip read error: {e}")))?;
        if manifest.len() as u64 > MAX_MANIFEST_BYTES {
            return Err(rc_err(610, "frames.manifest exceeds size limit"));
        }
    }

    let tmp_dir = std::env::temp_dir();
    let pid = std::process::id();
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let mut out = Vec::new();
    let mut seen_names = std::collections::HashSet::new();
    let mut total_bytes: u64 = 0;

    for (idx, line) in manifest.lines().enumerate() {
        let name = line.trim();
        if name.is_empty() {
            continue;
        }
        if !is_safe_dtas_frame_name(name) {
            return Err(rc_err(
                610,
                format!("invalid frame name '{name}' in .dtas archive"),
            ));
        }
        if !seen_names.insert(name.to_string()) {
            return Err(rc_err(
                610,
                format!("duplicate frame '{name}' in .dtas archive"),
            ));
        }
        let dta_entry = format!("{name}.dta");
        let ds_opt = if let Ok(mut entry) = za.by_name(&dta_entry) {
            let remaining = MAX_DTAS_TOTAL_BYTES.saturating_sub(total_bytes);
            let entry_limit = remaining.min(MAX_DTAS_ENTRY_BYTES);
            if entry.size() > entry_limit {
                return Err(rc_err(
                    610,
                    format!("frame entry {dta_entry} exceeds extraction size limit"),
                ));
            }
            let mut bytes = Vec::new();
            (&mut entry)
                .take(entry_limit.saturating_add(1))
                .read_to_end(&mut bytes)
                .map_err(|e| rc_err(610, format!("zip read error: {e}")))?;
            if bytes.len() as u64 > entry_limit {
                return Err(rc_err(
                    610,
                    format!("frame entry {dta_entry} exceeds extraction size limit"),
                ));
            }
            total_bytes = total_bytes.saturating_add(bytes.len() as u64);

            let mut tmp_file_and_path = None;
            for attempt in 0..1000u32 {
                let candidate =
                    tmp_dir.join(format!(".dodo_dtas_r_{pid}_{nonce}_{idx}_{attempt}.dta"));
                if let Ok(f) = fs::OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(&candidate)
                {
                    tmp_file_and_path = Some((f, candidate));
                    break;
                }
            }
            let (mut tmp_file, tmp_path) = tmp_file_and_path
                .ok_or_else(|| rc_err(603, "could not create temporary frame file"))?;
            let write_res = std::io::Write::write_all(&mut tmp_file, &bytes);
            drop(tmp_file);
            if let Err(e) = write_res {
                let _ = std::fs::remove_file(&tmp_path);
                return Err(rc_err(603, format!("tmp write error: {e}")));
            }
            let ds = Dataset::from_dta(&tmp_path);
            let _ = std::fs::remove_file(&tmp_path);
            Some(ds?)
        } else {
            None
        };
        out.push((name.to_string(), ds_opt));
    }
    Ok(out)
}

fn describe_frame_dataset(
    fname: &str,
    ds_opt: Option<&Dataset>,
    varlist_part: &str,
    short: bool,
) -> Result<(), String> {
    println!("Frame: {fname}");
    let Some(ds) = ds_opt else {
        println!(" Observations:          0");
        println!("    Variables:          0");
        println!();
        return Ok(());
    };
    if ds.dataset_label.is_empty() {
        println!(" Observations: {:>10}", ds.row_count());
    } else {
        println!(
            " Observations: {:>10}                  {}",
            ds.row_count(),
            ds.dataset_label
        );
    }
    println!("    Variables: {:>10}", ds.variables.len());
    if !short {
        let cols: Vec<usize> = if varlist_part.trim().is_empty() {
            (0..ds.variables.len()).collect()
        } else {
            expand_varlist_columns(ds, varlist_part.trim()).unwrap_or_default()
        };
        if !cols.is_empty() {
            println!("-------------------------------------------------------------------------------");
            println!("Variable      Storage   Display    Value");
            println!("    name         type    format    label      Variable label");
            println!("-------------------------------------------------------------------------------");
            for c in cols {
                let v = &ds.variables[c];
                let tname = match v.storage_type {
                    VariableType::Byte => "byte".to_string(),
                    VariableType::Int => "int".to_string(),
                    VariableType::Long => "long".to_string(),
                    VariableType::Float => "float".to_string(),
                    VariableType::Double => "double".to_string(),
                    VariableType::FixedString(n) => format!("str{n}"),
                    VariableType::LongString => "strL".to_string(),
                };
                println!(
                    "{:<13} {:<9} {:<10} {:<10} {}",
                    v.name, tname, v.format, v.value_label, v.label
                );
            }
            println!("-------------------------------------------------------------------------------");
        }
    }
    if !ds.sort_order.is_empty() {
        let sort_names: Vec<&str> = ds
            .sort_order
            .iter()
            .filter_map(|&idx| ds.variables.get(idx as usize).map(|v| v.name.as_str()))
            .collect();
        if !sort_names.is_empty() {
            println!("Sorted by: {}", sort_names.join(" "));
        }
    }
    println!();
    Ok(())
}
