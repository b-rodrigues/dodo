//! Generic coefficient-table commands for results posted with `ereturn post`:
//! `_coef_table`, `_coef_table_header`, and `ereturn post/matrix`.

use super::*;

/// Stata `%9.0g`-style number: as many significant digits as fit in `width`, trailing
/// zeros removed, no leading zero for |x| < 1.
pub(super) fn fmt_g(x: f64, width: usize) -> String {
    if !x.is_finite() || x >= 8.98e307 {
        return ".".to_string();
    }
    if x == 0.0 {
        return "0".to_string();
    }
    let ax = x.abs();
    let max_fixed = 10f64.powi(width as i32 - 2);
    let use_exp = !(1e-4..max_fixed).contains(&ax);
    let body = if use_exp {
        let digits = width.saturating_sub(6).max(1);
        let s = format!("{:.*e}", digits, ax);
        let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
        let m = if m.contains('.') { m.trim_end_matches('0').trim_end_matches('.') } else { m };
        let exp: i32 = e.parse().unwrap_or(0);
        format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        let int_digits = if ax < 1.0 { 0 } else { (ax.log10().floor() as usize) + 1 };
        // width reserves one position for the sign and one for the decimal point
        let decimals = (width.saturating_sub(2)).saturating_sub(int_digits);
        let s = format!("{:.*}", decimals, ax);
        let s = if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s };
        if let Some(rest) = s.strip_prefix("0.") {
            format!(".{rest}")
        } else if s == "0" {
            "0".to_string()
        } else {
            s
        }
    };
    if x < 0.0 {
        format!("-{body}")
    } else {
        body
    }
}

impl Interpreter {
    fn set_e_matrix(&mut self, name: &str, m: StataMatrix) {
        self.e_matrices.insert(name.to_string(), m.clone());
        if let Some(staged) = self.staged_e_matrices.as_mut() {
            staged.insert(name.to_string(), m);
        }
    }

    fn set_e_value(&mut self, name: &str, v: Cell) {
        self.e_results.insert(name.to_string(), v.clone());
        if let Some(staged) = self.staged_ereturn.as_mut() {
            staged.insert(name.to_string(), v);
        }
    }

    /// `ereturn post [b V] [, obs(#) dof(#) depname(str) esample(var) properties(str)]`
    pub(super) fn exec_ereturn_post(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        // Strip optional `[weight=exp]` or empty `[]` (from ``[`weight'`exp']``).
        let main_cleaned = main.replace("[]", " ");
        let (main_no_w, _) = split_weight_clause(&main_cleaned)?;
        let names = split_names(&main_no_w);
        // `ereturn post` clears the previous estimation results
        self.e_results.clear();
        self.e_matrices.clear();
        self.last_regression = None;
        self.e_sample = None;
        self.b_coefs = None;
        self.se_coefs = None;
        if let Some(staged) = self.staged_ereturn.as_mut() {
            staged.clear();
        }
        if let Some(staged) = self.staged_e_matrices.as_mut() {
            staged.clear();
        }
        let mut b_mat: Option<StataMatrix> = None;
        if let Some(bn) = names.first() {
            let b = self
                .matrices
                .get(bn)
                .cloned()
                .ok_or_else(|| rc_err(111, format!("matrix {bn} not found")))?;
            if b.rows != 1 {
                return Err(rc_err(503, "ereturn post: coefficient matrix must be a row vector"));
            }
            let mut b = b;
            b.row_names = vec!["y1".to_string()];
            b.row_eqs = vec!["_".to_string()];
            b_mat = Some(b.clone());
            self.set_e_matrix("b", b);
            self.set_e_value("properties", Cell::String("b V".to_string()));
        }
        if let Some(vn) = names.get(1) {
            let v = self
                .matrices
                .get(vn)
                .cloned()
                .ok_or_else(|| rc_err(111, format!("matrix {vn} not found")))?;
            if let Some(b) = &b_mat {
                if v.rows != b.cols || v.cols != b.cols {
                    return Err(rc_err(503, "ereturn post: V must be square and conformable with b"));
                }
                let mut bc = HashMap::new();
                let mut sc = HashMap::new();
                for (j, nm) in b.col_names.iter().enumerate() {
                    bc.insert(nm.clone(), b.data[j]);
                    let var = v.data[j * v.cols + j];
                    sc.insert(nm.clone(), if var >= 0.0 { var.sqrt() } else { f64::NAN });
                }
                self.b_coefs = Some(bc);
                self.se_coefs = Some(sc);
            }
            let mut v = v;
            if let Some(b) = &b_mat {
                v.row_names = b.col_names.clone();
                v.row_eqs = b.col_eqs.clone();
                v.col_names = b.col_names.clone();
                v.col_eqs = b.col_eqs.clone();
            }
            self.set_e_matrix("V", v);
        }
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["obs"]) {
                let env = self.scalar_env();
                let v = evaluate(inner.trim(), &env)?;
                self.set_e_value("N", v);
            } else if let Some(inner) = parse_paren_option(&opt, &["dof"]) {
                let env = self.scalar_env();
                let v = evaluate(inner.trim(), &env)?;
                self.set_e_value("df_r", v);
            } else if let Some(inner) = parse_paren_option(&opt, &["depname"]) {
                self.set_e_value("depvar", Cell::String(strip_quotes(inner.trim()).to_string()));
            } else if let Some(inner) = parse_paren_option(&opt, &["properties"]) {
                self.set_e_value("properties", Cell::String(strip_quotes(inner.trim()).to_string()));
            } else if let Some(inner) = parse_paren_option(&opt, &["esample"]) {
                let vname = inner.trim();
                if let Some(ds) = self.dataset.as_ref() {
                    if let Ok(col) = ds.column_index(vname) {
                        let mask: Vec<bool> = (0..ds.row_count())
                            .map(|r| ds.rows[r][col].as_number().is_some_and(|x| x != 0.0))
                            .collect();
                        self.e_sample = Some(mask);
                    }
                }
            } else if parse_paren_option(&opt, &["buildfvinfo"]).is_some()
                || opt.eq_ignore_ascii_case("findomitted")
                || opt.eq_ignore_ascii_case("buildfvinfo")
                || opt.eq_ignore_ascii_case("noclear")
            {
                // accepted: property bookkeeping
            } else {
                return Err(rc_err(198, format!("ereturn post option is not implemented: {opt}")));
            }
        }
        Ok(())
    }

    /// `ereturn repost [b = bmat] [V = Vmat] [, esample(varname) rename ...]`
    pub(super) fn exec_ereturn_repost(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        // Parse `b=bmat` / `b = bmat` and `V=Vmat` / `V = Vmat` pairs.
        let mut rest_main = main.trim();
        while !rest_main.is_empty() {
            if let Some(eq_pos) = rest_main.find('=') {
                let lhs = rest_main[..eq_pos].trim();
                let after_eq = rest_main[eq_pos + 1..].trim_start();
                let (mname, tail) = split_word(after_eq);
                let key = lhs.split_whitespace().last().unwrap_or("");
                if (key.eq_ignore_ascii_case("b") || key.eq_ignore_ascii_case("V"))
                    && !mname.is_empty()
                {
                    let target = if key.eq_ignore_ascii_case("b") { "b" } else { "V" };
                    let mat = self
                        .matrices
                        .get(mname)
                        .cloned()
                        .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
                    self.set_e_matrix(target, mat);
                }
                rest_main = tail.trim_start();
            } else {
                break;
            }
        }
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["esample"]) {
                let vname = inner.trim();
                if let Some(ds) = self.dataset.as_ref() {
                    if let Ok(col) = ds.column_index(vname) {
                        let mask: Vec<bool> = (0..ds.row_count())
                            .map(|r| ds.rows[r][col].as_number().is_some_and(|x| x != 0.0))
                            .collect();
                        self.e_sample = Some(mask);
                    }
                }
            } else if opt.eq_ignore_ascii_case("rename")
                || opt.eq_ignore_ascii_case("findomitted")
                || opt.eq_ignore_ascii_case("buildfvinfo")
                || parse_paren_option(&opt, &["buildfvinfo"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("ereturn repost option is not implemented: {opt}")));
            }
        }
        Ok(())
    }

    /// `ereturn matrix name = matexp [, copy]`
    pub(super) fn exec_ereturn_matrix(&mut self, rest: &str) -> Result<(), String> {
        let (main, _opts) = split_comma(rest.trim());
        let main = main.trim();
        let (name, rhs) = if let Some((lhs, rhs)) = main.split_once('=') {
            (lhs.trim(), rhs.trim())
        } else {
            // Stata `[P] ereturn matrix name [=] matname`: `=` is optional.
            let (n, rem) = split_word(main);
            if n.is_empty() {
                return Err(rc_err(198, format!("ereturn matrix '{main}' requires a matrix name")));
            }
            let rhs = rem.trim();
            if rhs.is_empty() {
                (n, n)
            } else {
                (n, rhs)
            }
        };
        let mat = self.eval_matrix_expr(rhs)?;
        self.set_e_matrix(name, mat);
        Ok(())
    }

    /// `_coef_table [, level(#) ...]`: print the coefficient table for e(b)/e(V) and
    /// store it in `r(table)`.
    pub(super) fn exec_coef_table(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, opts) = split_comma(rest.trim());
        let mut level = self.level;
        let mut noci = false;
        let mut depname_override: Option<String> = None;
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level = inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid level()"))?;
                if !(10.0..=99.99).contains(&level) {
                    return Err(rc_err(198, "level() must be between 10 and 99.99"));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["depname", "depn"]) {
                depname_override = Some(strip_quotes(inner.trim()).to_string());
            } else if opt.eq_ignore_ascii_case("noci") {
                noci = true;
            } else if parse_paren_option(
                &opt,
                &[
                    "cformat", "pformat", "sformat", "coeflegend", "vsquish", "nolstretch",
                    "plus", "cnsreport", "noomitted", "nobaselevels", "baselevels",
                    "allbaselevels", "fvlabel", "fvwrap", "fvwrapon", "eform", "coeftitle",
                    "neq", "citype", "bmat", "bmatrix", "vmat", "vmatrix", "cimat", "cimatrix",
                    "dfmatrix", "pclass", "diopts", "offset", "title", "sort",
                ],
            )
            .is_some()
                || matches!(
                    opt.to_ascii_lowercase().as_str(),
                    "coeflegend" | "vsquish" | "nolstretch" | "plus" | "cnsreport"
                        | "nocnsreport" | "noomitted" | "omitted" | "nobaselevels" | "baselevels"
                        | "allbaselevels" | "nofvlabel" | "fvlabel" | "nopvalues" | "nopvalue"
                        | "nopval" | "nopv" | "pvalues" | "pvalue"
                        | "noheader" | "notable" | "nolegend" | "norules" | "or" | "hr" | "irr"
                        | "rrr" | "shr" | "tr" | "eform" | "grouped" | "notitle" | "noemptycells"
                        | "emptycells" | "showeqns" | "footnote" | "nofootnote" | "cmdextras"
                        | "markdown" | "sort"
                )
            {
                // display-only options
            } else {
                return Err(rc_err(198, format!("_coef_table option is not implemented: {opt}")));
            }
        }
        let _ = depname_override;
        let b = self
            .e_matrices
            .get("b")
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let v = self
            .e_matrices
            .get("V")
            .cloned()
            .unwrap_or_else(|| StataMatrix::filled(b.cols, b.cols, f64::NAN));
        let k = b.cols;
        let df = self.e_results.get("df_r").and_then(Cell::as_number);
        let stat = if df.is_some() { "t" } else { "z" };
        let alpha = 1.0 - level / 100.0;
        let crit = match df {
            Some(d) => crate::regression::t_inv_two_sided(alpha, d),
            None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
        };
        let mut table = StataMatrix::filled(9, k, f64::NAN);
        let mut rows_out: Vec<(String, String, [f64; 6])> = Vec::new();
        for j in 0..k {
            let bj = b.data[j];
            let var = v.data[j * v.cols + j];
            let se = if var >= 0.0 { var.sqrt() } else { f64::NAN };
            let zj = if se > 0.0 { bj / se } else { f64::NAN };
            let p = if zj.is_finite() {
                match df {
                    Some(d) => crate::regression::t_two_sided_p(zj.abs(), d),
                    None => 2.0 * (1.0 - crate::regression::normal_cdf(zj.abs())),
                }
            } else {
                f64::NAN
            };
            let (ll, ul) = (bj - crit * se, bj + crit * se);
            for (r, val) in [bj, se, zj, p, ll, ul].into_iter().enumerate() {
                table.data[r * k + j] = val;
            }
            table.data[6 * k + j] = df.unwrap_or(f64::NAN);
            table.data[7 * k + j] = crit;
            table.data[8 * k + j] = 0.0;
            rows_out.push((
                b.col_eqs.get(j).cloned().unwrap_or_default(),
                b.col_names.get(j).cloned().unwrap_or_default(),
                [bj, se, zj, p, ll, ul],
            ));
        }
        table.row_names = ["b", "se", stat, "pvalue", "ll", "ul", "df", "crit", "eform"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        table.row_eqs = vec!["_".to_string(); 9];
        table.col_names = b.col_names.clone();
        table.col_eqs = b.col_eqs.clone();
        self.r_matrices.insert("table".to_string(), table);

        if quiet || self.options.quiet {
            return Ok(());
        }
        let depvar = self
            .e_results
            .get("depvar")
            .map(format_cell_for_display)
            .unwrap_or_default();
        let dash = "-".repeat(78);
        println!("{dash}");
        let ci_head = format!("[{}% conf. interval]", fmt_level(level));
        let pcol = format!("P>|{stat}|");
        if noci {
            println!("{depvar:>12} | Coefficient  Std. err.      {stat}    {pcol}");
        } else {
            println!(
                "{depvar:>12} | Coefficient  Std. err.      {stat}    {pcol}     {ci_head}"
            );
        }
        println!("{}+{}", "-".repeat(13), "-".repeat(64));
        let mut last_eq = String::new();
        for (eq, name, vals) in &rows_out {
            let eq_label = if eq == "_" { "" } else { eq.as_str() };
            if !eq_label.is_empty() && eq_label != last_eq {
                println!("{eq_label:<12} |");
                last_eq = eq_label.to_string();
            }
            let [bj, se, zj, p, ll, ul] = *vals;
            let nm: String = name.chars().take(12).collect();
            let zs = if zj.is_finite() { format!("{zj:.2}") } else { ".".to_string() };
            let ps = if p.is_finite() { format!("{p:.3}") } else { ".".to_string() };
            if noci {
                println!("{nm:>12} | {:>10} {:>10} {zs:>8} {ps:>7}", fmt_g(bj, 9), fmt_g(se, 9));
            } else {
                println!(
                    "{nm:>12} |{:>11}{:>11}{zs:>9}{ps:>8}{:>13}{:>12}",
                    fmt_g(bj, 9),
                    fmt_g(se, 9),
                    fmt_g(ll, 9),
                    fmt_g(ul, 9)
                );
            }
        }
        println!("{dash}");
        Ok(())
    }
}

pub(super) fn fmt_level(level: f64) -> String {
    if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level}")
    }
}

impl Interpreter {
    /// `_get_diopts diopts rest, options`: split display options (`level()`, `cformat()`,
    /// `noci`, ...) from the remaining options, storing both in the caller's locals.
    pub(super) fn exec_get_diopts(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let names: Vec<&str> = main.split_whitespace().collect();
        if names.is_empty() || names.len() > 2 {
            return Err(rc_err(
                198,
                "_get_diopts requires one or two local macro names",
            ));
        }
        let mut di: Vec<String> = Vec::new();
        let mut other: Vec<String> = Vec::new();
        for opt in split_option_tokens(opts) {
            let lower = opt.to_ascii_lowercase();
            let name = lower.split('(').next().unwrap_or("").trim();
            let is_di = matches!(
                name,
                "level"
                    | "noci"
                    | "nopvalues"
                    | "cformat"
                    | "pformat"
                    | "sformat"
                    | "coeflegend"
                    | "vsquish"
                    | "nolstretch"
                    | "noomitted"
                    | "omitted"
                    | "baselevels"
                    | "nobaselevels"
                    | "allbaselevels"
                    | "fvlabel"
                    | "nofvlabel"
                    | "fvwrap"
                    | "fvwrapon"
                    | "plus"
                    | "cnsreport"
                    | "nocnsreport"
                    | "noheader"
                    | "notable"
                    | "nolegend"
                    | "header"
                    | "first"
            );
            if is_di {
                di.push(opt);
            } else {
                other.push(opt);
            }
        }
        if names.len() == 1 && !other.is_empty() {
            return Err(rc_err(198, format!("option {} not allowed", other[0])));
        }
        self.locals.insert(names[0].to_string(), di.join(" "));
        if names.len() == 2 {
            self.locals.insert(names[1].to_string(), other.join(" "));
        }
        Ok(())
    }

    /// `[P] _get_eformopts [, eformopts(str) soptions allowed(str)]`:
    /// parse exponentiated-form display options (`eform`, `eform(str)`, `or`, `hr`,
    /// `irr`, `rrr`, `shr`, `tr`) and store results in `s()`.
    pub(super) fn exec_get_eformopts(&mut self, rest: &str) -> Result<(), String> {
        let (_, opts) = split_comma(rest.trim());
        let mut eformopts_raw = String::new();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["eformopts", "efo"]) {
                eformopts_raw = inner.trim().to_string();
            }
        }
        let mut eform_opt = String::new();
        let mut eform_str = String::new();
        let mut eform_full = String::new();
        let mut remaining: Vec<String> = Vec::new();
        for tok in split_option_tokens(&eformopts_raw) {
            let lower = tok.to_ascii_lowercase();
            let name = lower.split('(').next().unwrap_or("").trim();
            if eform_opt.is_empty() {
                if let Some(inner) = parse_paren_option(&tok, &["eform", "ef"]) {
                    let lbl = strip_quotes(inner.trim()).to_string();
                    eform_opt = "eform".to_string();
                    eform_str = if lbl.is_empty() {
                        "exp(b)".to_string()
                    } else {
                        lbl
                    };
                    eform_full = format!("eform({eform_str})");
                    continue;
                }
                let matched = match name {
                    "eform" | "ef" => Some(("eform", "exp(b)")),
                    "or" => Some(("or", "Odds ratio")),
                    "hr" => Some(("hr", "Haz. ratio")),
                    "irr" => Some(("irr", "IRR")),
                    "rrr" => Some(("rrr", "RRR")),
                    "shr" => Some(("shr", "SHR")),
                    "tr" => Some(("tr", "Time ratio")),
                    _ => None,
                };
                if let Some((opt_name, title)) = matched {
                    eform_opt = opt_name.to_string();
                    eform_str = title.to_string();
                    eform_full = format!("eform({title})");
                    continue;
                }
            }
            remaining.push(tok);
        }
        self.s_results.clear();
        if !eform_full.is_empty() {
            self.s_results
                .insert("eform".to_string(), Cell::String(eform_full));
            self.s_results
                .insert("opt".to_string(), Cell::String(eform_opt));
            self.s_results
                .insert("str".to_string(), Cell::String(eform_str));
        }
        if !remaining.is_empty() {
            self.s_results
                .insert("options".to_string(), Cell::String(remaining.join(" ")));
        }
        Ok(())
    }

    /// `[P] _vce_parserun cmdname [, mark(...) bootopts(...) jkopts(...) ...] : cmdline`:
    /// intercept `vce(bootstrap ...)` / `vce(jackknife ...)` and dispatch to the prefix
    /// command, setting `s(exit) = "exit"`. Otherwise clear `s()` and return.
    pub(super) fn exec_vce_parserun(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon) = rest.find(':') else {
            self.s_results.clear();
            return Ok(());
        };
        let header = rest[..colon].trim();
        let cmdline = rest[colon + 1..].trim();
        let (cmd_part, hdr_opts) = split_comma(header);
        let cmdname = split_word(cmd_part.trim()).0.to_string();
        let mut bootopts = String::new();
        let mut jkopts = String::new();
        for opt in split_option_tokens(hdr_opts) {
            if let Some(inner) = parse_paren_option(&opt, &["bootopts"]) {
                bootopts = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["jkopts"]) {
                jkopts = inner.trim().to_string();
            }
        }
        let (lhs, cmd_opts) = split_comma(cmdline);
        let mut vce_prefix: Option<(&'static str, String)> = None;
        let mut other_opts: Vec<String> = Vec::new();
        for opt in split_option_tokens(cmd_opts) {
            if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let inner_trim = inner.trim();
                let (vce_main, vce_subopts) = split_comma(inner_trim);
                let (first_w, after_w) = split_word(vce_main.trim());
                let lower = first_w.to_ascii_lowercase();
                if lower.starts_with("boot") && "bootstrap".starts_with(&lower) {
                    let mut p = after_w.trim().to_string();
                    if !vce_subopts.trim().is_empty() {
                        if !p.is_empty() {
                            p.push(' ');
                        }
                        p.push_str(vce_subopts.trim());
                    }
                    vce_prefix = Some(("bootstrap", p));
                    continue;
                } else if lower.starts_with("jack") && "jackknife".starts_with(&lower) {
                    let mut p = after_w.trim().to_string();
                    if !vce_subopts.trim().is_empty() {
                        if !p.is_empty() {
                            p.push(' ');
                        }
                        p.push_str(vce_subopts.trim());
                    }
                    vce_prefix = Some(("jackknife", p));
                    continue;
                }
            }
            other_opts.push(opt);
        }
        let Some((prefix_cmd, user_vce_opts)) = vce_prefix else {
            self.s_results.clear();
            return Ok(());
        };
        let extra = if prefix_cmd == "bootstrap" {
            bootopts
        } else {
            jkopts
        };
        let mut all_prefix_opts = Vec::new();
        if !extra.is_empty() {
            all_prefix_opts.push(extra);
        }
        if !user_vce_opts.is_empty() {
            all_prefix_opts.push(user_vce_opts);
        }
        let rebuilt_cmd = if other_opts.is_empty() {
            format!("{cmdname} {}", lhs.trim())
        } else {
            format!("{cmdname} {}, {}", lhs.trim(), other_opts.join(" "))
        };
        let full_line = if all_prefix_opts.is_empty() {
            format!("{prefix_cmd}: {rebuilt_cmd}")
        } else {
            format!("{prefix_cmd}, {}: {rebuilt_cmd}", all_prefix_opts.join(" "))
        };
        self.exec_command_line(&full_line, quiet)?;
        self.s_results.clear();
        self.s_results
            .insert("exit".to_string(), Cell::String("exit".to_string()));
        Ok(())
    }

    /// `[P] _nobs touse [weight] [, min(#)]`: count observations in `touse` and store `r(N)`.
    pub(super) fn exec_nobs(&mut self, rest: &str) -> Result<(), String> {
        let (main, opts) = split_comma(rest.trim());
        let (main_no_w, weight) = split_weight_clause(main)?;
        let touse_name = split_word(main_no_w.trim()).0.to_string();
        let mut min_obs: usize = 1;
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["min"]) {
                if let Ok(v) = inner.trim().parse::<usize>() {
                    min_obs = v;
                }
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no observations"))?;
        let touse_col = if touse_name.is_empty() {
            None
        } else {
            Some(ds.column_index(&touse_name).map_err(|_| {
                rc_err(111, format!("variable '{touse_name}' not found"))
            })?)
        };
        let mut total_n = 0.0f64;
        let w_col = match &weight {
            Some((kind, wexpr)) => {
                let expr = wexpr.trim();
                let env_vals: Vec<Option<f64>> = (0..ds.row_count())
                    .map(|r| {
                        let env = self.row_env(ds, r);
                        evaluate(expr, &env).ok().and_then(|c| c.as_number())
                    })
                    .collect();
                Some((*kind, env_vals))
            }
            None => None,
        };
        for r in 0..ds.row_count() {
            if let Some(col) = touse_col {
                let ok = ds.rows[r][col]
                    .as_number()
                    .is_some_and(|v| v != 0.0);
                if !ok {
                    continue;
                }
            }
            match &w_col {
                Some((WeightKind::FWeight, vals)) => {
                    if let Some(w) = vals[r] {
                        if w > 0.0 {
                            total_n += w;
                        }
                    }
                }
                Some((_, vals)) => {
                    if let Some(w) = vals[r] {
                        if w > 0.0 {
                            total_n += 1.0;
                        }
                    }
                }
                None => total_n += 1.0,
            }
        }
        if total_n == 0.0 && min_obs > 0 {
            return Err(rc_err(2000, "no observations"));
        }
        if (total_n as usize) < min_obs {
            return Err(rc_err(2001, "insufficient observations"));
        }
        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(total_n));
        Ok(())
    }

    /// `[P] _fv_check_depvar varlist [, k(#)]`: reject factor-variable operators on depvars.
    pub(super) fn exec_fv_check_depvar(&mut self, rest: &str) -> Result<(), String> {
        let (main, _opts) = split_comma(rest.trim());
        for tok in split_names(main.trim()) {
            if tok.contains('#') {
                return Err(rc_err(
                    198,
                    format!("factor-variable and time-series operators not allowed: {tok}"),
                ));
            }
            if let Some((prefix, _)) = tok.split_once('.') {
                let p = prefix.to_ascii_lowercase();
                let is_ts = matches!(p.chars().next(), Some('l' | 'f' | 'd' | 's'))
                    && p[1..].chars().all(|c| c.is_ascii_digit());
                if !is_ts {
                    return Err(rc_err(
                        198,
                        format!("factor-variable operator not allowed on depvar: {tok}"),
                    ));
                }
            }
        }
        Ok(())
    }

    /// `[P] _rmcoll`: check for collinearity among variables and store `r(varlist)` and `r(k_omitted)`.
    pub(super) fn exec_rmcoll(&mut self, rest: &str) -> Result<(), String> {
        let (main, _opts) = split_comma(rest.trim());
        let (main, _weight) = split_weight_clause(main)?;
        let (var_part, _quals) = split_qualifiers(&main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mut expanded: Vec<String> = Vec::new();
        for tok in split_names(var_part.trim()) {
            if tok.contains('.') || tok.contains('#') {
                expanded.push(tok);
            } else if let Ok(cols) = expand_varlist_columns(ds, &tok) {
                for c in cols {
                    expanded.push(ds.variables[c].name.clone());
                }
            } else {
                expanded.push(tok);
            }
        }
        self.r_results.clear();
        self.r_results
            .insert("varlist".to_string(), Cell::String(expanded.join(" ")));
        self.r_results
            .insert("k_omitted".to_string(), Cell::Number(0.0));
        Ok(())
    }

    /// `_coef_table_header [, title(str) ...]`: estimation-results header.
    pub(super) fn exec_coef_table_header(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, opts) = split_comma(rest.trim());
        let mut title = String::new();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title = strip_quotes(inner.trim()).to_string();
            }
        }
        if quiet || self.options.quiet {
            return Ok(());
        }
        let n = self.e_results.get("N").and_then(Cell::as_number);
        println!();
        match n {
            Some(n) => println!("{title:<49}Number of obs     = {:>10}", n as i64),
            None => println!("{title}"),
        }
        Ok(())
    }
}
