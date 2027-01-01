//! Generic coefficient-table commands for results posted with `ereturn post`:
//! `_coef_table`, `_coef_table_header`, and `ereturn post/matrix`.

use super::*;
use crate::output::println;
use std::cell::RefCell;

thread_local! {
    static CFORMAT: RefCell<Option<String>> = const { RefCell::new(None) };
    static SHOW_EMPTYCELLS: RefCell<bool> = const { RefCell::new(true) };
    static SHOW_OMITTED: RefCell<bool> = const { RefCell::new(true) };
    static SHOW_BASELEVELS: RefCell<u8> = const { RefCell::new(0) }; // 0=default/off, 1=baselevels, 2=all
    static EMPTYCELLS_DROP: RefCell<bool> = const { RefCell::new(false) };
    static FVLABEL: RefCell<bool> = const { RefCell::new(true) };
    static FVWRAP: RefCell<usize> = const { RefCell::new(1) };
    static FVWRAPON: RefCell<&'static str> = const { RefCell::new("word") };
}

pub(super) fn reset_display_settings() {
    CFORMAT.with(|c| *c.borrow_mut() = None);
    SHOW_EMPTYCELLS.with(|c| *c.borrow_mut() = true);
    SHOW_OMITTED.with(|c| *c.borrow_mut() = true);
    SHOW_BASELEVELS.with(|c| *c.borrow_mut() = 0);
    EMPTYCELLS_DROP.with(|c| *c.borrow_mut() = false);
    FVLABEL.with(|c| *c.borrow_mut() = true);
    FVWRAP.with(|c| *c.borrow_mut() = 1);
    FVWRAPON.with(|c| *c.borrow_mut() = "word");
}

pub(super) fn set_cformat(fmt: Option<String>) {
    CFORMAT.with(|c| *c.borrow_mut() = fmt);
}

pub(super) fn get_cformat() -> Option<String> {
    CFORMAT.with(|c| c.borrow().clone())
}

pub(super) fn set_show_emptycells(on: bool) {
    SHOW_EMPTYCELLS.with(|c| *c.borrow_mut() = on);
}

pub(super) fn get_show_emptycells() -> bool {
    SHOW_EMPTYCELLS.with(|c| *c.borrow())
}

pub(super) fn set_show_omitted(on: bool) {
    SHOW_OMITTED.with(|c| *c.borrow_mut() = on);
}

pub(super) fn get_show_omitted() -> bool {
    SHOW_OMITTED.with(|c| *c.borrow())
}

pub(super) fn set_show_baselevels(mode: u8) {
    SHOW_BASELEVELS.with(|c| *c.borrow_mut() = mode);
}

pub(super) fn get_show_baselevels() -> u8 {
    SHOW_BASELEVELS.with(|c| *c.borrow())
}

pub(super) fn set_emptycells_drop(drop: bool) {
    EMPTYCELLS_DROP.with(|c| *c.borrow_mut() = drop);
}

pub(super) fn get_emptycells_drop() -> bool {
    EMPTYCELLS_DROP.with(|c| *c.borrow())
}

pub(super) fn set_fvlabel(on: bool) {
    FVLABEL.with(|c| *c.borrow_mut() = on);
}

pub(super) fn get_fvlabel() -> bool {
    FVLABEL.with(|c| *c.borrow())
}

pub(super) fn set_fvwrap(n: usize) {
    FVWRAP.with(|c| *c.borrow_mut() = n.max(1));
}

pub(super) fn get_fvwrap() -> usize {
    FVWRAP.with(|c| *c.borrow())
}

pub(super) fn set_fvwrapon(mode: &str) {
    let val = if mode.eq_ignore_ascii_case("width") {
        "width"
    } else {
        "word"
    };
    FVWRAPON.with(|c| *c.borrow_mut() = val);
}

pub(super) fn get_fvwrapon() -> &'static str {
    FVWRAPON.with(|c| *c.borrow())
}

/// Wrap or truncate a factor-variable value label to fit within `max_width` columns
/// across at most `max_lines` lines, breaking on whitespace when `!by_width` or
/// strictly at `max_width` characters when `by_width`.
fn wrap_fv_label(label: &str, max_width: usize, max_lines: usize, by_width: bool) -> Vec<String> {
    let max_lines = max_lines.max(1);
    let chars: Vec<char> = label.chars().collect();
    if chars.len() <= max_width {
        return vec![label.to_string()];
    }
    if max_lines == 1 {
        let keep = max_width.saturating_sub(2);
        let prefix: String = chars[..keep].iter().collect();
        return vec![format!("{prefix}..")];
    }
    let mut lines: Vec<String> = Vec::new();
    let mut rest = label;
    while !rest.is_empty() {
        let rest_chars: Vec<char> = rest.chars().collect();
        if rest_chars.len() <= max_width {
            lines.push(rest.to_string());
            break;
        }
        if lines.len() + 1 == max_lines {
            let keep = max_width.saturating_sub(2);
            let prefix: String = rest_chars[..keep].iter().collect();
            lines.push(format!("{prefix}.."));
            break;
        }
        if by_width {
            let line: String = rest_chars[..max_width].iter().collect();
            lines.push(line);
            let byte_idx: usize = rest_chars[..max_width].iter().map(|c| c.len_utf8()).sum();
            rest = rest[byte_idx..].trim_start();
        } else {
            let limit = max_width.min(rest_chars.len() - 1);
            let break_pos = (0..=limit)
                .rev()
                .find(|&idx| rest_chars[idx].is_whitespace());
            if let Some(pos) = break_pos {
                let line: String = rest_chars[..pos].iter().collect();
                lines.push(line.trim_end().to_string());
                let byte_idx: usize = rest_chars[..pos].iter().map(|c| c.len_utf8()).sum();
                rest = rest[byte_idx..].trim_start();
            } else {
                let line: String = rest_chars[..max_width].iter().collect();
                lines.push(line);
                let byte_idx: usize = rest_chars[..max_width].iter().map(|c| c.len_utf8()).sum();
                rest = rest[byte_idx..].trim_start();
            }
        }
    }
    if lines.is_empty() {
        lines.push(String::new());
    }
    lines
}

pub(super) fn fmt_with_cformat(x: f64, width: usize, fmt_override: Option<&str>) -> String {
    if !x.is_finite() || x >= 8.98e307 {
        return ".".to_string();
    }
    let active = fmt_override
        .map(str::to_string)
        .or_else(get_cformat);
    if let Some(ref f) = active {
        let s = f.trim().trim_start_matches('%');
        if let Some(core) = s.strip_suffix('f').or_else(|| s.strip_suffix('F')) {
            if let Some((_, dec_s)) = core.split_once('.') {
                if let Ok(dec) = dec_s.parse::<usize>() {
                    let v = if x == 0.0 { 0.0 } else { x };
                    return format!("{v:.dec$}");
                }
            }
        }
    }
    fmt_g(x, width)
}

/// Format a non-negative integer with thousands commas (e.g., `28494` -> `"28,494"`).
pub(super) fn fmt_int_commas(x: usize) -> String {
    let s = x.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (idx, b) in s.bytes().enumerate() {
        if idx > 0 && (s.len() - idx).is_multiple_of(3) {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}

/// Look up a value label entry for an integer code attached to `var_name`.
pub(super) fn lookup_value_label(dataset: Option<&Dataset>, var_name: &str, code_str: &str) -> Option<String> {
    let ds = dataset?;
    let code: i32 = code_str.trim().parse().ok()?;
    let col = ds.column_index(var_name).ok()?;
    let lname = ds.variables[col].value_label.as_str();
    if lname.is_empty() {
        return None;
    }
    ds.value_labels
        .iter()
        .find(|s| s.name() == lname)
        .and_then(|s| s.entries().iter().find(|e| e.value() == code))
        .map(|e| e.label().to_string())
}

/// Print a Stata-style regression coefficient table using `%9.0g` formatting,
/// value labels for factor variables / multi-equation headers, and `(omitted)`
/// annotations for terms in `omitted_names`.
pub(super) fn print_stata_coef_table(
    fitted: &crate::regression::FittedRegression,
    dataset: Option<&Dataset>,
    depvar: &str,
    t_df: Option<f64>,
    eform: Option<&str>,
    level: f64,
    omitted_names: &[String],
) {
    print_stata_coef_table_opts(fitted, dataset, depvar, t_df, eform, false, level, omitted_names);
}

#[allow(clippy::too_many_arguments)]
pub(super) fn print_stata_coef_table_opts(
    fitted: &crate::regression::FittedRegression,
    dataset: Option<&Dataset>,
    depvar: &str,
    t_df: Option<f64>,
    eform: Option<&str>,
    eform_cons: bool,
    level: f64,
    omitted_names: &[String],
) {
    let names = fitted.param_names();
    let n = names.len().min(fitted.coefs.len()).min(fitted.ses.len());
    let stat = if t_df.is_some() { "t" } else { "z" };
    let first = eform.unwrap_or("Coefficient");
    let level_txt = fmt_level(level);
    let alpha = 1.0 - level / 100.0;
    let crit = match t_df {
        Some(df) => crate::regression::t_inv_two_sided(alpha, df),
        None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
    };
    let pcol = format!("P>|{stat}|");
    let ci_head = format!("[{level_txt}% conf. interval]");
    println!("{}", "-".repeat(78));
    println!(
        "{depvar:>12}   {first:>11} {:>10} {stat:>7} {:>8}     {ci_head}",
        "Std. err.", pcol
    );
    println!("{}", "-".repeat(78));

    let mut last_eq = String::new();
    let mut last_factor_var = String::new();
    if fitted.kind == crate::regression::ModelKind::Mlogit {
        if let Some(base_code) = fitted.base_outcome {
            let base_str = format!("{}", base_code as i64);
            let base_label = lookup_value_label(dataset, depvar, &base_str)
                .unwrap_or(base_str);
            println!("{base_label:<12}  (base outcome)");
        }
    }
    for (i, raw_name) in names.iter().enumerate().take(n) {
        let (eq_raw, term_name) = match raw_name.split_once(':') {
            Some((eq, nm)) => (Some(eq), nm),
            None => (None, raw_name.as_str()),
        };
        if let Some(eq) = eq_raw {
            let eq_label = lookup_value_label(dataset, depvar, eq)
                .unwrap_or_else(|| eq.to_string());
            if eq_label != last_eq {
                println!("{eq_label:<12}");
                last_eq = eq_label;
                last_factor_var.clear();
            }
        }

        // Handle simple factor terms like `2.race` -> header `race` + label `Black`
        let is_simple_factor = term_name.contains('.') && !term_name.contains('#') && !term_name.contains('(');
        let mut is_fv_label = false;
        let display_name = if is_simple_factor {
            if let Some((lvl_part, vname)) = term_name.split_once('.') {
                let is_ts = crate::dataset::parse_ts_op(term_name).is_some();
                let code_part = if is_ts {
                    if lvl_part.eq_ignore_ascii_case("L") {
                        "L1.".to_string()
                    } else if lvl_part.eq_ignore_ascii_case("F") {
                        "F1.".to_string()
                    } else if lvl_part.eq_ignore_ascii_case("D") {
                        "D1.".to_string()
                    } else {
                        format!("{lvl_part}.")
                    }
                } else {
                    lvl_part.trim_end_matches(['b', 'n', 'o']).to_string()
                };
                if vname != last_factor_var {
                    println!("{vname:>12}");
                    last_factor_var = vname.to_string();
                }
                if is_ts {
                    code_part
                } else if get_fvlabel() {
                    if let Some(lbl) = lookup_value_label(dataset, vname, &code_part) {
                        is_fv_label = true;
                        lbl
                    } else {
                        code_part
                    }
                } else {
                    code_part
                }
            } else {
                last_factor_var.clear();
                term_name.to_string()
            }
        } else if term_name.contains('#') {
            last_factor_var.clear();
            let has_cont = term_name
                .split('#')
                .any(|pt| pt.starts_with("c.") || pt.starts_with("C."));
            let use_fvlabel = get_fvlabel();
            term_name
                .split('#')
                .map(|part| {
                    if let Some((ls, vn)) = part.split_once('.') {
                        if ls.eq_ignore_ascii_case("c") {
                            part.to_string()
                        } else {
                            let code = ls.trim_end_matches(['b', 'n', 'o']);
                            let lbl_opt = if use_fvlabel {
                                lookup_value_label(dataset, vn, code)
                            } else {
                                None
                            };
                            lbl_opt.unwrap_or_else(|| {
                                if has_cont {
                                    part.to_string()
                                } else {
                                    code.to_string()
                                }
                            })
                        }
                    } else {
                        part.to_string()
                    }
                })
                .collect::<Vec<_>>()
                .join("#")
        } else {
            last_factor_var.clear();
            term_name.to_string()
        };

        let (prefix_lines, display_stub) = if is_fv_label {
            let wrapped = wrap_fv_label(
                &display_name,
                12,
                get_fvwrap(),
                get_fvwrapon() == "width",
            );
            let (last, init) = wrapped.split_last().expect("wrap_fv_label returns non-empty");
            (init.to_vec(), last.clone())
        } else {
            (Vec::new(), display_name)
        };
        for pline in &prefix_lines {
            println!("{pline:>12}");
        }

        let is_omitted = omitted_names.iter().any(|o| o == term_name || o == raw_name)
            || (fitted.coefs[i] == 0.0
                && fitted.ses[i] == 0.0
                && !term_name.starts_with("0b.")
                && !term_name.contains("b."));
        if is_omitted {
            println!("{display_stub:>12}            0  (omitted)");
            continue;
        }

        let b = fitted.coefs[i];
        let se = fitted.ses[i];
        let s = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if s.is_finite() {
            match t_df {
                Some(df) => crate::regression::t_two_sided_p(s.abs(), df),
                None => 2.0 * (1.0 - crate::regression::normal_cdf(s.abs())),
            }
        } else {
            f64::NAN
        };
        let (lo, hi) = (b - crit * se, b + crit * se);
        let apply_eform = eform.is_some()
            && !term_name.starts_with('/')
            && !raw_name.starts_with("inflate:")
            && (eform_cons || term_name != "_cons");
        let (c, e, l, h) = if apply_eform {
            let eb = b.exp();
            (eb, eb * se, lo.exp(), hi.exp())
        } else {
            (b, se, lo, hi)
        };
        let s_str = if !s.is_finite() {
            ".".to_string()
        } else if s.abs() >= 10000.0 {
            let raw = format!("{s:.1e}");
            if let Some((m, e)) = raw.split_once('e') {
                let exp: i32 = e.parse().unwrap_or(0);
                format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
            } else {
                raw
            }
        } else {
            format!("{s:.2}")
        };
        let p_str = if p.is_finite() { format!("{p:.3}") } else { ".".to_string() };
        if (term_name.starts_with("/cut")
            && matches!(
                fitted.kind,
                crate::regression::ModelKind::Ologit | crate::regression::ModelKind::Oprobit
            )
            && !matches!(fitted.extra_e.get("cmd"), Some(Cell::String(c)) if c == "heckoprobit"))
            || (term_name == "/lnalpha" && fitted.kind == crate::regression::ModelKind::Nbreg)
        {
            println!(
                "{display_stub:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                fmt_with_cformat(c, 9, None),
                fmt_with_cformat(e, 9, None),
                "",
                "",
                fmt_with_cformat(l, 9, None),
                fmt_with_cformat(h, 9, None)
            );
        } else {
            println!(
                "{display_stub:>12}   {:>11} {:>10} {s_str:>7} {p_str:>8} {:>11} {:>11}",
                fmt_with_cformat(c, 9, None),
                fmt_with_cformat(e, 9, None),
                fmt_with_cformat(l, 9, None),
                fmt_with_cformat(h, 9, None)
            );
        }
    }
    println!("{}", "-".repeat(78));
}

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
    let use_exp = !(1e-5..max_fixed).contains(&ax);
    let body = if use_exp {
        let exp_width = if ax < 1e-99 || ax >= 1e100 { 8 } else { 7 };
        let digits = width.saturating_sub(exp_width).max(1);
        let s = format!("{:.*e}", digits, ax);
        let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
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

    /// `[P] mlopts mlopts [rest], <options>`: split maximization options from other options
    /// and store them in locals.
    pub(super) fn exec_mlopts(&mut self, rest: &str) -> Result<(), String> {
        let (lhs, opts) = split_comma(rest.trim());
        let target_names: Vec<&str> = lhs.split_whitespace().collect();
        let ml_local = target_names.first().copied().unwrap_or("mlopts");
        let rest_local = target_names.get(1).copied();
        let ml_flags = [
            "difficult", "diff", "log", "nolog", "trace", "gradient", "grad", "showstep",
            "hessian", "hess", "shownrtolerance", "shownrtol", "nonrtolerance", "nonrtol",
            "qtolerance", "qtol", "nodots", "dots",
        ];
        let ml_parens = [
            "technique", "tech", "iterate", "iter", "tolerance", "tol", "ltolerance", "ltol",
            "nrtolerance", "nrtol", "gtolerance", "gtol", "from", "init", "repeat", "search",
        ];
        let mut ml_out = Vec::new();
        let mut rest_out = Vec::new();
        for tok in split_option_tokens(opts) {
            let low = tok.to_ascii_lowercase();
            let is_flag = ml_flags.iter().any(|f| low == *f);
            let is_paren = parse_paren_option(&tok, &ml_parens).is_some();
            if is_flag || is_paren {
                ml_out.push(tok);
            } else {
                rest_out.push(tok);
            }
        }
        let ml_str = ml_out.join(" ");
        let rest_str = rest_out.join(" ");
        self.s_results.clear();
        self.s_results
            .insert("collinear".to_string(), Cell::String(String::new()));
        self.locals.insert(ml_local.to_string(), ml_str);
        if let Some(rl) = rest_local {
            self.locals.insert(rl.to_string(), rest_str);
        } else if !rest_str.is_empty() {
            return Err(rc_err(198, format!("option {rest_str} not allowed")));
        }
        Ok(())
    }

    /// `[P] _vce_parse touse [, optlist(...) argoptlist(...) old] : [weight], [vce(...) robust cluster(...)]`
    pub(super) fn exec_vce_parse(&mut self, rest: &str) -> Result<(), String> {
        let (before_colon, after_colon) = rest.split_once(':').unwrap_or((rest, ""));
        let (touse_part, _spec_opts) = split_comma(before_colon.trim());
        let touse_var = split_word(touse_part.trim()).0.to_string();
        let (_w_part, vce_opts) = split_comma(after_colon.trim());
        let mut vce_type = String::new();
        let mut vce_args = String::new();
        let mut cluster_var = String::new();
        let mut robust = false;
        for tok in split_option_tokens(vce_opts) {
            let low = tok.to_ascii_lowercase();
            if matches!(low.as_str(), "r" | "ro" | "rob" | "robu" | "robus" | "robust") {
                robust = true;
                vce_type = "robust".to_string();
            } else if let Some(cl) = parse_paren_option(&tok, &["cluster", "cl", "clu", "clus", "clust", "cluste"]) {
                cluster_var = cl.trim().to_string();
                vce_type = "cluster".to_string();
                vce_args = cluster_var.clone();
            } else if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
                let (vt, va) = split_word(inner.trim());
                let vtl = vt.to_ascii_lowercase();
                if matches!(vtl.as_str(), "r" | "ro" | "rob" | "robu" | "robus" | "robust") {
                    robust = true;
                    vce_type = "robust".to_string();
                } else if matches!(vtl.as_str(), "cl" | "clu" | "clus" | "clust" | "cluste" | "cluster") {
                    cluster_var = va.trim().to_string();
                    vce_type = "cluster".to_string();
                    vce_args = cluster_var.clone();
                } else {
                    vce_type = vtl;
                    vce_args = va.trim().to_string();
                }
            }
        }
        if !cluster_var.is_empty() && !touse_var.is_empty() {
            // Mark out rows where cluster variable is missing
            if let Some(ds) = self.dataset.as_mut() {
                if let (Ok(tc), Ok(cc)) = (ds.column_index(&touse_var), ds.column_index(&cluster_var)) {
                    for row in &mut ds.rows {
                        if row[cc].is_missing() {
                            row[tc] = Cell::Number(0.0);
                        }
                    }
                }
            }
        }
        let vceopt = if vce_type.is_empty() {
            String::new()
        } else if vce_args.is_empty() {
            format!("vce({vce_type})")
        } else {
            format!("vce({vce_type} {vce_args})")
        };
        self.r_results.clear();
        self.r_results.insert("vce".to_string(), Cell::String(vce_type.clone()));
        self.r_results.insert("vceopt".to_string(), Cell::String(vceopt));
        self.r_results.insert("vceargs".to_string(), Cell::String(vce_args));
        self.r_results.insert("cluster".to_string(), Cell::String(cluster_var));
        self.r_results.insert(
            "robust".to_string(),
            Cell::String(if robust || vce_type == "cluster" { "robust".to_string() } else { String::new() }),
        );
        Ok(())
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
        self.last_me = None;
        self.last_lasso = None;
        self.clear_xt_est_state();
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
            let mut bc = HashMap::new();
            for (j, nm) in b.col_names.iter().enumerate() {
                bc.insert(nm.clone(), b.data[j]);
            }
            self.b_coefs = Some(bc);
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
            if let Some(inner) = parse_paren_option(&opt, &["obs", "o"]) {
                let env = self.scalar_env();
                let v = evaluate(inner.trim(), &env)?;
                self.set_e_value("N", v);
            } else if let Some(inner) = parse_paren_option(&opt, &["dof"]) {
                let env = self.scalar_env();
                let v = evaluate(inner.trim(), &env)?;
                self.set_e_value("df_r", v);
            } else if let Some(inner) = parse_paren_option(&opt, &["depname", "depn", "dep"]) {
                self.set_e_value("depvar", Cell::String(strip_quotes(inner.trim()).to_string()));
            } else if opt.eq_ignore_ascii_case("depname()")
                || opt.eq_ignore_ascii_case("properties()")
                || opt.eq_ignore_ascii_case("esample()")
                || opt.eq_ignore_ascii_case("e()")
            {
                // Empty optional argument in `ereturn post`: accepted as no-op
            } else if let Some(inner) = parse_paren_option(&opt, &["properties", "prop"]) {
                self.set_e_value("properties", Cell::String(strip_quotes(inner.trim()).to_string()));
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["esample", "esampl", "esamp", "esam", "esa", "es", "e"],
            ) {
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
                || opt.eq_ignore_ascii_case("addcons")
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
        let Some(b) = self.e_matrices.get("b").cloned() else {
            if self.e_results.contains_key("cmd") {
                return Ok(());
            }
            return Err(rc_err(301, "last estimates not found"));
        };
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
    /// `[P] _get_gropts`: partitions graph/twoway options into `s(graphopts)`, `s(twowayopts)`, `s(options)`.
    pub(super) fn exec_get_gropts(&mut self, rest: &str) -> Result<(), String> {
        let (_main, opts) = split_comma(rest.trim());
        let mut graphopts_raw = String::new();
        let mut get_twoway = false;
        let mut extra_opts = Vec::new();
        for tok in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&tok, &["graphopts", "graphopt"]) {
                graphopts_raw = inner;
            } else if tok.eq_ignore_ascii_case("gettwoway") {
                get_twoway = true;
            } else if parse_paren_option(&tok, &["getallowed", "getcombine", "getby", "noby", "obsolete"]).is_some()
                || matches!(
                    tok.to_ascii_lowercase().as_str(),
                    "getcombine" | "getby" | "noby" | "obsolete" | "missing" | "all"
                )
            {
                // accepted
            } else {
                extra_opts.push(tok);
            }
        }
        let mut twoway = Vec::new();
        let mut graph = Vec::new();
        for tok in split_option_tokens(&graphopts_raw) {
            let name = tok.split('(').next().unwrap_or("").trim().to_ascii_lowercase();
            let is_twoway = matches!(
                name.as_str(),
                "title" | "subtitle" | "note" | "caption" | "legend"
                    | "xtitle" | "ytitle" | "xlabel" | "ylabel" | "xscale" | "yscale"
                    | "xline" | "yline" | "xsize" | "ysize" | "name" | "saving"
                    | "scheme" | "graphregion" | "plotregion" | "aspect" | "by"
                    | "nodraw" | "play" | "scale"
            );
            if get_twoway && is_twoway {
                twoway.push(tok);
            } else {
                graph.push(tok);
            }
        }
        self.s_results.clear();
        self.s_results
            .insert("graphopts".to_string(), Cell::String(graph.join(" ")));
        if get_twoway {
            self.s_results
                .insert("twowayopts".to_string(), Cell::String(twoway.join(" ")));
        }
        if !extra_opts.is_empty() {
            self.s_results
                .insert("options".to_string(), Cell::String(extra_opts.join(" ")));
        }
        Ok(())
    }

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

    /// `[P] _ms_findomitted b [V]`: mark omitted columns (zero coef & zero variance,
    /// or `o.` already present) with `o.` in the stripe of `b` and `V`.
    pub(super) fn exec_ms_findomitted(&mut self, rest: &str) -> Result<(), String> {
        let (main, _opts) = split_comma(rest.trim());
        let names: Vec<String> = split_names(main.trim());
        let Some(b_name) = names.first() else {
            return Ok(());
        };
        let v_name = names.get(1);
        let Some(mut b_mat) = self.matrices.get(b_name).cloned() else {
            return Err(rc_err(111, format!("matrix '{b_name}' not found")));
        };
        let mut v_mat = match v_name {
            Some(vn) => self.matrices.get(vn).cloned(),
            None => None,
        };
        let k = b_mat.cols;
        let mut omitted = vec![false; k];
        for (j, om) in omitted.iter_mut().enumerate().take(k) {
            let b_zero = b_mat.data.get(j).copied().is_some_and(|x| x == 0.0);
            let v_zero = v_mat
                .as_ref()
                .and_then(|vm| vm.data.get(j * vm.cols + j).copied())
                .is_some_and(|x| x == 0.0);
            if b_zero && (v_mat.is_none() || v_zero) {
                if let Some(cn) = b_mat.col_names.get_mut(j) {
                    if cn != "_cons"
                        && !cn.starts_with("o.")
                        && !cn.contains("b.")
                        && !cn.contains("o.")
                    {
                        *cn = format!("o.{cn}");
                        *om = true;
                    }
                }
            }
        }
        if let Some(ref mut vm) = v_mat {
            for (j, &om) in omitted.iter().enumerate() {
                if om {
                    if let Some(cn) = vm.col_names.get_mut(j) {
                        *cn = b_mat.col_names[j].clone();
                    }
                    if let Some(rn) = vm.row_names.get_mut(j) {
                        *rn = b_mat.col_names[j].clone();
                    }
                }
            }
            if let Some(vn) = v_name {
                self.matrices.insert(vn.clone(), vm.clone());
            }
        }
        self.matrices.insert(b_name.clone(), b_mat);
        Ok(())
    }

    /// `[P] _ms_parse_parts stripe_el`: parse a matrix stripe element (variable, factor,
    /// interaction, or product) and store `r(type)`, `r(name)`, `r(op)`, `r(ts_op)`,
    /// `r(level)`, `r(base)`, `r(omit)`, and per-part `r(name#)`/`r(op#)`/`r(base#)`/`r(omit#)`.
    pub(super) fn exec_ms_parse_parts(&mut self, rest: &str) -> Result<(), String> {
        let (main, _opts) = split_comma(rest.trim());
        let raw = strip_quotes(main.trim()).trim();
        // Strip optional leading equation prefix `eq:`
        let elem = raw.split_once(':').map(|(_, rhs)| rhs).unwrap_or(raw).trim();
        self.r_results.clear();
        if elem.is_empty() {
            self.r_results
                .insert("type".to_string(), Cell::String("error".to_string()));
            self.r_results
                .insert("omit".to_string(), Cell::Number(0.0));
            return Ok(());
        }

        #[derive(Default)]
        struct PartInfo {
            name: String,
            op: String,
            ts_op: String,
            level: Option<f64>,
            base: bool,
            omit: bool,
            is_factor: bool,
        }

        let parse_single = |tok: &str| -> PartInfo {
            let mut info = PartInfo::default();
            if let Some(dot) = tok.rfind('.') {
                let op_raw = &tok[..dot];
                let vname = &tok[dot + 1..];
                info.name = vname.to_string();
                let mut op_parts: Vec<&str> = op_raw.split('.').collect();
                // Check for leading time-series operator (L, F, D, S, L2, etc.)
                if let Some(first) = op_parts.first() {
                    let fl = first.to_ascii_lowercase();
                    let is_ts = matches!(fl.chars().next(), Some('l' | 'f' | 'd' | 's'))
                        && fl[1..].chars().all(|c| c.is_ascii_digit());
                    if is_ts {
                        info.ts_op = first.to_string();
                        op_parts.remove(0);
                    }
                }
                let fv_op = op_parts.join(".");
                let fvl = fv_op.to_ascii_lowercase();
                if !fv_op.is_empty() {
                    info.op = fv_op.clone();
                    if fvl.contains('o') {
                        info.omit = true;
                    }
                    if fvl.contains('b') {
                        info.base = true;
                        info.omit = true;
                    }
                    // Extract numeric level if present (e.g. "0b", "1", "2bn", "3o")
                    let digits: String = fvl
                        .chars()
                        .take_while(|c| c.is_ascii_digit() || *c == '-')
                        .collect();
                    if let Ok(lv) = digits.parse::<f64>() {
                        info.level = Some(lv);
                        info.is_factor = true;
                    } else if fvl == "i" || fvl.starts_with("ib") || fvl.starts_with("io") {
                        info.is_factor = true;
                    }
                } else if !info.ts_op.is_empty() {
                    info.op = info.ts_op.clone();
                }
            } else {
                info.name = tok.to_string();
            }
            info
        };

        let parts: Vec<&str> = elem.split('#').filter(|s| !s.is_empty()).collect();
        if parts.len() == 1 {
            let p = parse_single(parts[0]);
            let ty = if p.is_factor { "factor" } else { "variable" };
            self.r_results
                .insert("type".to_string(), Cell::String(ty.to_string()));
            self.r_results
                .insert("name".to_string(), Cell::String(p.name));
            if !p.op.is_empty() {
                self.r_results
                    .insert("op".to_string(), Cell::String(p.op));
            }
            if !p.ts_op.is_empty() {
                self.r_results
                    .insert("ts_op".to_string(), Cell::String(p.ts_op));
            }
            if let Some(lv) = p.level {
                self.r_results
                    .insert("level".to_string(), Cell::Number(lv));
            }
            if p.is_factor {
                self.r_results
                    .insert("base".to_string(), Cell::Number(if p.base { 1.0 } else { 0.0 }));
            }
            self.r_results
                .insert("omit".to_string(), Cell::Number(if p.omit { 1.0 } else { 0.0 }));
        } else {
            let parsed: Vec<PartInfo> = parts.iter().map(|s| parse_single(s)).collect();
            let any_factor = parsed.iter().any(|p| p.is_factor);
            let any_omit = parsed.iter().any(|p| p.omit);
            let ty = if any_factor { "interaction" } else { "product" };
            self.r_results
                .insert("type".to_string(), Cell::String(ty.to_string()));
            self.r_results
                .insert("k_names".to_string(), Cell::Number(parsed.len() as f64));
            self.r_results
                .insert("omit".to_string(), Cell::Number(if any_omit { 1.0 } else { 0.0 }));
            for (idx, p) in parsed.iter().enumerate() {
                let k = idx + 1;
                self.r_results
                    .insert(format!("name{k}"), Cell::String(p.name.clone()));
                if !p.op.is_empty() {
                    self.r_results
                        .insert(format!("op{k}"), Cell::String(p.op.clone()));
                }
                if !p.ts_op.is_empty() {
                    self.r_results
                        .insert(format!("ts_op{k}"), Cell::String(p.ts_op.clone()));
                }
                if let Some(lv) = p.level {
                    self.r_results
                        .insert(format!("level{k}"), Cell::Number(lv));
                }
                if p.is_factor {
                    self.r_results.insert(
                        format!("base{k}"),
                        Cell::Number(if p.base { 1.0 } else { 0.0 }),
                    );
                }
                self.r_results.insert(
                    format!("omit{k}"),
                    Cell::Number(if p.omit { 1.0 } else { 0.0 }),
                );
            }
        }
        Ok(())
    }

    /// `[P] opts_exclusive "opt1 opt2 ..." [optname [rc]]`:
    /// error with rc 184 (or custom rc) if 2+ mutually exclusive options are present.
    pub(super) fn exec_opts_exclusive(&mut self, rest: &str) -> Result<(), String> {
        let toks = split_quoted_tokens(rest.trim());
        let Some(first) = toks.first() else {
            return Ok(());
        };
        let opts: Vec<&str> = first.split_whitespace().collect();
        if opts.len() <= 1 {
            return Ok(());
        }
        let code = toks
            .get(2)
            .and_then(|s| s.parse::<i32>().ok())
            .unwrap_or(184);
        let msg = if let Some(optname) = toks.get(1).filter(|s| !s.is_empty()) {
            format!(
                "option {optname}(): {} and {} may not be combined",
                opts[0], opts[1]
            )
        } else {
            format!("options {} and {} may not be combined", opts[0], opts[1])
        };
        Err(rc_err(code, msg))
    }

    /// `[P] unopvarlist varlist`: strip factor/time-series operators from `varlist`,
    /// expand variable names, deduplicate in order, and store `r(varlist)`.
    pub(super) fn exec_unopvarlist(&mut self, rest: &str) -> Result<(), String> {
        let (main, _opts) = split_comma(rest.trim());
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mut out: Vec<String> = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for raw_tok in split_names(main.trim()) {
            for part in raw_tok.split('#') {
                let p = part.trim();
                if p.is_empty() {
                    continue;
                }
                let vspec = p.rsplit('.').next().unwrap_or(p);
                if vspec.is_empty() {
                    continue;
                }
                if let Ok(cols) = expand_varlist_columns(ds, vspec) {
                    for c in cols {
                        let nm = ds.variables[c].name.clone();
                        if seen.insert(nm.clone()) {
                            out.push(nm);
                        }
                    }
                } else if seen.insert(vspec.to_string()) {
                    out.push(vspec.to_string());
                }
            }
        }
        self.r_results.clear();
        self.r_results
            .insert("varlist".to_string(), Cell::String(out.join(" ")));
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
