use super::ptrace::{resolve_ptrace_path, write_stptrace_file};
use super::state::{current_tc_seconds, is_ds_row_incomplete};
use super::*;
use crate::mi::impute::{
    impute_intreg_ext, impute_logit_ext, impute_mlogit_ext, impute_nbreg_ext, impute_ologit_ext,
    impute_pmm_ext, impute_poisson_ext, impute_regress_ext, impute_truncreg_ext,
    impute_univariate_dispatch, ImputeOpts,
};
use crate::mi::mvn::{impute_mvn_da, mvn_em, MvnInit, MvnPrior};
use crate::output::println;

#[derive(Debug, Clone)]
struct EqSpec {
    method: String,
    ivar: String,
    custom_rhs: Option<Vec<String>>,
    include_vars: Vec<String>,
    omit_vars: Vec<String>,
    noimputed: bool,
    ascontinuous: bool,
    eq_if: Option<String>,
    cond_if: Option<String>,
    opts: ImputeOpts,
}

fn strip_trailing_if_in(s: &str) -> (String, Option<String>, Option<(usize, usize)>) {
    let mut main = s.trim().to_string();
    let mut if_expr: Option<String> = None;
    let mut in_range: Option<(usize, usize)> = None;

    // Scan at top-level (depth 0, outside quotes) for ` if ` and ` in `
    let bytes = main.as_bytes();
    let mut depth = 0usize;
    let mut in_q = false;
    let mut q_ch = b'"';
    let mut if_pos: Option<usize> = None;
    let mut in_pos: Option<usize> = None;
    let mut i = 0;
    while i < bytes.len() {
        let b = bytes[i];
        if in_q {
            if b == q_ch {
                in_q = false;
            }
            i += 1;
            continue;
        }
        if b == b'"' || b == b'\'' {
            in_q = true;
            q_ch = b;
            i += 1;
            continue;
        }
        if b == b'(' || b == b'[' {
            depth += 1;
        } else if b == b')' || b == b']' {
            depth = depth.saturating_sub(1);
        } else if depth == 0 && b.is_ascii_whitespace() {
            let rest = &main[i..];
            let trimmed_r = rest.trim_start();
            let ws_len = rest.len() - trimmed_r.len();
            if if_pos.is_none()
                && (trimmed_r.starts_with("if ")
                    || trimmed_r.starts_with("if\t")
                    || trimmed_r.starts_with("if("))
            {
                if_pos = Some(i);
                i += ws_len + 2;
                continue;
            }
            if in_pos.is_none() && (trimmed_r.starts_with("in ") || trimmed_r.starts_with("in\t")) {
                in_pos = Some(i);
                i += ws_len + 2;
                continue;
            }
        }
        i += 1;
    }

    let first_qual = match (if_pos, in_pos) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (Some(a), None) => Some(a),
        (None, Some(b)) => Some(b),
        (None, None) => None,
    };

    if let Some(pos) = first_qual {
        let before = main[..pos].trim().to_string();
        if let Some(ip) = if_pos {
            let end = in_pos.filter(|&p| p > ip).unwrap_or(main.len());
            let raw = main[ip..end].trim();
            let expr = raw.strip_prefix("if").unwrap_or(raw).trim().to_string();
            if !expr.is_empty() {
                if_expr = Some(expr);
            }
        }
        if let Some(np) = in_pos {
            let end = if_pos.filter(|&p| p > np).unwrap_or(main.len());
            let raw = main[np..end].trim();
            let spec = raw.strip_prefix("in").unwrap_or(raw).trim();
            if let Some((a, b)) = spec.split_once('/') {
                if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                    in_range = Some((lo.max(1), hi));
                }
            }
        }
        main = before;
    }
    (main, if_expr, in_range)
}

fn strip_weights_bracket(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut in_br = false;
    for ch in s.chars() {
        if ch == '[' {
            in_br = true;
        } else if ch == ']' {
            in_br = false;
        } else if !in_br {
            out.push(ch);
        }
    }
    out
}

fn capitalize_first(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        None => String::new(),
        Some(f) => f.to_uppercase().collect::<String>() + c.as_str(),
    }
}

fn method_display_name(method: &str) -> &'static str {
    match method {
        "regress" | "reg" => "linear regression",
        "pmm" => "predictive mean matching",
        "truncreg" => "truncated regression",
        "intreg" => "interval regression",
        "logit" => "logistic regression",
        "ologit" => "ordered logistic regression",
        "mlogit" => "multinomial logistic regression",
        "poisson" => "Poisson regression",
        "nbreg" => "negative binomial regression",
        "mvn" => "multivariate normal regression",
        "monotone" => "Monotone method",
        "chained" => "Chained equations",
        _ => "user-defined method",
    }
}

fn is_categorical_method(method: &str) -> bool {
    matches!(method, "logit" | "ologit" | "mlogit")
}

fn canonical_uv_method(raw: &str) -> String {
    match raw.trim().to_ascii_lowercase().as_str() {
        "reg" | "regress" => "regress".to_string(),
        "pmm" => "pmm".to_string(),
        "truncreg" | "trunc" => "truncreg".to_string(),
        "intreg" => "intreg".to_string(),
        "logit" => "logit".to_string(),
        "ologit" => "ologit".to_string(),
        "mlogit" => "mlogit".to_string(),
        "poisson" | "pois" => "poisson".to_string(),
        "nbreg" => "nbreg".to_string(),
        other => other.to_string(),
    }
}

fn build_row_mask(
    interp: &Interpreter,
    ds: &Dataset,
    if_expr: Option<&str>,
    in_range: Option<(usize, usize)>,
) -> Result<Vec<bool>, String> {
    let n = ds.row_count();
    let mut mask = vec![true; n];
    if let Some((lo, hi)) = in_range {
        for (r, m) in mask.iter_mut().enumerate() {
            let obs1 = r + 1;
            *m = obs1 >= lo && obs1 <= hi;
        }
    }
    if let Some(expr) = if_expr {
        let e = expr.trim();
        if !e.is_empty() {
            for (r, m) in mask.iter_mut().enumerate() {
                if !*m {
                    continue;
                }
                let val = interp.eval_expr_for_row(ds, r, e)?;
                *m = val.as_number().is_some_and(|v| v != 0.0);
            }
        }
    }
    Ok(mask)
}

/// Check if missingness patterns across `cols` are monotone (can be nested strictly).
fn check_monotone_order(ds: &Dataset, cols: &[usize], sample_mask: &[bool]) -> (bool, Vec<usize>) {
    let k = cols.len();
    let mut miss_counts: Vec<(usize, usize)> = (0..k)
        .map(|j| {
            let cnt = (0..ds.row_count())
                .filter(|&r| sample_mask[r] && is_soft_missing(&ds.rows[r][cols[j]]))
                .count();
            (j, cnt)
        })
        .collect();
    miss_counts.sort_by_key(|&(_, cnt)| cnt);
    let order: Vec<usize> = miss_counts.iter().map(|&(j, _)| j).collect();
    let mut is_mono = true;
    for r in 0..ds.row_count() {
        if !sample_mask[r] {
            continue;
        }
        let mut seen_miss = false;
        for &j in &order {
            if is_soft_missing(&ds.rows[r][cols[j]]) {
                seen_miss = true;
            } else if seen_miss {
                is_mono = false;
                break;
            }
        }
        if !is_mono {
            break;
        }
    }
    (is_mono, order)
}

fn build_intreg_m0_col(ds: &Dataset, ll_col: usize, ul_col: usize) -> Vec<Cell> {
    let mut m0_col = Vec::with_capacity(ds.row_count());
    for r in 0..ds.row_count() {
        let l = &ds.rows[r][ll_col];
        let u = &ds.rows[r][ul_col];
        if matches!(l, Cell::ExtendedMissing(_)) || matches!(u, Cell::ExtendedMissing(_)) {
            m0_col.push(Cell::ExtendedMissing(
                dta::stata::missing_value::MissingValue::A,
            ));
        } else if let (Some(lv), Some(uv)) = (l.as_number(), u.as_number()) {
            if (lv - uv).abs() <= 1e-12 {
                m0_col.push(Cell::Number(lv));
            } else {
                m0_col.push(Cell::Missing);
            }
        } else {
            m0_col.push(Cell::Missing);
        }
    }
    m0_col
}

fn is_monotone_in_given_order(ds: &Dataset, cols: &[usize], sample_mask: &[bool]) -> bool {
    for r in 0..ds.row_count() {
        if !sample_mask[r] {
            continue;
        }
        let mut seen_miss = false;
        for &col in cols {
            if is_soft_missing(&ds.rows[r][col]) {
                seen_miss = true;
            } else if seen_miss {
                return false;
            }
        }
    }
    true
}

fn parse_limit_opt(ds: &Dataset, raw: &str) -> Result<(Option<f64>, Option<usize>), String> {
    let t = raw.trim();
    if t.is_empty() || t == "." {
        return Ok((None, None));
    }
    if let Ok(v) = t.parse::<f64>() {
        return Ok((Some(v), None));
    }
    let col = ds.column_index(t)?;
    Ok((None, Some(col)))
}

fn parse_uv_spec_options(
    ds: &Dataset,
    opts_str: &str,
    base: &mut ImputeOpts,
    eq: &mut EqSpec,
) -> Result<(), String> {
    for opt in split_option_tokens(opts_str) {
        if let Some(inner) = parse_paren_option(&opt, &["knn"]) {
            base.knn = inner
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid knn(): {inner}")))?;
        } else if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
            let (c, col) = parse_limit_opt(ds, &inner)?;
            base.ll_const = c;
            base.ll_col = col;
        } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
            let (c, col) = parse_limit_opt(ds, &inner)?;
            base.ul_const = c;
            base.ul_col = col;
        } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
            base.offset_col = Some(ds.column_index(inner.trim())?);
            base.offset_is_log = false;
        } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
            base.offset_col = Some(ds.column_index(inner.trim())?);
            base.offset_is_log = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["dispersion", "disp"]) {
            let d = inner.trim().to_ascii_lowercase();
            base.dispersion_const = d.starts_with("const");
        } else if let Some(inner) = parse_paren_option(&opt, &["baseoutcome", "base"]) {
            base.baseoutcome = Some(
                inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid baseoutcome(): {inner}")))?,
            );
        } else if let Some(inner) = parse_paren_option(&opt, &["conditional", "cond"]) {
            let raw = inner.trim();
            let expr = raw.strip_prefix("if").unwrap_or(raw).trim().to_string();
            eq.cond_if = Some(expr);
        } else if let Some(inner) = parse_paren_option(&opt, &["include", "incl"]) {
            eq.include_vars.extend(split_names(&inner));
        } else if let Some(inner) = parse_paren_option(&opt, &["omit"]) {
            eq.omit_vars.extend(split_names(&inner));
        } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
            base.noconstant = true;
        } else if opt.eq_ignore_ascii_case("bootstrap") || opt.eq_ignore_ascii_case("boot") {
            base.bootstrap = true;
        } else if opt.eq_ignore_ascii_case("augment") || opt.eq_ignore_ascii_case("aug") {
            base.augment = true;
        } else if opt.eq_ignore_ascii_case("noimputed") {
            eq.noimputed = true;
        } else if opt.eq_ignore_ascii_case("ascontinuous") || opt.eq_ignore_ascii_case("ascont") {
            eq.ascontinuous = true;
        } else if opt.eq_ignore_ascii_case("force") {
            base.force = true;
        } else if opt.eq_ignore_ascii_case("noisily") || opt.eq_ignore_ascii_case("nolog") {
            // accepted per-equation flags
        } else {
            // ignore unknown maximize options like iterate(#)
        }
    }
    Ok(())
}

/// Tokenize LHS of `monotone` or `chained` preserving parenthesized groups like `(exp(lnbmi))`.
fn tokenize_eq_side(s: &str) -> Vec<(bool, String)> {
    let mut out = Vec::new();
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        if bytes[i] == b'(' {
            let start = i + 1;
            let mut depth = 1usize;
            i += 1;
            while i < bytes.len() && depth > 0 {
                if bytes[i] == b'(' {
                    depth += 1;
                } else if bytes[i] == b')' {
                    depth -= 1;
                }
                i += 1;
            }
            let inner = s[start..i.saturating_sub(1)].trim().to_string();
            out.push((true, inner));
        } else {
            let start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'(' {
                i += 1;
            }
            let tok = s[start..i].trim().to_string();
            if !tok.is_empty() {
                out.push((false, tok));
            }
        }
    }
    out
}

fn expand_varlist_simple(ds: &Dataset, raw_tokens: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    for tok in raw_tokens {
        if let Some((a, b)) = tok.split_once('-') {
            if !a.is_empty() && !b.is_empty() {
                if let (Some(ia), Some(ib)) = (ds.variable_index(a), ds.variable_index(b)) {
                    let (lo, hi) = if ia <= ib { (ia, ib) } else { (ib, ia) };
                    for idx in lo..=hi {
                        out.push(ds.variables[idx].name.clone());
                    }
                    continue;
                }
            }
        }
        out.push(tok.clone());
    }
    out
}

fn format_obs_table(
    ivars: &[String],
    rows: &[(usize, usize, usize, usize)],
    by_labels: Option<&[String]>,
) {
    println!();
    println!("                                      Observations per m");
    println!("------------------------------------------------------------------------------");
    if by_labels.is_some() {
        println!("by()");
    }
    println!(
        "{:>16} | {:>10}  {:>10}  {:>10}  {:>10}",
        "Variable", "Complete", "Incomplete", "Imputed", "Total"
    );
    println!("-----------------+------------------------------------------------------------");
    if let Some(labels) = by_labels {
        let g = labels.len();
        let k = ivars.len();
        for (gi, glabel) in labels.iter().enumerate() {
            println!("{glabel}");
            for (vi, vname) in ivars.iter().enumerate() {
                let (c, inc, imp, tot) = rows[gi * k + vi];
                println!("{vname:>16} | {c:>10}  {inc:>10}  {imp:>10}  {tot:>10}");
            }
            println!();
        }
        println!("Overall");
        for (vi, vname) in ivars.iter().enumerate() {
            let (mut c, mut inc, mut imp, mut tot) = (0, 0, 0, 0);
            for gi in 0..g {
                let r = rows[gi * k + vi];
                c += r.0;
                inc += r.1;
                imp += r.2;
                tot += r.3;
            }
            println!("{vname:>16} | {c:>10}  {inc:>10}  {imp:>10}  {tot:>10}");
        }
    } else {
        for (vi, vname) in ivars.iter().enumerate() {
            let (c, inc, imp, tot) = rows[vi];
            println!("{vname:>16} | {c:>10}  {inc:>10}  {imp:>10}  {tot:>10}");
        }
    }
    println!("------------------------------------------------------------------------------");
    println!("(Complete + Incomplete = Total; Imputed is the minimum across m");
    println!(" of the number of filled-in observations.)");
}

fn mat_from_2d(data: &[Vec<f64>], rnames: &[String], cnames: &[String]) -> StataMatrix {
    let nr = data.len();
    let nc = if nr > 0 { data[0].len() } else { 0 };
    let mut m = StataMatrix::filled(nr, nc, 0.0);
    for (i, row) in data.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            m.data[i * nc + j] = v;
        }
    }
    m.row_names = rnames.to_vec();
    m.col_names = cnames.to_vec();
    m
}

impl Interpreter {
    pub(crate) fn exec_u_mi_impute_user_setup(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (_, if_expr, _) = strip_trailing_if_in(main);
        let mut ivars = Vec::new();
        let mut xvars = Vec::new();
        let mut orderasis = false;
        let mut title1 = "Multiple imputation".to_string();
        let mut title2 = String::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["ivars"]) {
                ivars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["xvars"]) {
                xvars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["title1"]) {
                title1 = inner.trim().trim_matches('"').to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["title2"]) {
                title2 = inner.trim().trim_matches('"').to_string();
            } else if opt.eq_ignore_ascii_case("orderasis") {
                orderasis = true;
            }
        }
        if ivars.is_empty() {
            return Err(rc_err(198, "u_mi_impute_user_setup requires ivars()"));
        }
        self.globals
            .insert("MI_IMPUTE_user_ivars".to_string(), ivars.join(" "));
        self.globals
            .insert("MI_IMPUTE_user_xvars".to_string(), xvars.join(" "));
        self.globals.insert(
            "MI_IMPUTE_user_k_ivars".to_string(),
            ivars.len().to_string(),
        );
        self.globals.insert(
            "MI_IMPUTE_user_opt_orderasis".to_string(),
            if orderasis { "orderasis" } else { "" }.to_string(),
        );
        self.globals
            .insert("MI_IMPUTE_user_title1".to_string(), title1);
        if !title2.is_empty() {
            self.globals
                .insert("MI_IMPUTE_user_title2".to_string(), title2);
        }
        if let Some(ife) = if_expr {
            self.globals.insert("MI_IMPUTE_user_if".to_string(), ife);
        }
        for (idx, iv) in ivars.iter().enumerate() {
            self.globals
                .insert(format!("MI_IMPUTE_user_ivar{}", idx + 1), iv.clone());
        }
        if ivars.len() == 1 {
            self.globals
                .insert("MI_IMPUTE_user_ivar".to_string(), ivars[0].clone());
        }
        Ok(())
    }

    pub(super) fn exec_mi_impute(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.assert_mi_set()?;
        let (method_word, after_method_raw) = split_word(rest.trim());
        let method_lc = method_word.trim_end_matches(',').to_ascii_lowercase();
        let after_method = if method_word.ends_with(',') {
            format!(",{}", after_method_raw)
        } else {
            after_method_raw.to_string()
        };

        // Check for user-defined method if not built-in
        let is_builtin = matches!(
            method_lc.as_str(),
            "regress"
                | "reg"
                | "pmm"
                | "truncreg"
                | "trunc"
                | "intreg"
                | "logit"
                | "ologit"
                | "mlogit"
                | "poisson"
                | "pois"
                | "nbreg"
                | "mvn"
                | "monotone"
                | "chained"
        );
        if !is_builtin {
            let parse_prog = format!("mi_impute_cmd_{method_lc}_parse");
            if self.programs.contains_key(&parse_prog) {
                return self.exec_mi_impute_usermethod(&method_lc, &after_method, style, quiet);
            }
            return Err(rc_err(
                198,
                format!("mi impute method '{method_lc}' is not implemented"),
            ));
        }

        let (main_raw, options) = split_comma(after_method.trim());
        let main_nowgt = strip_weights_bracket(main_raw);
        let (main_clean, global_if, global_in) = strip_trailing_if_in(&main_nowgt);

        let mut add_m: usize = 0;
        let mut replace = false;
        let mut use_double = false;
        let mut seed_opt: Option<u64> = None;
        let mut by_vars: Vec<String> = Vec::new();
        let mut by_missing = false;
        let mut _by_noreport = false;
        let mut _by_nolegend = false;
        let mut _by_nostop = false;
        let mut dots = false;
        let mut _noisily = false;
        let mut nolegend = false;
        let mut _nolog = false;
        let mut noupdate = false;
        let mut dryrun = false;
        let mut report = false;
        let mut custom = false;
        let mut nomonotone = false;
        let mut nomonotonechk = false;
        let mut orderasis = false;
        let mut chainonly = false;
        let mut _chaindots = false;
        let mut emonly = false;
        let mut mcmconly = false;
        let mut initmcmc_cc = false;
        let mut em_max_iter: usize = 100;
        let mut em_tol: f64 = 1e-5;
        let mut em_init = MvnInit::Ac;
        let mut prior = MvnPrior::Uniform;
        let mut prior_name = "uniform".to_string();
        let mut ridge_df: Option<f64> = None;
        let mut saveptrace: Option<(String, bool)> = None;
        let mut savewlf: Option<(String, bool)> = None;
        let mut savetrace: Option<(String, bool, bool, bool)> = None;
        let mut burnin: usize = if method_lc == "mvn" { 100 } else { 10 };
        let mut burnbetween: usize = 100;

        let mut base_opts = ImputeOpts::default();
        let mut eq_global = EqSpec {
            method: canonical_uv_method(&method_lc),
            ivar: String::new(),
            custom_rhs: None,
            include_vars: Vec::new(),
            omit_vars: Vec::new(),
            noimputed: false,
            ascontinuous: false,
            eq_if: None,
            cond_if: None,
            opts: ImputeOpts::default(),
        };

        let opt_tokens = split_option_tokens(options);
        for opt in &opt_tokens {
            if opt.eq_ignore_ascii_case("noupdate") || opt.eq_ignore_ascii_case("noup") {
                noupdate = true;
            }
        }
        self.maybe_auto_update(noupdate, quiet)?;
        let base_ds = self.extract_mi_m0_dataset()?;

        for opt in opt_tokens {
            if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                add_m = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("mi impute invalid add(): {inner}")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["burnin", "burn"]) {
                burnin = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("mi impute invalid burnin(): {inner}")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["burnbetween", "burnb"]) {
                burnbetween = inner.trim().parse::<usize>().map_err(|_| {
                    rc_err(198, format!("mi impute invalid burnbetween(): {inner}"))
                })?;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let (by_main, by_o) = split_comma(&inner);
                by_vars = split_names(by_main);
                for bo in split_option_tokens(by_o) {
                    if bo.eq_ignore_ascii_case("missing") || bo.eq_ignore_ascii_case("miss") {
                        by_missing = true;
                    } else if bo.eq_ignore_ascii_case("noreport") {
                        _by_noreport = true;
                    } else if bo.eq_ignore_ascii_case("nolegend") {
                        _by_nolegend = true;
                    } else if bo.eq_ignore_ascii_case("nostop") {
                        _by_nostop = true;
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| rc_err(198, format!("mi impute invalid rseed(): {inner}")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["prior"]) {
                let (pm, po) = split_comma(&inner);
                let pl = pm.trim().to_ascii_lowercase();
                if pl.starts_with("jeff") {
                    prior = MvnPrior::Jeffreys;
                    prior_name = "jeffreys".to_string();
                } else if pl.starts_with("ridge") {
                    let mut df = 0.5_f64;
                    for ro in split_option_tokens(po) {
                        if let Some(d_s) = parse_paren_option(&ro, &["df"]) {
                            df = d_s
                                .trim()
                                .parse::<f64>()
                                .map_err(|_| rc_err(198, format!("invalid df(): {d_s}")))?;
                        }
                    }
                    prior = MvnPrior::Ridge(df);
                    prior_name = "ridge".to_string();
                    ridge_df = Some(df);
                } else {
                    prior = MvnPrior::Uniform;
                    prior_name = "uniform".to_string();
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["initmcmc", "init"]) {
                let (im, io) = split_comma(&inner);
                if im.trim().eq_ignore_ascii_case("cc") {
                    initmcmc_cc = true;
                }
                for subo in split_option_tokens(io) {
                    if let Some(it_s) = parse_paren_option(&subo, &["iterate", "iter"]) {
                        em_max_iter = it_s.trim().parse::<usize>().unwrap_or(100);
                    } else if let Some(tol_s) = parse_paren_option(&subo, &["tolerance", "tol"]) {
                        em_tol = tol_s.trim().parse::<f64>().unwrap_or(1e-5);
                    } else if let Some(in_s) = parse_paren_option(&subo, &["init"]) {
                        if in_s.trim().eq_ignore_ascii_case("cc") {
                            em_init = MvnInit::Cc;
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["emonly"]) {
                emonly = true;
                for subo in split_option_tokens(&inner) {
                    if let Some(it_s) = parse_paren_option(&subo, &["iterate", "iter"]) {
                        em_max_iter = it_s.trim().parse::<usize>().unwrap_or(100);
                    } else if let Some(tol_s) = parse_paren_option(&subo, &["tolerance", "tol"]) {
                        em_tol = tol_s.trim().parse::<f64>().unwrap_or(1e-5);
                    } else if let Some(in_s) = parse_paren_option(&subo, &["init"]) {
                        if in_s.trim().eq_ignore_ascii_case("cc") {
                            em_init = MvnInit::Cc;
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["saveptrace"]) {
                let (fn_part, fo) = split_comma(&inner);
                let rep = split_option_tokens(fo)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                saveptrace = Some((fn_part.trim().trim_matches('"').to_string(), rep));
            } else if let Some(inner) = parse_paren_option(&opt, &["savewlf"]) {
                let (fn_part, fo) = split_comma(&inner);
                let rep = split_option_tokens(fo)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                savewlf = Some((fn_part.trim().trim_matches('"').to_string(), rep));
            } else if let Some(inner) = parse_paren_option(&opt, &["savetrace"]) {
                let (fn_part, fo) = split_comma(&inner);
                let fopts = split_option_tokens(fo);
                let rep = fopts.iter().any(|o| o.eq_ignore_ascii_case("replace"));
                let dbl = fopts.iter().any(|o| o.eq_ignore_ascii_case("double"));
                let det = fopts.iter().any(|o| o.eq_ignore_ascii_case("detail"));
                savetrace = Some((fn_part.trim().trim_matches('"').to_string(), rep, dbl, det));
            } else if let Some(inner) =
                parse_paren_option(&opt, &["wlfwgt", "showevery", "showiter"])
            {
                let _ = inner;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("double") {
                use_double = true;
                base_opts.double = true;
            } else if opt.eq_ignore_ascii_case("dots") {
                dots = true;
            } else if opt.eq_ignore_ascii_case("noisily") {
                _noisily = true;
            } else if opt.eq_ignore_ascii_case("nolegend") {
                nolegend = true;
            } else if opt.eq_ignore_ascii_case("nolog") {
                _nolog = true;
            } else if opt.eq_ignore_ascii_case("force") {
                base_opts.force = true;
            } else if opt.eq_ignore_ascii_case("noupdate") || opt.eq_ignore_ascii_case("noup") {
                // handled before extracting base_ds
            } else if opt.eq_ignore_ascii_case("dryrun") {
                dryrun = true;
            } else if opt.eq_ignore_ascii_case("report") {
                report = true;
            } else if opt.eq_ignore_ascii_case("verbose") {
                // accepted
            } else if opt.eq_ignore_ascii_case("custom") {
                custom = true;
            } else if opt.eq_ignore_ascii_case("nomonotone") {
                nomonotone = true;
            } else if opt.eq_ignore_ascii_case("nomonotonechk") {
                nomonotonechk = true;
            } else if opt.eq_ignore_ascii_case("orderasis") {
                orderasis = true;
            } else if opt.eq_ignore_ascii_case("chainonly") {
                chainonly = true;
            } else if opt.eq_ignore_ascii_case("chaindots") {
                _chaindots = true;
            } else if opt.eq_ignore_ascii_case("emonly") {
                emonly = true;
            } else if opt.eq_ignore_ascii_case("mcmconly") {
                mcmconly = true;
            } else if opt.eq_ignore_ascii_case("emlog") || opt.eq_ignore_ascii_case("emoutput") {
                // accepted
            } else if parse_paren_option(
                &opt,
                &[
                    "knn",
                    "ll",
                    "ul",
                    "offset",
                    "off",
                    "exposure",
                    "exp",
                    "dispersion",
                    "disp",
                    "baseoutcome",
                    "base",
                    "conditional",
                    "cond",
                    "include",
                    "omit",
                ],
            )
            .is_some()
                || opt.eq_ignore_ascii_case("noconstant")
                || opt.eq_ignore_ascii_case("nocons")
                || opt.eq_ignore_ascii_case("bootstrap")
                || opt.eq_ignore_ascii_case("boot")
                || opt.eq_ignore_ascii_case("augment")
                || opt.eq_ignore_ascii_case("aug")
                || opt.eq_ignore_ascii_case("noimputed")
                || opt.eq_ignore_ascii_case("ascontinuous")
            {
                parse_uv_spec_options(&base_ds, &opt, &mut base_opts, &mut eq_global)?;
            } else {
                // ignore unknown options? No, report cleanly only for non-empty
                if !opt.trim().is_empty() {
                    return Err(rc_err(
                        198,
                        format!("mi impute option is not implemented: {opt}"),
                    ));
                }
            }
        }

        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }

        if savetrace.is_some() && !by_vars.is_empty() {
            return Err(rc_err(198, "savetrace() may not be combined with by()"));
        }
        if !by_vars.is_empty() && (saveptrace.is_some() || savewlf.is_some()) {
            return Err(rc_err(
                198,
                "saveptrace() and savewlf() may not be combined with by()",
            ));
        }

        // File overwrite guards (rc = 602) before running expensive imputation loops.
        if let Some((ref tname, rep, _, _)) = savetrace {
            let tpath = self.resolve_path(tname)?;
            let tpath = if tpath.extension().is_none() {
                tpath.with_extension("dta")
            } else {
                tpath
            };
            if tpath.exists() && !rep {
                return Err(rc_err(
                    602,
                    format!("file {} already exists", tpath.display()),
                ));
            }
        }
        if let Some((ref pt_name, rep)) = saveptrace {
            let pt_path = resolve_ptrace_path(&self.cwd, pt_name);
            if pt_path.exists() && !rep {
                return Err(rc_err(
                    602,
                    format!("file {} already exists", pt_path.display()),
                ));
            }
        }
        if let Some((ref wlf_name, rep)) = savewlf {
            let wpath = self.resolve_path(wlf_name)?;
            let wpath = if wpath.extension().is_none() {
                wpath.with_extension("dta")
            } else {
                wpath
            };
            if wpath.exists() && !rep {
                return Err(rc_err(
                    602,
                    format!("file {} already exists", wpath.display()),
                ));
            }
        }

        let existing_m = self.detect_mi_m_count();
        let no_new_imp = dryrun || emonly || mcmconly || chainonly;
        let (target_m_indices, m_add, m_update): (Vec<usize>, usize, usize) = if no_new_imp {
            (Vec::new(), 0, 0)
        } else if replace {
            if existing_m == 0 && add_m == 0 {
                return Err(rc_err(198, "mi impute requires add(#) when M = 0"));
            }
            if add_m > 0 {
                let start = existing_m + 1;
                let idx: Vec<usize> = (1..=existing_m).chain(start..start + add_m).collect();
                (idx, add_m, existing_m)
            } else {
                ((1..=existing_m).collect(), 0, existing_m)
            }
        } else if add_m > 0 {
            let start = existing_m + 1;
            ((start..start + add_m).collect(), add_m, 0)
        } else {
            return Err(rc_err(
                198,
                if existing_m == 0 {
                    "add() required when no imputations exist"
                } else {
                    "add() or replace required"
                },
            ));
        };
        let n_draws = target_m_indices.len();

        let n_base = base_ds.row_count();
        let global_mask = build_row_mask(self, &base_ds, global_if.as_deref(), global_in)?;

        // Build by() subgroups
        let (subgroups, by_labels): (Vec<Vec<usize>>, Option<Vec<String>>) = if by_vars.is_empty() {
            (
                vec![(0..n_base).filter(|&r| global_mask[r]).collect()],
                None,
            )
        } else {
            let by_cols: Vec<usize> = by_vars
                .iter()
                .map(|v| base_ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let mut gmap: std::collections::BTreeMap<String, (String, Vec<usize>)> =
                std::collections::BTreeMap::new();
            for r in 0..n_base {
                if !global_mask[r] {
                    continue;
                }
                if !by_missing && by_cols.iter().any(|&c| base_ds.rows[r][c].is_missing()) {
                    continue;
                }
                let key = by_cols
                    .iter()
                    .map(|&c| format!("{}", base_ds.rows[r][c].as_number().unwrap_or(f64::NAN)))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                let label = by_vars
                    .iter()
                    .zip(&by_cols)
                    .map(|(vn, &c)| match &base_ds.rows[r][c] {
                        Cell::Number(v) => format!("{vn} = {v}"),
                        Cell::String(s) => format!("{vn} = {s}"),
                        _ => format!("{vn} = ."),
                    })
                    .collect::<Vec<_>>()
                    .join(" ");
                gmap.entry(key)
                    .or_insert_with(|| (label, Vec::new()))
                    .1
                    .push(r);
            }
            let mut labels = Vec::new();
            let mut groups = Vec::new();
            for (_, (lbl, rows)) in gmap {
                labels.push(lbl);
                groups.push(rows);
            }
            (groups, Some(labels))
        };
        let n_groups = subgroups.len().max(1);

        let rng = MiRng::new(&self.rng_state);
        let mut per_m_vals: Vec<HashMap<String, Vec<Cell>>> =
            (0..n_draws).map(|_| HashMap::new()).collect();
        let mut imputed_var_list: Vec<String> = Vec::new();
        let mut passive_var_list: Vec<String> = Vec::new();
        let mut intreg_bounds: Option<(String, String, usize, usize)> = None;
        let mut stats_rows: Vec<(usize, usize, usize, usize)> = Vec::new();
        let mut cond_legend_lines: Vec<String> = Vec::new();
        let mut extra_r_scalars: Vec<(String, f64)> = Vec::new();
        let mut extra_r_macros: Vec<(String, String)> = Vec::new();
        let mut extra_r_mats: Vec<(String, StataMatrix)> = Vec::new();
        let mut header_extra_lines: Vec<String> = Vec::new();
        let mut uv_methods_used: Vec<String> = Vec::new();

        let make_sub_ds_and_mask = |rows_idx: &[usize]| -> (Dataset, Vec<bool>) {
            let mut sub = base_ds.clone();
            sub.rows = rows_idx.iter().map(|&r| base_ds.rows[r].clone()).collect();
            let m = vec![true; sub.row_count()];
            (sub, m)
        };

        // Helper for conditional(if ...) constant filling with constancy validation
        let compute_cond_mask_and_const = |ds: &Dataset,
                                           ivar_col: usize,
                                           cond_expr: &str,
                                           active_mask: &[bool]|
         -> Result<(Vec<bool>, Option<Cell>), String> {
            let mut cmask = vec![false; ds.row_count()];
            let mut out_val: Option<Cell> = None;
            for r in 0..ds.row_count() {
                if !active_mask.get(r).copied().unwrap_or(false) {
                    continue;
                }
                let v = self.eval_expr_for_row(ds, r, cond_expr)?;
                let inside = v.as_number().is_some_and(|x| x != 0.0);
                cmask[r] = inside;
                if !inside && !ds.rows[r][ivar_col].is_missing() {
                    if let Some(ref prev) = out_val {
                        if !super::state::cells_equal(prev, &ds.rows[r][ivar_col]) {
                            return Err(rc_err(
                                459,
                                format!(
                                    "conditional(): {} varies outside conditioning sample",
                                    ds.variables[ivar_col].name
                                ),
                            ));
                        }
                    } else {
                        out_val = Some(ds.rows[r][ivar_col].clone());
                    }
                }
            }
            Ok((cmask, out_val))
        };

        let canon_method = canonical_uv_method(&method_lc);

        match canon_method.as_str() {
            "regress" | "pmm" | "logit" | "ologit" | "mlogit" | "poisson" | "nbreg"
            | "truncreg" => {
                if base_opts.offset_col.is_some()
                    && matches!(canon_method.as_str(), "regress" | "pmm" | "mlogit")
                {
                    return Err(rc_err(
                        198,
                        format!("offset()/exposure() not allowed with mi impute {canon_method}"),
                    ));
                }
                let cleaned = main_clean.replace('=', " ");
                let toks = split_names(&cleaned);
                if toks.is_empty() {
                    return Err(rc_err(
                        198,
                        format!("mi impute {canon_method} requires an imputation variable"),
                    ));
                }
                let ivar = toks[0].clone();
                let rhs: Vec<String> = toks[1..].to_vec();
                if !self.mi.imputed_vars.contains(&ivar) {
                    return Err(rc_err(
                        198,
                        format!("variable {ivar} must be registered as imputed"),
                    ));
                }
                imputed_var_list.push(ivar.clone());
                let ivar_col = base_ds.column_index(&ivar)?;
                let mut combined: Vec<Vec<Cell>> = (0..n_draws)
                    .map(|_| {
                        (0..n_base)
                            .map(|r| base_ds.rows[r][ivar_col].clone())
                            .collect()
                    })
                    .collect();

                let mut pp_any = false;
                let mut total_trunc = 0usize;
                let mut total_ltrunc = 0usize;
                let mut total_rtrunc = 0usize;

                for grp in &subgroups {
                    let (sub_ds, mut sub_mask) = make_sub_ds_and_mask(grp);
                    let mut cond_const: Option<Cell> = None;
                    if let Some(ref cexpr) = eq_global.cond_if {
                        let all_active = vec![true; sub_ds.row_count()];
                        let (cm, cv) =
                            compute_cond_mask_and_const(&sub_ds, ivar_col, cexpr, &all_active)?;
                        sub_mask = cm;
                        cond_const = cv;
                        if cond_legend_lines.is_empty() {
                            if let Some(Cell::Number(x)) = cond_const {
                                cond_legend_lines.push(format!(
                                    "  {ivar}: incomplete out-of-sample obs replaced with value {x}"
                                ));
                            }
                        }
                    }

                    let mut n_comp = 0usize;
                    let mut n_inc = 0usize;
                    for r in 0..sub_ds.row_count() {
                        if is_soft_missing(&sub_ds.rows[r][ivar_col]) {
                            n_inc += 1;
                        } else if !sub_ds.rows[r][ivar_col].is_missing() {
                            n_comp += 1;
                        }
                    }
                    let mut n_imp_min = if n_draws == 0 { 0 } else { usize::MAX };

                    if n_draws > 0 {
                        let draws = match canon_method.as_str() {
                            "pmm" => impute_pmm_ext(
                                &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                            )?,
                            "logit" => {
                                let (d, pp) = impute_logit_ext(
                                    &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                                )?;
                                pp_any |= pp;
                                d
                            }
                            "ologit" => {
                                let (d, pp) = impute_ologit_ext(
                                    &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                                )?;
                                pp_any |= pp;
                                d
                            }
                            "mlogit" => {
                                let (d, pp) = impute_mlogit_ext(
                                    &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                                )?;
                                pp_any |= pp;
                                d
                            }
                            "poisson" => impute_poisson_ext(
                                &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                            )?,
                            "nbreg" => impute_nbreg_ext(
                                &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                            )?,
                            "truncreg" => {
                                let (d, nt, nl, nr) = impute_truncreg_ext(
                                    &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                                )?;
                                total_trunc += nt;
                                total_ltrunc += nl;
                                total_rtrunc += nr;
                                d
                            }
                            _ => impute_regress_ext(
                                &sub_ds, &ivar, &rhs, n_draws, &sub_mask, &base_opts, &rng,
                            )?,
                        };
                        for (m_idx, col) in draws.into_iter().enumerate() {
                            let mut imp_cnt = 0usize;
                            for (sub_r, &orig_r) in grp.iter().enumerate() {
                                let mut cell = col[sub_r].clone();
                                if is_soft_missing(&cell) && !sub_mask[sub_r] {
                                    if let Some(ref cv) = cond_const {
                                        cell = cv.clone();
                                    }
                                }
                                if is_soft_missing(&sub_ds.rows[sub_r][ivar_col])
                                    && !is_soft_missing(&cell)
                                {
                                    imp_cnt += 1;
                                }
                                combined[m_idx][orig_r] = cell;
                            }
                            n_imp_min = n_imp_min.min(imp_cnt);
                        }
                    }
                    if n_imp_min == usize::MAX {
                        n_imp_min = 0;
                    }
                    stats_rows.push((n_comp, n_inc, n_imp_min, n_comp + n_inc));
                }
                for (m_idx, col) in combined.into_iter().enumerate() {
                    per_m_vals[m_idx].insert(ivar.clone(), col);
                }

                // Method-specific stored results & headers
                match canon_method.as_str() {
                    "pmm" => {
                        let k = base_opts.knn.max(1);
                        extra_r_scalars.push(("knn".to_string(), k as f64));
                        header_extra_lines.push(format!("Nearest neighbors = {k}"));
                    }
                    "logit" | "ologit" | "mlogit" => {
                        extra_r_scalars.push(("pp".to_string(), if pp_any { 1.0 } else { 0.0 }));
                    }
                    "nbreg" => {
                        header_extra_lines.push(format!(
                            "Dispersion: {}",
                            if base_opts.dispersion_const {
                                "constant"
                            } else {
                                "mean"
                            }
                        ));
                    }
                    "truncreg" => {
                        extra_r_scalars.push(("N_trunc".to_string(), total_trunc as f64));
                        extra_r_scalars.push(("N_ltrunc".to_string(), total_ltrunc as f64));
                        extra_r_scalars.push(("N_rtrunc".to_string(), total_rtrunc as f64));
                        if let Some(l) = base_opts.ll_const {
                            extra_r_scalars.push(("ll".to_string(), l));
                        }
                        if let Some(u) = base_opts.ul_const {
                            extra_r_scalars.push(("ul".to_string(), u));
                        }
                        let ll_lbl = base_opts
                            .ll_col
                            .map(|c| base_ds.variables[c].name.clone())
                            .or_else(|| base_opts.ll_const.map(|v| format!("{v}")))
                            .unwrap_or_else(|| "-inf".to_string());
                        let ul_lbl = base_opts
                            .ul_col
                            .map(|c| base_ds.variables[c].name.clone())
                            .or_else(|| base_opts.ul_const.map(|v| format!("{v}")))
                            .unwrap_or_else(|| "+inf".to_string());
                        header_extra_lines.push(format!(
                            "Limit: lower = {ll_lbl:>10}  Number truncated = {total_trunc}"
                        ));
                        header_extra_lines.push(format!(
                            "       upper = {ul_lbl:>10}              left = {total_ltrunc}"
                        ));
                        header_extra_lines.push(format!(
                            "                                         right = {total_rtrunc}"
                        ));
                    }
                    _ => {}
                }
            }
            "intreg" => {
                let (Some(ll_col), Some(ul_col)) = (base_opts.ll_col, base_opts.ul_col) else {
                    return Err(rc_err(198, "mi impute intreg requires ll() and ul()"));
                };
                let ll_name = base_ds.variables[ll_col].name.clone();
                let ul_name = base_ds.variables[ul_col].name.clone();
                let toks = split_names(&main_clean);
                if toks.is_empty() {
                    return Err(rc_err(198, "mi impute intreg requires newivar"));
                }
                let newivar = toks[0].clone();
                let rhs = toks[1..].to_vec();
                imputed_var_list.push(newivar.clone());
                passive_var_list.push(ll_name.clone());
                passive_var_list.push(ul_name.clone());
                intreg_bounds = Some((ll_name.clone(), ul_name.clone(), ll_col, ul_col));

                let intreg_m0 = build_intreg_m0_col(&base_ds, ll_col, ul_col);
                let mut combined: Vec<Vec<Cell>> =
                    (0..n_draws).map(|_| intreg_m0.clone()).collect();
                let (mut t_miss, mut t_cens, mut t_lc, mut t_rc, mut t_ic) = (0, 0, 0, 0, 0);

                for grp in &subgroups {
                    let (sub_ds, sub_mask) = make_sub_ds_and_mask(grp);
                    let (draws, nm, nc, nlc, nrc, nic) = impute_intreg_ext(
                        &sub_ds, &newivar, ll_col, ul_col, &rhs, n_draws, &sub_mask, &base_opts,
                        &rng,
                    )?;
                    t_miss += nm;
                    t_cens += nc;
                    t_lc += nlc;
                    t_rc += nrc;
                    t_ic += nic;
                    let n_inc = nm + nc;
                    let n_comp = (0..sub_ds.row_count())
                        .filter(|&r| {
                            if !sub_mask[r] {
                                return false;
                            }
                            let l = &sub_ds.rows[r][ll_col];
                            let u = &sub_ds.rows[r][ul_col];
                            if matches!(l, Cell::ExtendedMissing(_))
                                || matches!(u, Cell::ExtendedMissing(_))
                            {
                                return false;
                            }
                            matches!((l.as_number(), u.as_number()), (Some(lv), Some(uv)) if (lv - uv).abs() <= 1e-12)
                        })
                        .count();
                    let n_imp = if draws.is_empty() {
                        0
                    } else {
                        draws
                            .iter()
                            .map(|col| {
                                (0..sub_ds.row_count())
                                    .filter(|&r| {
                                        if !sub_mask[r] {
                                            return false;
                                        }
                                        let l = &sub_ds.rows[r][ll_col];
                                        let u = &sub_ds.rows[r][ul_col];
                                        if matches!(l, Cell::ExtendedMissing(_))
                                            || matches!(u, Cell::ExtendedMissing(_))
                                        {
                                            return false;
                                        }
                                        let is_inc = match (l.as_number(), u.as_number()) {
                                            (Some(lv), Some(uv)) => (lv - uv).abs() > 1e-12,
                                            _ => true,
                                        };
                                        is_inc && col[r].as_number().is_some()
                                    })
                                    .count()
                            })
                            .min()
                            .unwrap_or(0)
                    };
                    for (m_idx, col) in draws.into_iter().enumerate() {
                        for (sub_r, &orig_r) in grp.iter().enumerate() {
                            combined[m_idx][orig_r] = col[sub_r].clone();
                        }
                    }
                    stats_rows.push((n_comp, n_inc, n_imp, n_comp + n_inc));
                }
                for (m_idx, col) in combined.into_iter().enumerate() {
                    per_m_vals[m_idx].insert(newivar.clone(), col);
                }
                extra_r_scalars.push(("N_miss".to_string(), t_miss as f64));
                extra_r_scalars.push(("N_cens".to_string(), t_cens as f64));
                extra_r_scalars.push(("N_lcens".to_string(), t_lc as f64));
                extra_r_scalars.push(("N_rcens".to_string(), t_rc as f64));
                extra_r_scalars.push(("N_intcens".to_string(), t_ic as f64));
                extra_r_macros.push(("llname".to_string(), ll_name.clone()));
                extra_r_macros.push(("ulname".to_string(), ul_name.clone()));
                header_extra_lines.push(format!(
                    "Limit: lower = {ll_name:>10}  Number missing  = {t_miss}"
                ));
                header_extra_lines.push(format!(
                    "       upper = {ul_name:>10}  Number censored = {t_cens}"
                ));
                header_extra_lines.push(format!(
                    "                                 interval = {t_ic}"
                ));
                header_extra_lines.push(format!(
                    "                                     left = {t_lc}"
                ));
                header_extra_lines.push(format!(
                    "                                    right = {t_rc}"
                ));
            }
            "mvn" => {
                let (lhs_str, rhs_str) = if let Some(eq_pos) = find_top_level_assign_eq(&main_clean)
                {
                    (&main_clean[..eq_pos], main_clean[eq_pos + 1..].trim())
                } else {
                    (main_clean.as_str(), "")
                };
                let ivars = expand_varlist_simple(&base_ds, &split_names(lhs_str));
                if ivars.is_empty() {
                    return Err(rc_err(
                        198,
                        "mi impute mvn requires at least one imputation variable",
                    ));
                }
                for v in &ivars {
                    if !self.mi.imputed_vars.contains(v) {
                        return Err(rc_err(
                            198,
                            format!("variable {v} must be registered as imputed"),
                        ));
                    }
                }
                let rhs = split_names(rhs_str);
                for v in &ivars {
                    imputed_var_list.push(v.clone());
                }
                let ivar_cols: Vec<usize> = ivars
                    .iter()
                    .map(|v| base_ds.column_index(v))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut combined: Vec<Vec<Vec<Cell>>> = (0..n_draws)
                    .map(|_| {
                        ivar_cols
                            .iter()
                            .map(|&c| (0..n_base).map(|r| base_ds.rows[r][c].clone()).collect())
                            .collect()
                    })
                    .collect();

                let mut last_em = None;
                let mut all_ptrace = Vec::new();
                let mut all_wlf = Vec::new();
                let mut x_names_out = Vec::new();

                for grp in &subgroups {
                    let (sub_ds, _) = make_sub_ds_and_mask(grp);
                    let eff_init = if initmcmc_cc { MvnInit::Cc } else { em_init };
                    let eff_iter = if initmcmc_cc { 0 } else { em_max_iter };
                    let em = mvn_em(
                        &sub_ds,
                        &ivars,
                        &rhs,
                        base_opts.noconstant,
                        prior,
                        eff_init,
                        eff_iter,
                        em_tol,
                    )?;
                    x_names_out = em.x_names.clone();
                    if !initmcmc_cc && !quiet && !_nolog {
                        println!("Performing EM optimization:");
                        let omitted = em.n_em.saturating_sub(em.n_e_em);
                        if omitted > 0 {
                            println!(
                                "note: {omitted} observations omitted from EM estimation because of all imputation"
                            );
                            println!("      variables missing.");
                        }
                        if matches!(prior, MvnPrior::Uniform) {
                            println!(
                                "  observed log likelihood = {:11.5} at iteration {}",
                                em.llobs_em, em.niter_em
                            );
                        } else {
                            println!(
                                "  observed log posterior = {:11.5} at iteration {}",
                                em.lpobs_em, em.niter_em
                            );
                        }
                        if !em.converged_em {
                            println!("  (EM did not converge)");
                        }
                    }

                    if !emonly {
                        if !quiet && !_nolog {
                            println!("Performing MCMC data augmentation ...");
                        }
                        let da_m = if mcmconly { 0 } else { n_draws };
                        let (init_b, init_s) = if initmcmc_cc {
                            (&em.beta0_em, &em.sigma0_em)
                        } else {
                            (&em.beta_em, &em.sigma_em)
                        };
                        let (draws, pt, wlfs) = impute_mvn_da(
                            &sub_ds,
                            &ivars,
                            &rhs,
                            base_opts.noconstant,
                            da_m,
                            burnin,
                            burnbetween,
                            prior,
                            init_b,
                            init_s,
                            Some(&em.ac_mse),
                            if savewlf.is_some() {
                                Some(&em.wlf_wgt)
                            } else {
                                None
                            },
                            base_opts.force,
                            &rng,
                        )?;
                        all_ptrace = pt;
                        all_wlf = wlfs;
                        for (m_idx, m_cols) in draws.into_iter().enumerate() {
                            for (v_idx, col) in m_cols.into_iter().enumerate() {
                                for (sub_r, &orig_r) in grp.iter().enumerate() {
                                    combined[m_idx][v_idx][orig_r] = col[sub_r].clone();
                                }
                            }
                        }
                    }

                    for (v_idx, &ic) in ivar_cols.iter().enumerate() {
                        let n_inc = (0..sub_ds.row_count())
                            .filter(|&r| is_soft_missing(&sub_ds.rows[r][ic]))
                            .count();
                        let n_comp = (0..sub_ds.row_count())
                            .filter(|&r| !sub_ds.rows[r][ic].is_missing())
                            .count();
                        let n_imp = if emonly || mcmconly || n_draws == 0 {
                            0
                        } else {
                            let mut min_imp = usize::MAX;
                            for m_idx in 0..n_draws {
                                let cnt = grp
                                    .iter()
                                    .filter(|&&orig_r| {
                                        is_soft_missing(&base_ds.rows[orig_r][ic])
                                            && !is_soft_missing(&combined[m_idx][v_idx][orig_r])
                                    })
                                    .count();
                                min_imp = min_imp.min(cnt);
                            }
                            if min_imp == usize::MAX {
                                0
                            } else {
                                min_imp
                            }
                        };
                        stats_rows.push((n_comp, n_inc, n_imp, n_comp + n_inc));
                    }
                    last_em = Some(em);
                }

                if let Some(em) = last_em {
                    extra_r_scalars.push(("burnin".to_string(), burnin as f64));
                    extra_r_scalars.push(("burnbetween".to_string(), burnbetween as f64));
                    extra_r_scalars.push(("N_em".to_string(), em.n_em as f64));
                    extra_r_scalars.push(("N_e_em".to_string(), em.n_e_em as f64));
                    extra_r_scalars.push(("N_mis_em".to_string(), em.n_mis_em as f64));
                    extra_r_scalars.push(("N_S_em".to_string(), em.n_s_em as f64));
                    extra_r_scalars.push(("niter_em".to_string(), em.niter_em as f64));
                    if matches!(prior, MvnPrior::Uniform) {
                        extra_r_scalars.push(("llobs_em".to_string(), em.llobs_em));
                    } else {
                        extra_r_scalars.push(("lpobs_em".to_string(), em.lpobs_em));
                    }
                    extra_r_scalars.push((
                        "converged_em".to_string(),
                        if em.converged_em { 1.0 } else { 0.0 },
                    ));
                    extra_r_scalars.push(("emonly".to_string(), if emonly { 1.0 } else { 0.0 }));
                    extra_r_scalars
                        .push(("mcmconly".to_string(), if mcmconly { 1.0 } else { 0.0 }));
                    if let Some(df) = ridge_df {
                        extra_r_scalars.push(("df_prior".to_string(), df));
                    }
                    extra_r_macros.push(("prior".to_string(), prior_name.clone()));
                    extra_r_macros.push((
                        "init_mcmc".to_string(),
                        if initmcmc_cc { "cc" } else { "em" }.to_string(),
                    ));
                    extra_r_macros.push((
                        "init_em".to_string(),
                        if em_init == MvnInit::Cc || initmcmc_cc {
                            "cc"
                        } else {
                            "ac"
                        }
                        .to_string(),
                    ));
                    extra_r_macros.push(("ivarsorder".to_string(), ivars.join(" ")));
                    extra_r_mats.push((
                        "Beta_em".to_string(),
                        mat_from_2d(&em.beta_em, &em.x_names, &ivars),
                    ));
                    extra_r_mats.push((
                        "Sigma_em".to_string(),
                        mat_from_2d(&em.sigma_em, &ivars, &ivars),
                    ));
                    extra_r_mats.push((
                        "Beta0_em".to_string(),
                        mat_from_2d(&em.beta0_em, &em.x_names, &ivars),
                    ));
                    extra_r_mats.push((
                        "Sigma0_em".to_string(),
                        mat_from_2d(&em.sigma0_em, &ivars, &ivars),
                    ));
                    extra_r_mats.push((
                        "Beta0".to_string(),
                        mat_from_2d(&em.beta_em, &em.x_names, &ivars),
                    ));
                    extra_r_mats.push((
                        "Sigma0".to_string(),
                        mat_from_2d(&em.sigma_em, &ivars, &ivars),
                    ));
                    let npat_m = mat_from_2d(
                        &[vec![em.n_pat[0], em.n_pat[1], em.n_pat[2]]],
                        &["r1".to_string()],
                        &["min".to_string(), "avg".to_string(), "max".to_string()],
                    );
                    extra_r_mats.push(("N_pat".to_string(), npat_m));
                    let wlf_cols: Vec<String> = (0..em.wlf_wgt.len())
                        .map(|i| format!("c{}", i + 1))
                        .collect();
                    extra_r_mats.push((
                        "wlf_wgt".to_string(),
                        mat_from_2d(std::slice::from_ref(&em.wlf_wgt), &["r1".to_string()], &wlf_cols),
                    ));
                }

                if let Some((ref pt_name, _)) = saveptrace {
                    let pt_path = resolve_ptrace_path(&self.cwd, pt_name);
                    write_stptrace_file(
                        &pt_path,
                        current_tc_seconds(),
                        &ivars,
                        &x_names_out,
                        &all_ptrace,
                    )?;
                }
                if let Some((ref wlf_name, _)) = savewlf {
                    let mut wds = Dataset::empty();
                    wds.rows = vec![Vec::new(); all_wlf.len()];
                    let it_v: Vec<Cell> = all_wlf
                        .iter()
                        .map(|&(_, it, _)| Cell::Number(it as f64))
                        .collect();
                    let m_v: Vec<Cell> = all_wlf
                        .iter()
                        .map(|&(mv, _, _)| Cell::Number(mv as f64))
                        .collect();
                    let w_v: Vec<Cell> = all_wlf.iter().map(|&(_, _, w)| Cell::Number(w)).collect();
                    wds.add_variable("iter".to_string(), VariableType::Long, it_v)?;
                    wds.add_variable("m".to_string(), VariableType::Long, m_v)?;
                    wds.add_variable("wlf".to_string(), VariableType::Double, w_v)?;
                    let wpath = self.resolve_path(wlf_name)?;
                    let wpath = if wpath.extension().is_none() {
                        wpath.with_extension("dta")
                    } else {
                        wpath
                    };
                    wds.to_dta(&wpath)?;
                }

                if !emonly && !mcmconly {
                    for (m_idx, m_cols) in combined.into_iter().enumerate() {
                        for (v_idx, col) in m_cols.into_iter().enumerate() {
                            per_m_vals[m_idx].insert(ivars[v_idx].clone(), col);
                        }
                    }
                    let total_mcmc_iters =
                        burnin + n_draws.saturating_sub(1) * burnbetween.max(1);
                    header_extra_lines.push(format!(
                        "Prior: {:<12}  Iterations = {}",
                        if let Some(df) = ridge_df {
                            format!("ridge, df={df}")
                        } else {
                            prior_name.clone()
                        },
                        total_mcmc_iters
                    ));
                    header_extra_lines.push(format!("                        burn-in = {burnin}"));
                    header_extra_lines
                        .push(format!("                        between = {burnbetween}"));
                } else if !quiet {
                    println!("Note: No imputation performed.");
                }
            }
            "monotone" | "chained" => {
                let (lhs_spec, common_rhs_str) =
                    if let Some(eq_pos) = find_top_level_assign_eq(&main_clean) {
                        (&main_clean[..eq_pos], main_clean[eq_pos + 1..].trim())
                    } else {
                        (main_clean.as_str(), "")
                    };
                let common_rhs = expand_varlist_simple(&base_ds, &split_names(common_rhs_str));
                let tokens = tokenize_eq_side(lhs_spec);

                let mut specs: Vec<EqSpec> = Vec::new();
                if custom {
                    for (is_paren, body) in tokens {
                        if !is_paren {
                            continue;
                        }
                        let (m_part, m_opts) = split_comma(&body);
                        let (m_main, eq_if, _) = strip_trailing_if_in(m_part);
                        let (m_word, after_m) = split_word(&m_main);
                        let after_m_clean = after_m.replace('=', " ");
                        let eq_toks = split_names(after_m_clean.trim());
                        if eq_toks.is_empty() {
                            continue;
                        }
                        let ivar = eq_toks[0].clone();
                        let rhs_raw = eq_toks[1..].to_vec();
                        let mut opts = base_opts.clone();
                        let mut eq = EqSpec {
                            method: canonical_uv_method(m_word),
                            ivar: ivar.clone(),
                            custom_rhs: Some(rhs_raw),
                            include_vars: Vec::new(),
                            omit_vars: Vec::new(),
                            noimputed: eq_global.noimputed,
                            ascontinuous: false,
                            eq_if,
                            cond_if: None,
                            opts: ImputeOpts::default(),
                        };
                        parse_uv_spec_options(&base_ds, m_opts, &mut opts, &mut eq)?;
                        eq.opts = opts;
                        specs.push(eq);
                    }
                } else {
                    let mut cur_opts = base_opts.clone();
                    let mut cur_eq_tpl = eq_global.clone();
                    for (is_paren, body) in tokens {
                        if is_paren {
                            let (m_part, m_opts) = split_comma(&body);
                            let (m_main, eq_if, _) = strip_trailing_if_in(m_part);
                            let cur_method = canonical_uv_method(&m_main);
                            cur_opts = base_opts.clone();
                            cur_eq_tpl = eq_global.clone();
                            cur_eq_tpl.method = cur_method;
                            cur_eq_tpl.eq_if = eq_if;
                            parse_uv_spec_options(
                                &base_ds,
                                m_opts,
                                &mut cur_opts,
                                &mut cur_eq_tpl,
                            )?;
                        } else {
                            for vname in expand_varlist_simple(&base_ds, &[body]) {
                                let mut eq = cur_eq_tpl.clone();
                                eq.ivar = vname;
                                eq.opts = cur_opts.clone();
                                specs.push(eq);
                            }
                        }
                    }
                }

                if specs.is_empty() {
                    return Err(rc_err(
                        198,
                        format!("mi impute {canon_method} requires at least one variable"),
                    ));
                }
                for sp in &specs {
                    if !self.mi.imputed_vars.contains(&sp.ivar) {
                        return Err(rc_err(
                            198,
                            format!("variable {} must be registered as imputed", sp.ivar),
                        ));
                    }
                    if sp.opts.offset_col.is_some()
                        && matches!(sp.method.as_str(), "regress" | "pmm" | "mlogit")
                    {
                        return Err(rc_err(
                            198,
                            format!(
                                "offset()/exposure() not allowed with mi impute {}",
                                sp.method
                            ),
                        ));
                    }
                }

                // Order variables (most observed to least observed) unless custom or orderasis
                let ivar_cols: Vec<usize> = specs
                    .iter()
                    .map(|s| base_ds.column_index(&s.ivar))
                    .collect::<Result<Vec<_>, _>>()?;
                let (is_mono, mono_order) =
                    check_monotone_order(&base_ds, &ivar_cols, &global_mask);
                let mono_ok = if custom {
                    is_monotone_in_given_order(&base_ds, &ivar_cols, &global_mask)
                } else {
                    is_mono
                };
                if canon_method == "monotone" && !nomonotonechk && !mono_ok {
                    let names = specs
                        .iter()
                        .map(|s| s.ivar.as_str())
                        .collect::<Vec<_>>()
                        .join(" ");
                    return Err(rc_err(
                        459,
                        format!(
                            "{names}: not monotone; imputation variables must have a monotone-missing structure; see mi misstable nested"
                        ),
                    ));
                }
                if !custom && !orderasis {
                    let reordered: Vec<EqSpec> =
                        mono_order.iter().map(|&idx| specs[idx].clone()).collect();
                    specs = reordered;
                }
                for sp in &specs {
                    imputed_var_list.push(sp.ivar.clone());
                    uv_methods_used.push(sp.method.clone());
                }

                // Determine whether chained delegates to monotone
                let use_monotone_algo =
                    canon_method == "monotone" || (is_mono && !nomonotone && !nomonotonechk);

                // Build RHS for each spec
                fn strip_fv_prefix(tok: &str) -> &str {
                    tok.split_once('.').map_or(tok, |(_, rest)| rest)
                }
                let is_omitted = |omit_vars: &[String], term: &str, bare: &str| -> bool {
                    omit_vars.iter().any(|ov| {
                        ov.eq_ignore_ascii_case(term)
                            || ov.eq_ignore_ascii_case(bare)
                            || strip_fv_prefix(ov).eq_ignore_ascii_case(bare)
                    })
                };
                let build_rhs = |s_idx: usize| -> Vec<String> {
                    let sp = &specs[s_idx];
                    if let Some(ref crhs) = sp.custom_rhs {
                        return crhs.clone();
                    }
                    let mut rhs = Vec::new();
                    if !sp.noimputed {
                        for (o_idx, osp) in specs.iter().enumerate() {
                            if o_idx == s_idx {
                                continue;
                            }
                            if use_monotone_algo && o_idx > s_idx {
                                continue;
                            }
                            let term = if is_categorical_method(&osp.method) && !osp.ascontinuous {
                                format!("i.{}", osp.ivar)
                            } else {
                                osp.ivar.clone()
                            };
                            if !is_omitted(&sp.omit_vars, &term, &osp.ivar) {
                                rhs.push(term);
                            }
                        }
                    }
                    for cv in &common_rhs {
                        if !is_omitted(&sp.omit_vars, cv, strip_fv_prefix(cv))
                            && !rhs.contains(cv)
                        {
                            rhs.push(cv.clone());
                        }
                    }
                    for iv in &sp.include_vars {
                        if !rhs.contains(iv) {
                            rhs.push(iv.clone());
                        }
                    }
                    rhs
                };

                if (dryrun || report) && !quiet {
                    if !by_vars.is_empty() {
                        println!("Performing setup for each by() group:");
                    }
                    println!("Conditional models:");
                    for (idx, sp) in specs.iter().enumerate() {
                        let rhs = build_rhs(idx);
                        let if_part = sp
                            .eq_if
                            .as_ref()
                            .map(|e| format!(" if {e}"))
                            .unwrap_or_default();
                        println!(
                            "  {:>14}: {} {} {}{}",
                            sp.ivar,
                            sp.method,
                            sp.ivar,
                            rhs.join(" "),
                            if_part
                        );
                    }
                }

                let mut trace_map: std::collections::BTreeMap<
                    (usize, usize),
                    Vec<Option<[f64; 7]>>,
                > = std::collections::BTreeMap::new();

                if !dryrun {
                    let mut combined: Vec<Vec<Vec<Cell>>> = (0..n_draws)
                        .map(|_| {
                            specs
                                .iter()
                                .map(|sp| {
                                    let c = base_ds.column_index(&sp.ivar).unwrap();
                                    (0..n_base).map(|r| base_ds.rows[r][c].clone()).collect()
                                })
                                .collect()
                        })
                        .collect();

                    for grp in &subgroups {
                        let (sub_ds, _) = make_sub_ds_and_mask(grp);
                        let n_sub = sub_ds.row_count();
                        let miss_masks: Vec<Vec<bool>> = specs
                            .iter()
                            .map(|sp| {
                                let c = sub_ds.column_index(&sp.ivar).unwrap();
                                (0..n_sub)
                                    .map(|r| is_soft_missing(&sub_ds.rows[r][c]))
                                    .collect()
                            })
                            .collect();
                        let obs_pools: Vec<Vec<Cell>> = specs
                            .iter()
                            .map(|sp| {
                                let c = sub_ds.column_index(&sp.ivar).unwrap();
                                sub_ds
                                    .rows
                                    .iter()
                                    .filter(|row| !row[c].is_missing())
                                    .map(|row| row[c].clone())
                                    .collect()
                            })
                            .collect();

                        let n_chains = if chainonly { 1 } else { n_draws };
                        for m_idx in 0..n_chains {
                            let mut work_ds = sub_ds.clone();
                            if !use_monotone_algo {
                                // Initialize missing cells from observed pool (fast, robust fallback)
                                for (s_idx, sp) in specs.iter().enumerate() {
                                    let vcol = work_ds.column_index(&sp.ivar)?;
                                    let pool = &obs_pools[s_idx];
                                    if !pool.is_empty() {
                                        for (r, &is_m) in miss_masks[s_idx].iter().enumerate() {
                                            if is_m {
                                                work_ds.rows[r][vcol] =
                                                    pool[rng.pick_index(pool.len())].clone();
                                            }
                                        }
                                    }
                                }
                            }
                            // Helper: run one sequential pass
                            let mut run_pass = |is_init: bool,
                                                iter_num: usize|
                             -> Result<(), String> {
                                for (s_idx, sp) in specs.iter().enumerate() {
                                    let vcol = work_ds.column_index(&sp.ivar)?;
                                    if !is_init {
                                        for (r, &is_m) in miss_masks[s_idx].iter().enumerate() {
                                            if is_m {
                                                work_ds.rows[r][vcol] = Cell::Missing;
                                            }
                                        }
                                    }
                                    let mut smask =
                                        build_row_mask(self, &work_ds, sp.eq_if.as_deref(), None)?;
                                    let mut cond_const: Option<Cell> = None;
                                    if let Some(ref ce) = sp.cond_if {
                                        let (cm, cv) =
                                            compute_cond_mask_and_const(&work_ds, vcol, ce, &smask)?;
                                        for r in 0..smask.len() {
                                            smask[r] = smask[r] && cm[r];
                                        }
                                        cond_const = cv;
                                    }
                                    let rhs = build_rhs(s_idx);
                                    let (draws, _) = impute_univariate_dispatch(
                                        &sp.method, &work_ds, &sp.ivar, &rhs, 1, &smask, &sp.opts,
                                        &rng,
                                    )?;
                                    let col_vals = draws.into_iter().next().unwrap();
                                    for (r, cell) in col_vals.into_iter().enumerate() {
                                        if miss_masks[s_idx][r] {
                                            if !smask[r] {
                                                if let Some(ref cv) = cond_const {
                                                    work_ds.rows[r][vcol] = cv.clone();
                                                } else {
                                                    work_ds.rows[r][vcol] = cell;
                                                }
                                            } else {
                                                work_ds.rows[r][vcol] = cell;
                                            }
                                        }
                                    }
                                    if savetrace.is_some() && !is_init {
                                        let m_trace = if chainonly {
                                            0
                                        } else {
                                            target_m_indices
                                                .get(m_idx)
                                                .copied()
                                                .unwrap_or(m_idx + 1)
                                        };
                                        let entry = trace_map
                                            .entry((m_trace, iter_num))
                                            .or_insert_with(|| vec![None; specs.len()]);
                                        let mut vals: Vec<f64> = miss_masks[s_idx]
                                            .iter()
                                            .enumerate()
                                            .filter(|&(_, &m)| m)
                                            .filter_map(|(r, _)| work_ds.rows[r][vcol].as_number())
                                            .collect();
                                        if !vals.is_empty() {
                                            vals.sort_by(|a, b| a.total_cmp(b));
                                            let nv = vals.len() as f64;
                                            let mean = vals.iter().sum::<f64>() / nv;
                                            let var = if vals.len() > 1 {
                                                vals.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
                                                    / (nv - 1.0)
                                            } else {
                                                0.0
                                            };
                                            let sd = var.sqrt();
                                            let min_v = vals[0];
                                            let max_v = vals[vals.len() - 1];
                                            let q25 = vals[(vals.len() - 1) / 4];
                                            let q50 = vals[(vals.len() - 1) / 2];
                                            let q75 = vals[(3 * (vals.len() - 1)) / 4];
                                            entry[s_idx] =
                                                Some([mean, sd, min_v, q25, q50, q75, max_v]);
                                        }
                                    }
                                }
                                Ok(())
                            };

                            if use_monotone_algo {
                                run_pass(true, 0)?;
                            } else {
                                for it in 1..=burnin.max(1) {
                                    run_pass(false, it)?;
                                }
                            }

                            if !chainonly {
                                for (s_idx, sp) in specs.iter().enumerate() {
                                    let vcol = work_ds.column_index(&sp.ivar)?;
                                    for (sub_r, &orig_r) in grp.iter().enumerate() {
                                        combined[m_idx][s_idx][orig_r] =
                                            work_ds.rows[sub_r][vcol].clone();
                                    }
                                }
                            }
                        }

                        for (s_idx, sp) in specs.iter().enumerate() {
                            let c = sub_ds.column_index(&sp.ivar)?;
                            let eq_mask = build_row_mask(self, &sub_ds, sp.eq_if.as_deref(), None)?;
                            let n_inc = (0..n_sub)
                                .filter(|&r| eq_mask[r] && is_soft_missing(&sub_ds.rows[r][c]))
                                .count();
                            let n_comp = (0..n_sub)
                                .filter(|&r| eq_mask[r] && !sub_ds.rows[r][c].is_missing())
                                .count();
                            let n_imp = if chainonly || n_draws == 0 {
                                0
                            } else {
                                let mut min_imp = usize::MAX;
                                for m_idx in 0..n_draws {
                                    let cnt = grp
                                        .iter()
                                        .enumerate()
                                        .filter(|&(sub_r, &orig_r)| {
                                            eq_mask[sub_r]
                                                && is_soft_missing(&base_ds.rows[orig_r][c])
                                                && !is_soft_missing(&combined[m_idx][s_idx][orig_r])
                                        })
                                        .count();
                                    min_imp = min_imp.min(cnt);
                                }
                                if min_imp == usize::MAX {
                                    0
                                } else {
                                    min_imp
                                }
                            };
                            stats_rows.push((n_comp, n_inc, n_imp, n_comp + n_inc));
                        }
                    }

                    if let Some((ref tname, _, dbl, detail)) = savetrace {
                        let stype = if dbl {
                            VariableType::Double
                        } else {
                            VariableType::Float
                        };
                        let n_trows = trace_map.len();
                        let mut tds = Dataset::empty();
                        tds.rows = vec![Vec::new(); n_trows];
                        let keys: Vec<(usize, usize)> = trace_map.keys().copied().collect();
                        tds.add_variable(
                            "iter".to_string(),
                            VariableType::Long,
                            keys.iter().map(|&(_, it)| Cell::Number(it as f64)).collect(),
                        )?;
                        tds.add_variable(
                            "m".to_string(),
                            VariableType::Long,
                            keys.iter().map(|&(mv, _)| Cell::Number(mv as f64)).collect(),
                        )?;
                        let cell_at = |k: &(usize, usize), si: usize, slot: usize| -> Cell {
                            trace_map
                                .get(k)
                                .and_then(|v| v.get(si))
                                .and_then(|opt| opt.as_ref())
                                .map(|arr| Cell::Number(arr[slot]))
                                .unwrap_or(Cell::Missing)
                        };
                        for (si, sp) in specs.iter().enumerate() {
                            let iv = &sp.ivar;
                            tds.add_variable(
                                format!("{iv}_mean"),
                                stype,
                                keys.iter().map(|k| cell_at(k, si, 0)).collect(),
                            )?;
                            tds.add_variable(
                                format!("{iv}_sd"),
                                stype,
                                keys.iter().map(|k| cell_at(k, si, 1)).collect(),
                            )?;
                            if detail {
                                tds.add_variable(
                                    format!("{iv}_min"),
                                    stype,
                                    keys.iter().map(|k| cell_at(k, si, 2)).collect(),
                                )?;
                                tds.add_variable(
                                    format!("{iv}_p25"),
                                    stype,
                                    keys.iter().map(|k| cell_at(k, si, 3)).collect(),
                                )?;
                                tds.add_variable(
                                    format!("{iv}_p50"),
                                    stype,
                                    keys.iter().map(|k| cell_at(k, si, 4)).collect(),
                                )?;
                                tds.add_variable(
                                    format!("{iv}_p75"),
                                    stype,
                                    keys.iter().map(|k| cell_at(k, si, 5)).collect(),
                                )?;
                                tds.add_variable(
                                    format!("{iv}_max"),
                                    stype,
                                    keys.iter().map(|k| cell_at(k, si, 6)).collect(),
                                )?;
                            }
                        }
                        let tpath = self.resolve_path(tname)?;
                        let tpath = if tpath.extension().is_none() {
                            tpath.with_extension("dta")
                        } else {
                            tpath
                        };
                        tds.to_dta(&tpath)?;
                    }

                    if !chainonly {
                        for (m_idx, m_cols) in combined.into_iter().enumerate() {
                            for (s_idx, col) in m_cols.into_iter().enumerate() {
                                per_m_vals[m_idx].insert(specs[s_idx].ivar.clone(), col);
                            }
                        }
                    }
                    if canon_method == "chained" {
                        extra_r_scalars.push(("burnin".to_string(), burnin as f64));
                        extra_r_macros.push((
                            "init".to_string(),
                            if use_monotone_algo {
                                "monotone".to_string()
                            } else {
                                "random".to_string()
                            },
                        ));
                        header_extra_lines.push(format!(
                            "Initialization: {:<12}  Iterations = {}",
                            if use_monotone_algo {
                                "monotone"
                            } else {
                                "random"
                            },
                            n_draws * burnin
                        ));
                        header_extra_lines
                            .push(format!("                              burn-in = {burnin}"));
                    }
                    extra_r_macros.push(("uvmethods".to_string(), uv_methods_used.join(" ")));
                } else {
                    for sp in &specs {
                        let c = base_ds.column_index(&sp.ivar)?;
                        let n_inc = (0..n_base)
                            .filter(|&r| is_soft_missing(&base_ds.rows[r][c]))
                            .count();
                        let n_comp = (0..n_base)
                            .filter(|&r| !base_ds.rows[r][c].is_missing())
                            .count();
                        stats_rows.push((n_comp, n_inc, 0, n_comp + n_inc));
                    }
                }
            }
            _ => unreachable!(),
        }

        // Write imputations back into dataset if any draws were produced
        if n_draws > 0 {
            let mut in_subsample = vec![false; n_base];
            for grp in &subgroups {
                for &orig_r in grp {
                    if orig_r < n_base {
                        in_subsample[orig_r] = true;
                    }
                }
            }
            self.write_imputations_to_dataset(
                &style,
                &base_ds,
                existing_m,
                &target_m_indices,
                &imputed_var_list,
                &passive_var_list,
                intreg_bounds.as_ref(),
                per_m_vals,
                &in_subsample,
                use_double,
            )?;
        }

        // Store r() results
        let total_m = self.detect_mi_m_count();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("M".to_string(), Cell::Number(total_m as f64));
        self.r_results
            .insert("M_add".to_string(), Cell::Number(m_add as f64));
        self.r_results
            .insert("M_update".to_string(), Cell::Number(m_update as f64));
        self.r_results.insert(
            "k_ivars".to_string(),
            Cell::Number(imputed_var_list.len() as f64),
        );
        self.r_results
            .insert("N_g".to_string(), Cell::Number(n_groups as f64));
        self.r_results
            .insert("method".to_string(), Cell::String(canon_method.clone()));
        self.r_results.insert(
            "ivars".to_string(),
            Cell::String(imputed_var_list.join(" ")),
        );
        if !by_vars.is_empty() {
            self.r_results
                .insert("by".to_string(), Cell::String(by_vars.join(" ")));
        }
        for (k, v) in extra_r_scalars {
            self.r_results.insert(k, Cell::Number(v));
        }
        for (k, v) in extra_r_macros {
            self.r_results.insert(k, Cell::String(v));
        }
        let k_iv = imputed_var_list.len().max(1);
        let mut mat_n = vec![vec![0.0; k_iv]; n_groups];
        let mut mat_c = vec![vec![0.0; k_iv]; n_groups];
        let mut mat_i = vec![vec![0.0; k_iv]; n_groups];
        let mut mat_p = vec![vec![0.0; k_iv]; n_groups];
        for g in 0..n_groups {
            for v in 0..k_iv {
                if let Some(&(c, inc, imp, tot)) = stats_rows.get(g * k_iv + v) {
                    mat_c[g][v] = c as f64;
                    mat_i[g][v] = inc as f64;
                    mat_p[g][v] = imp as f64;
                    mat_n[g][v] = tot as f64;
                }
            }
        }
        let rnames: Vec<String> = (1..=n_groups).map(|g| format!("r{g}")).collect();
        self.r_matrices.insert(
            "N".to_string(),
            mat_from_2d(&mat_n, &rnames, &imputed_var_list),
        );
        self.r_matrices.insert(
            "N_complete".to_string(),
            mat_from_2d(&mat_c, &rnames, &imputed_var_list),
        );
        self.r_matrices.insert(
            "N_incomplete".to_string(),
            mat_from_2d(&mat_i, &rnames, &imputed_var_list),
        );
        self.r_matrices.insert(
            "N_imputed".to_string(),
            mat_from_2d(&mat_p, &rnames, &imputed_var_list),
        );
        for (k, m) in extra_r_mats {
            self.r_matrices.insert(k, m);
        }

        // Print Stata header & Observations per m table
        if !quiet && !dryrun && !emonly && !mcmconly && !chainonly {
            if dots {
                let d: String = ".".repeat(n_draws);
                println!("  imputing m=1 through m={n_draws} {d} done");
            }
            let title = if matches!(canon_method.as_str(), "mvn" | "monotone" | "chained") {
                "Multivariate imputation"
            } else {
                "Univariate imputation"
            };
            println!("{title:<38} Imputations = {total_m:>10}");
            println!(
                "{:<38}       added = {m_add:>10}",
                capitalize_first(method_display_name(&canon_method))
            );
            if !target_m_indices.is_empty() {
                let m_lo = target_m_indices[0];
                let m_hi = *target_m_indices.last().unwrap();
                let range_str = if m_lo == m_hi {
                    format!("Imputed: m={m_lo}")
                } else {
                    format!("Imputed: m={m_lo} through m={m_hi}")
                };
                println!("{range_str:<38}     updated = {m_update:>10}");
            }
            for line in &header_extra_lines {
                println!("{line}");
            }
            if !nolegend && !cond_legend_lines.is_empty() {
                println!("Conditional imputation:");
                for cl in &cond_legend_lines {
                    println!("{cl}");
                }
            }
            if !nolegend && matches!(canon_method.as_str(), "monotone" | "chained") {
                for (vi, vn) in imputed_var_list.iter().enumerate() {
                    let um = uv_methods_used
                        .get(vi)
                        .map(|s| method_display_name(s))
                        .unwrap_or("linear regression");
                    println!("  {vn:>14}: {um}");
                }
            }
            if !stats_rows.is_empty() {
                format_obs_table(&imputed_var_list, &stats_rows, by_labels.as_deref());
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn write_imputations_to_dataset(
        &mut self,
        style: &MiStyle,
        base_ds: &Dataset,
        existing_m: usize,
        target_m_indices: &[usize],
        imputed_var_list: &[String],
        passive_var_list: &[String],
        intreg_bounds: Option<&(String, String, usize, usize)>,
        per_m_vals: Vec<HashMap<String, Vec<Cell>>>,
        in_subsample: &[bool],
        use_double: bool,
    ) -> Result<(), String> {
        let mut all_new_imp = imputed_var_list.to_vec();
        // For intreg, ensure newivar exists in base m=0 dataset before writing
        if let Some((ref ll_name, ref ul_name, ll_col, ul_col)) = intreg_bounds.cloned() {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            let newivar = &imputed_var_list[0];
            if ds.variable_index(newivar).is_none() {
                let m0_col = build_intreg_m0_col(ds, ll_col, ul_col);
                let stype = if use_double {
                    VariableType::Double
                } else {
                    VariableType::Float
                };
                ds.add_variable(newivar.clone(), stype, m0_col)?;
            }
            for pv in [ll_name, ul_name] {
                if !self.mi.passive_vars.contains(pv) {
                    self.mi.passive_vars.push(pv.clone());
                }
            }
        }

        for v in all_new_imp.drain(..) {
            if !self.mi.imputed_vars.contains(&v) {
                self.mi.imputed_vars.push(v);
            }
        }
        let _ = passive_var_list;

        let max_target_m = target_m_indices.iter().copied().max().unwrap_or(0);
        match style {
            MiStyle::Wide => {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                // Ensure and recompute _mi_miss across all registered imputed variables
                if ds.variable_index("_mi_miss").is_none() {
                    ds.add_variable(
                        "_mi_miss".to_string(),
                        VariableType::Byte,
                        vec![Cell::Number(0.0); ds.row_count()],
                    )?;
                }
                let mc = ds.column_index("_mi_miss")?;
                let imp_cols: Vec<usize> = self
                    .mi
                    .imputed_vars
                    .iter()
                    .filter_map(|v| ds.variable_index(v))
                    .collect();
                for r in 0..ds.row_count() {
                    let inc = is_ds_row_incomplete(ds, &ds.rows[r], &imp_cols);
                    ds.rows[r][mc] = Cell::Number(if inc { 1.0 } else { 0.0 });
                }
                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = target_m_indices[offset];
                    for vname in imputed_var_list {
                        if let Some(vals) = m_map.get(vname) {
                            let vcol = ds.column_index(vname)?;
                            let stype = if use_double {
                                VariableType::Double
                            } else {
                                ds.variables[vcol].storage_type
                            };
                            let wide_name = format!("_{m_num}_{vname}");
                            if let Some(wc) = ds.variable_index(&wide_name) {
                                let is_existing = m_num <= existing_m;
                                for (r, cell) in vals.iter().enumerate() {
                                    if !is_existing || in_subsample.get(r).copied().unwrap_or(false)
                                    {
                                        ds.rows[r][wc] = cell.clone();
                                    }
                                }
                            } else {
                                ds.add_variable(wide_name, stype, vals.clone())?;
                            }
                        }
                    }
                    if let Some((ref ll_name, ref ul_name, ll_col, ul_col)) = intreg_bounds.cloned()
                    {
                        if let Some(vals) = m_map.get(&imputed_var_list[0]) {
                            let is_existing = m_num <= existing_m;
                            for (pname, pcol) in [(ll_name, ll_col), (ul_name, ul_col)] {
                                let wname = format!("_{m_num}_{pname}");
                                let mut pvals = Vec::with_capacity(ds.row_count());
                                for r in 0..ds.row_count() {
                                    let both_miss = is_soft_missing(&ds.rows[r][ll_col])
                                        && is_soft_missing(&ds.rows[r][ul_col]);
                                    if both_miss {
                                        pvals.push(vals[r].clone());
                                    } else {
                                        pvals.push(ds.rows[r][pcol].clone());
                                    }
                                }
                                let stype = if use_double {
                                    VariableType::Double
                                } else {
                                    ds.variables[pcol].storage_type
                                };
                                if let Some(wc) = ds.variable_index(&wname) {
                                    for (r, cell) in pvals.iter().enumerate() {
                                        if !is_existing
                                            || in_subsample.get(r).copied().unwrap_or(false)
                                        {
                                            ds.rows[r][wc] = cell.clone();
                                        }
                                    }
                                } else {
                                    ds.add_variable(wname, stype, pvals)?;
                                }
                            }
                        }
                    }
                }
                self.mi.m_count = self.mi.m_count.max(max_target_m);
                self.touch_mi_update();
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let miss_col = ds.variable_index("_mi_miss");
                // Recompute m=0 _mi_miss across all registered imputed vars and fill missing _mi_id
                if let Some(mc) = miss_col {
                    let mut m0_seen = 0usize;
                    let check_cols: Vec<usize> = self
                        .mi
                        .imputed_vars
                        .iter()
                        .filter_map(|v| ds.variable_index(v))
                        .collect();
                    for r in 0..ds.row_count() {
                        if ds.rows[r][m_col].as_number().unwrap_or(-1.0) == 0.0 {
                            m0_seen += 1;
                            let inc = is_ds_row_incomplete(ds, &ds.rows[r], &check_cols);
                            ds.rows[r][mc] = Cell::Number(if inc { 1.0 } else { 0.0 });
                            if ds.rows[r][id_col].is_missing() {
                                ds.rows[r][id_col] = Cell::Number(m0_seen as f64);
                            }
                        }
                    }
                }
                // Snapshot updated m=0 rows and map _mi_id -> positional index in m0_rows
                let m0_rows: Vec<Vec<Cell>> = ds
                    .rows
                    .iter()
                    .filter(|r| r[m_col].as_number().unwrap_or(-1.0) == 0.0)
                    .cloned()
                    .collect();
                let mut id_to_r_idx: HashMap<i64, usize> = HashMap::with_capacity(m0_rows.len());
                let mut m0_ids: Vec<i64> = Vec::with_capacity(m0_rows.len());
                for (r_idx, row) in m0_rows.iter().enumerate() {
                    let id = row[id_col]
                        .as_number()
                        .map(|v| v.round() as i64)
                        .unwrap_or((r_idx + 1) as i64);
                    id_to_r_idx.insert(id, r_idx);
                    m0_ids.push(id);
                }

                // Pre-resolve target column indices for intreg passive bounds
                let intreg_cols = intreg_bounds.map(|(ll_name, ul_name, ll_col, ul_col)| {
                    (
                        ds.variable_index(ll_name),
                        ds.variable_index(ul_name),
                        *ll_col,
                        *ul_col,
                    )
                });

                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = target_m_indices[offset];
                    let target_cols: Vec<(usize, &Vec<Cell>)> = m_map
                        .iter()
                        .filter_map(|(vn, vals)| ds.variable_index(vn).map(|c| (c, vals)))
                        .collect();
                    let intreg_vals = intreg_bounds
                        .and_then(|_| imputed_var_list.first())
                        .and_then(|iv| m_map.get(iv));

                    if m_num <= existing_m {
                        // Update existing m > 0 rows IN PLACE only within in_subsample so out-of-sample rows and other vars are preserved.
                        let mut seen_ids = std::collections::HashSet::new();
                        for row in &mut ds.rows {
                            let mv = row[m_col].as_number().unwrap_or(-1.0).round() as usize;
                            if mv != m_num {
                                continue;
                            }
                            let id = row[id_col].as_number().unwrap_or(-1.0).round() as i64;
                            let Some(&r_idx) = id_to_r_idx.get(&id) else {
                                continue;
                            };
                            seen_ids.insert(id);
                            if !in_subsample.get(r_idx).copied().unwrap_or(false) {
                                continue;
                            }
                            for &(vc, vals) in &target_cols {
                                row[vc] = vals[r_idx].clone();
                            }
                            if let (Some((lc_opt, uc_opt, ll_col, ul_col)), Some(ivals)) =
                                (&intreg_cols, intreg_vals)
                            {
                                let base_row = &m0_rows[r_idx];
                                let both_miss = is_soft_missing(&base_row[*ll_col])
                                    && is_soft_missing(&base_row[*ul_col]);
                                if both_miss {
                                    if let Some(lc) = *lc_opt {
                                        row[lc] = ivals[r_idx].clone();
                                    }
                                    if let Some(uc) = *uc_opt {
                                        row[uc] = ivals[r_idx].clone();
                                    }
                                }
                            }
                        }
                        // Append any missing m0 rows not yet present in this imputation (e.g. newly incomplete after intreg)
                        for (r_idx, base_row) in m0_rows.iter().enumerate() {
                            let id = m0_ids[r_idx];
                            if seen_ids.contains(&id) {
                                continue;
                            }
                            if *style == MiStyle::Mlong {
                                if let Some(mc) = miss_col {
                                    if base_row[mc].as_number().unwrap_or(0.0) == 0.0 {
                                        continue;
                                    }
                                }
                            }
                            let mut new_row = base_row.clone();
                            new_row[m_col] = Cell::Number(m_num as f64);
                            new_row[id_col] = Cell::Number(id as f64);
                            if let Some(mc) = miss_col {
                                new_row[mc] = Cell::Missing;
                            }
                            for &(vc, vals) in &target_cols {
                                new_row[vc] = vals[r_idx].clone();
                            }
                            if let (Some((lc_opt, uc_opt, ll_col, ul_col)), Some(ivals)) =
                                (&intreg_cols, intreg_vals)
                            {
                                let both_miss = is_soft_missing(&base_row[*ll_col])
                                    && is_soft_missing(&base_row[*ul_col]);
                                if both_miss {
                                    if let Some(lc) = *lc_opt {
                                        new_row[lc] = ivals[r_idx].clone();
                                    }
                                    if let Some(uc) = *uc_opt {
                                        new_row[uc] = ivals[r_idx].clone();
                                    }
                                }
                            }
                            ds.rows.push(new_row);
                        }
                    } else {
                        for (r_idx, base_row) in m0_rows.iter().enumerate() {
                            if *style == MiStyle::Mlong {
                                if let Some(mc) = miss_col {
                                    if base_row[mc].as_number().unwrap_or(0.0) == 0.0 {
                                        continue;
                                    }
                                }
                            }
                            let mut new_row = base_row.clone();
                            new_row[m_col] = Cell::Number(m_num as f64);
                            new_row[id_col] = Cell::Number(m0_ids[r_idx] as f64);
                            if let Some(mc) = miss_col {
                                new_row[mc] = Cell::Missing;
                            }
                            for &(vc, vals) in &target_cols {
                                new_row[vc] = vals[r_idx].clone();
                            }
                            if let (Some((lc_opt, uc_opt, ll_col, ul_col)), Some(ivals)) =
                                (&intreg_cols, intreg_vals)
                            {
                                let both_miss = is_soft_missing(&base_row[*ll_col])
                                    && is_soft_missing(&base_row[*ul_col]);
                                if both_miss {
                                    if let Some(lc) = *lc_opt {
                                        new_row[lc] = ivals[r_idx].clone();
                                    }
                                    if let Some(uc) = *uc_opt {
                                        new_row[uc] = ivals[r_idx].clone();
                                    }
                                }
                            }
                            ds.rows.push(new_row);
                        }
                    }
                }
                self.mi.m_count = self.mi.m_count.max(max_target_m);
                self.touch_mi_update();
            }
            MiStyle::Flongsep(ref name) => {
                let name = name.clone();
                let updated_m0 = {
                    let ds = self
                        .dataset
                        .as_mut()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    if ds.variable_index("_mi_miss").is_none() {
                        ds.add_variable(
                            "_mi_miss".to_string(),
                            VariableType::Byte,
                            vec![Cell::Number(0.0); ds.row_count()],
                        )?;
                    }
                    let mc = ds.column_index("_mi_miss")?;
                    let imp_cols: Vec<usize> = self
                        .mi
                        .imputed_vars
                        .iter()
                        .filter_map(|v| ds.variable_index(v))
                        .collect();
                    for r in 0..ds.row_count() {
                        let inc = is_ds_row_incomplete(ds, &ds.rows[r], &imp_cols);
                        ds.rows[r][mc] = Cell::Number(if inc { 1.0 } else { 0.0 });
                    }
                    ds.clone()
                };
                let base_id_col = base_ds.variable_index("_mi_id");
                let mut base_id_to_r_idx: HashMap<i64, usize> =
                    HashMap::with_capacity(base_ds.row_count());
                for r in 0..base_ds.row_count() {
                    let id = base_id_col
                        .and_then(|c| base_ds.rows[r][c].as_number())
                        .map(|v| v.round() as i64)
                        .unwrap_or((r + 1) as i64);
                    base_id_to_r_idx.insert(id, r);
                }
                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = target_m_indices[offset];
                    let sub_path = super::state::flongsep_sub_path(&self.cwd, &name, m_num);
                    let is_existing = m_num <= existing_m && sub_path.exists();
                    let mut sub = if is_existing {
                        self.read_flongsep_sub(&name, m_num)?
                    } else {
                        updated_m0.clone()
                    };
                    let sub_id_col = sub.variable_index("_mi_id");
                    for (vname, vals) in &m_map {
                        if let Some(vc) = sub.variable_index(vname) {
                            for (sr, row) in sub.rows.iter_mut().enumerate() {
                                let id = sub_id_col
                                    .and_then(|c| row[c].as_number())
                                    .map(|v| v.round() as i64)
                                    .unwrap_or((sr + 1) as i64);
                                if let Some(&br) = base_id_to_r_idx.get(&id) {
                                    if !is_existing
                                        || in_subsample.get(br).copied().unwrap_or(false)
                                    {
                                        row[vc] = vals[br].clone();
                                    }
                                }
                            }
                        } else {
                            let stype = if use_double {
                                VariableType::Double
                            } else {
                                updated_m0
                                    .variable_index(vname)
                                    .map(|bc| updated_m0.variables[bc].storage_type)
                                    .unwrap_or(VariableType::Float)
                            };
                            let mapped: Vec<Cell> = (0..sub.row_count())
                                .map(|sr| {
                                    let id = sub_id_col
                                        .and_then(|c| sub.rows[sr][c].as_number())
                                        .map(|v| v.round() as i64)
                                        .unwrap_or((sr + 1) as i64);
                                    base_id_to_r_idx
                                        .get(&id)
                                        .map(|&br| vals[br].clone())
                                        .unwrap_or(Cell::Missing)
                                })
                                .collect();
                            sub.add_variable(vname.clone(), stype, mapped)?;
                        }
                    }
                    if let Some((ref ll_name, ref ul_name, ll_col, ul_col)) = intreg_bounds.cloned()
                    {
                        if let Some(ivals) = m_map.get(&imputed_var_list[0]) {
                            let lc_opt = sub.variable_index(ll_name);
                            let uc_opt = sub.variable_index(ul_name);
                            for (sr, row) in sub.rows.iter_mut().enumerate() {
                                let id = sub_id_col
                                    .and_then(|c| row[c].as_number())
                                    .map(|v| v.round() as i64)
                                    .unwrap_or((sr + 1) as i64);
                                if let Some(&br) = base_id_to_r_idx.get(&id) {
                                    if is_existing
                                        && !in_subsample.get(br).copied().unwrap_or(false)
                                    {
                                        continue;
                                    }
                                    let both_miss = is_soft_missing(&base_ds.rows[br][ll_col])
                                        && is_soft_missing(&base_ds.rows[br][ul_col]);
                                    if both_miss {
                                        if let Some(lc) = lc_opt {
                                            row[lc] = ivals[br].clone();
                                        }
                                        if let Some(uc) = uc_opt {
                                            row[uc] = ivals[br].clone();
                                        }
                                    }
                                }
                            }
                        }
                    }
                    self.write_flongsep_sub(&name, m_num, sub)?;
                }
                self.mi.m_count = self.mi.m_count.max(max_target_m);
                self.touch_mi_update();
                self.save_flongsep_m0(&name)?;
            }
        }
        Ok(())
    }

    fn exec_mi_impute_usermethod(
        &mut self,
        method: &str,
        after_method: &str,
        style: MiStyle,
        quiet: bool,
    ) -> Result<(), String> {
        let (main_raw, options) = split_comma(after_method.trim());
        let mut add_m = 0usize;
        let mut replace = false;
        let mut use_double = false;
        let mut seed_opt: Option<u64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                add_m = inner.trim().parse::<usize>().unwrap_or(0);
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = inner.trim().parse::<u64>().ok();
            } else if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("double") {
                use_double = true;
            }
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        let existing_m = self.detect_mi_m_count();
        let (target_m_indices, m_add, m_update): (Vec<usize>, usize, usize) = if replace {
            if existing_m == 0 && add_m == 0 {
                return Err(rc_err(198, "mi impute requires add(#)"));
            }
            if add_m > 0 {
                let start = existing_m + 1;
                let idx: Vec<usize> = (1..=existing_m).chain(start..start + add_m).collect();
                (idx, add_m, existing_m)
            } else {
                ((1..=existing_m).collect(), 0, existing_m)
            }
        } else if add_m > 0 {
            let start = existing_m + 1;
            ((start..start + add_m).collect(), add_m, 0)
        } else {
            return Err(rc_err(198, "mi impute requires add(#) or replace"));
        };

        // Call user parser
        self.globals
            .insert("MI_IMPUTE_user".to_string(), "1".to_string());
        self.globals
            .insert("MI_IMPUTE_user_method".to_string(), method.to_string());
        let parse_cmd = format!("mi_impute_cmd_{method}_parse {main_raw}");
        let _ = self.exec_command_line(&parse_cmd, true)?;

        let ivars_str = self
            .globals
            .get("MI_IMPUTE_user_ivars")
            .cloned()
            .unwrap_or_default();
        let ivars = split_names(&ivars_str);
        if ivars.is_empty() {
            return Err(rc_err(
                198,
                format!("user method {method} did not call u_mi_impute_user_setup with ivars()"),
            ));
        }
        for v in &ivars {
            if !self.mi.imputed_vars.contains(v) {
                return Err(rc_err(
                    198,
                    format!("variable {v} must be registered as imputed"),
                ));
            }
        }
        let base_ds = self.extract_mi_m0_dataset()?;
        let n_base = base_ds.row_count();
        let saved_ds = self.dataset.clone();
        let saved_mi = self.mi.clone();

        // Prepare temp indicator variables on a working copy of m=0
        let mut work_m0 = base_ds.clone();
        let touse_name = "__mi_user_touse".to_string();
        let if_expr = self.globals.get("MI_IMPUTE_user_if").cloned();
        let tmask = build_row_mask(self, &work_m0, if_expr.as_deref(), None)?;
        work_m0.add_variable(
            touse_name.clone(),
            VariableType::Byte,
            tmask
                .iter()
                .map(|&b| Cell::Number(if b { 1.0 } else { 0.0 }))
                .collect(),
        )?;
        self.globals
            .insert("MI_IMPUTE_user_touse".to_string(), touse_name.clone());
        let mut miss_names = Vec::new();
        for (idx, iv) in ivars.iter().enumerate() {
            let ic = work_m0.column_index(iv)?;
            let mname = format!("__mi_user_miss{}", idx + 1);
            let mvals: Vec<Cell> = (0..n_base)
                .map(|r| {
                    Cell::Number(if tmask[r] && is_soft_missing(&work_m0.rows[r][ic]) {
                        1.0
                    } else {
                        0.0
                    })
                })
                .collect();
            work_m0.add_variable(mname.clone(), VariableType::Byte, mvals)?;
            self.globals
                .insert(format!("MI_IMPUTE_user_miss{}", idx + 1), mname.clone());
            if idx == 0 {
                self.globals
                    .insert("MI_IMPUTE_user_miss".to_string(), mname.clone());
            }
            miss_names.push(mname);
        }

        // Run optional init on m=0
        self.dataset = Some(work_m0.clone());
        let init_prog = format!("mi_impute_cmd_{method}_init");
        if self.programs.contains_key(&init_prog) {
            let _ = self.exec_command_line(&init_prog, true)?;
        }

        // Run imputer once per requested imputation
        let mut per_m_vals: Vec<HashMap<String, Vec<Cell>>> =
            Vec::with_capacity(target_m_indices.len());
        for &m_num in &target_m_indices {
            self.globals
                .insert("MI_IMPUTE_user_m".to_string(), m_num.to_string());
            self.dataset = Some(work_m0.clone());
            let _ = self.exec_command_line(&format!("mi_impute_cmd_{method}"), true)?;
            let cur = self.dataset.as_ref().unwrap();
            let mut m_map = HashMap::new();
            for iv in &ivars {
                let ic = cur.column_index(iv)?;
                m_map.insert(iv.clone(), cur.rows.iter().map(|r| r[ic].clone()).collect());
            }
            per_m_vals.push(m_map);
        }

        // Restore original MI dataset & write imputations
        self.dataset = saved_ds;
        self.mi = saved_mi;
        self.write_imputations_to_dataset(
            &style,
            &base_ds,
            existing_m,
            &target_m_indices,
            &ivars,
            &[],
            None,
            per_m_vals,
            &tmask,
            use_double,
        )?;

        let total_m = self.detect_mi_m_count();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("M".to_string(), Cell::Number(total_m as f64));
        self.r_results
            .insert("M_add".to_string(), Cell::Number(m_add as f64));
        self.r_results
            .insert("M_update".to_string(), Cell::Number(m_update as f64));
        self.r_results
            .insert("k_ivars".to_string(), Cell::Number(ivars.len() as f64));
        self.r_results.insert("N_g".to_string(), Cell::Number(1.0));
        self.r_results
            .insert("method".to_string(), Cell::String("usermethod".to_string()));
        self.r_results
            .insert("ivars".to_string(), Cell::String(ivars.join(" ")));

        let ret_prog = format!("mi_impute_cmd_{method}_return");
        if self.programs.contains_key(&ret_prog) {
            let _ = self.exec_command_line(&ret_prog, true)?;
        }
        let clean_prog = format!("mi_impute_cmd_{method}_cleanup");
        if self.programs.contains_key(&clean_prog) {
            let _ = self.exec_command_line(&clean_prog, true)?;
        }
        self.globals
            .insert("MI_IMPUTE_user".to_string(), "0".to_string());

        if !quiet {
            println!("Multiple imputation                      Imputations = {total_m:>10}");
            println!("User method {method:<26}       added = {m_add:>10}");
            println!(
                "Imputed: m={} through m={}                    updated = {m_update:>10}",
                target_m_indices[0],
                target_m_indices.last().unwrap()
            );
            let mut stats_rows = Vec::new();
            for iv in &ivars {
                let ic = base_ds.column_index(iv)?;
                let n_inc = (0..n_base)
                    .filter(|&r| tmask[r] && is_soft_missing(&base_ds.rows[r][ic]))
                    .count();
                let n_comp = (0..n_base)
                    .filter(|&r| tmask[r] && !base_ds.rows[r][ic].is_missing())
                    .count();
                stats_rows.push((n_comp, n_inc, n_inc, n_comp + n_inc));
            }
            format_obs_table(&ivars, &stats_rows, None);
        }
        Ok(())
    }
}
