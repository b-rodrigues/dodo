//! Interpreter commands for Stata 19 `[IRT]`:
//! `irt`, `estat report`, `estat greport`, `predict`, `irtgraph`, `graph combine`,
//! `diflogistic`, and `difmh`.

use std::collections::{BTreeSet, HashMap};
use std::fs;
use std::path::Path;

use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::release::Release;
use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset, VariableMeta};
use crate::errors::rc_err;
use crate::output::println;
use crate::graphics::{parse_stata_color, parse_stata_lpattern, parse_stata_lwidth};
use crate::irt::{
    build_r_table_data, eval_instance_bcc, eval_instance_expected_score, eval_instance_info,
    eval_instance_prob, eval_instance_xb, fit_irt, format_cat, gauss_hermite_standard_normal,
    predict_latent_for_data, predict_scores_for_data, run_diflogistic, run_difmh, solve_tcc_theta,
    DifResult, IrtConstraint, IrtEquationSpec, IrtFitOptions, IrtFittedModel, IrtIntMethod,
    IrtModelKind, IrtParamKind, IrtReportRow, IrtStartValues, IrtSvySpec, SlotState,
};
use crate::matrix::StataMatrix;
use crate::regression::{
    normal_cdf, normal_inv_cdf, t_inv_cdf, t_two_sided_p, FittedRegression, ModelKind, VceMode,
};

use super::parser::{
    parse_numlist, parse_paren_option, split_comma, split_names, split_option_tokens,
    split_qualifiers, split_word, strip_quotes,
};
use super::Interpreter;

// ---------------------------------------------------------------------------
// Parsing helpers
// ---------------------------------------------------------------------------

/// Format a number in Stata's compact `%9.0g`-like style for table printing.
fn fmt_g(x: f64, width: usize) -> String {
    if !x.is_finite() {
        return format!("{:>width$}", ".");
    }
    let ax = x.abs();
    let s = if ax == 0.0 {
        "0".to_string()
    } else if !(1e-4..1e7).contains(&ax) {
        let raw = format!("{x:.2e}");
        // Normalize exponent like e-6 -> e-06
        if let Some((m, e)) = raw.split_once('e') {
            let ev: i32 = e.parse().unwrap_or(0);
            format!("{m}e{ev:+03}")
        } else {
            raw
        }
    } else {
        // 7 significant digits, strip trailing zeros after decimal
        let dec = if ax >= 1e6 {
            0
        } else if ax >= 1e5 {
            1
        } else if ax >= 1e4 {
            2
        } else if ax >= 1e3 {
            3
        } else if ax >= 1e2 {
            4
        } else if ax >= 1e1 {
            5
        } else if ax >= 1.0 {
            6
        } else {
            7
        };
        let mut raw = format!("{x:.dec$}");
        if raw.contains('.') {
            while raw.ends_with('0') {
                raw.pop();
            }
            if raw.ends_with('.') {
                raw.pop();
            }
        }
        // Drop leading zero before decimal point to match Stata style (.852123 / -.7071339)
        if let Some(r) = raw.strip_prefix("0.") {
            format!(".{r}")
        } else if let Some(r) = raw.strip_prefix("-0.") {
            format!("-.{r}")
        } else {
            raw
        }
    };
    format!("{s:>width$}")
}

fn fmt_g_prec(x: f64, prec: usize) -> String {
    if !x.is_finite() {
        return ".".to_string();
    }
    let ax = x.abs();
    if ax == 0.0 {
        return "0".to_string();
    }
    if !(1e-4..1e8).contains(&ax) {
        return format!("{x:.2e}");
    }
    let dec = if ax >= 1.0 {
        let int_d = (ax.log10().floor() as usize) + 1;
        prec.saturating_sub(int_d)
    } else {
        prec
    };
    let mut raw = format!("{x:.dec$}");
    if raw.contains('.') {
        while raw.ends_with('0') {
            raw.pop();
        }
        if raw.ends_with('.') {
            raw.pop();
        }
    }
    if let Some(r) = raw.strip_prefix("0.") {
        format!(".{r}")
    } else if let Some(r) = raw.strip_prefix("-0.") {
        format!("-.{r}")
    } else {
        raw
    }
}

fn fmt_int_commas(n: usize) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (bytes.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}

fn fmt_with_pct_fmt(x: f64, fmt: &str, default_dec: usize, width: usize) -> String {
    if !x.is_finite() {
        return format!("{:>width$}", ".");
    }
    let f = fmt.trim().trim_start_matches('%');
    if let Some(rest) = f.strip_suffix('f') {
        if let Some((w_s, d_s)) = rest.split_once('.') {
            let w = w_s.trim().parse::<usize>().unwrap_or(width);
            let d = d_s.trim().parse::<usize>().unwrap_or(default_dec);
            return format!("{x:>w$.d$}");
        }
    }
    if f.ends_with('g') {
        return fmt_g(x, width);
    }
    format!("{x:>width$.default_dec$}")
}

fn xml_esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}

/// Split top-level parenthesized groups `( ... ) ( ... )` returning `(groups, trailing_remainder)`.
fn extract_paren_groups(s: &str) -> Result<(Vec<String>, String), String> {
    let bytes = s.as_bytes();
    let mut i = 0usize;
    let mut groups = Vec::new();
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'(' {
            break;
        }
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
        if depth != 0 {
            return Err(rc_err(198, "unmatched '(' in specification"));
        }
        groups.push(s[start..i - 1].trim().to_string());
    }
    Ok((groups, s[i..].trim().to_string()))
}

fn normalize_leading_dots(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len() + 4);
    let mut in_q = false;
    let mut prev: Option<char> = None;
    for ch in raw.chars() {
        if ch == '"' {
            in_q = !in_q;
            out.push(ch);
            prev = Some(ch);
            continue;
        }
        if !in_q && ch == '.' && !prev.is_some_and(|p| p.is_ascii_digit()) {
            out.push('0');
        }
        out.push(ch);
        prev = Some(ch);
    }
    out
}

/// Parse a numlist like `-3/3`, `-1.96 0 1.96`, `0(0.5)2`, `2 4 6 7.5`.
fn parse_irt_numlist(raw: &str) -> Vec<f64> {
    let norm = normalize_leading_dots(raw);
    if let Ok(elems) = parse_numlist(&norm) {
        return elems
            .into_iter()
            .filter_map(|e| e.parse::<f64>().ok().filter(|v| v.is_finite()))
            .collect();
    }
    let mut out = Vec::new();
    for tok in norm.split_whitespace() {
        if tok.starts_with('"') {
            continue;
        }
        if let Ok(elems) = parse_numlist(tok) {
            for e in elems {
                if let Ok(v) = e.parse::<f64>() {
                    if v.is_finite() {
                        out.push(v);
                    }
                }
            }
        } else if let Ok(v) = tok.parse::<f64>() {
            if v.is_finite() {
                out.push(v);
            }
        }
    }
    out
}

/// Expand a Stata `varlist` (including `q1-q9` ranges and `ta*` globs) against `ds`.
fn expand_irt_varlist(ds: &Dataset, raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        if t == "_all" {
            for v in &ds.variables {
                if !out.contains(&v.name) {
                    out.push(v.name.clone());
                }
            }
            continue;
        }
        if let Some((a, b)) = t.split_once('-') {
            if !a.is_empty() && !b.is_empty() {
                let ia = ds.column_index(a)?;
                let ib = ds.column_index(b)?;
                let (lo, hi) = if ia <= ib { (ia, ib) } else { (ib, ia) };
                for v in &ds.variables[lo..=hi] {
                    if !out.contains(&v.name) {
                        out.push(v.name.clone());
                    }
                }
                continue;
            }
        }
        if t.contains('*') || t.contains('?') {
            let mut matched = false;
            for v in &ds.variables {
                if glob_match(t, &v.name) {
                    matched = true;
                    if !out.contains(&v.name) {
                        out.push(v.name.clone());
                    }
                }
            }
            if !matched {
                return Err(rc_err(111, format!("no variables match '{t}'")));
            }
            continue;
        }
        let idx = ds.column_index(t)?;
        let nm = ds.variables[idx].name.clone();
        if !out.contains(&nm) {
            out.push(nm);
        }
    }
    Ok(out)
}

fn glob_match(pat: &str, text: &str) -> bool {
    let p: Vec<char> = pat.chars().collect();
    let t: Vec<char> = text.chars().collect();
    let (mut pi, mut ti) = (0usize, 0usize);
    let (mut star_p, mut star_t) = (None::<usize>, 0usize);
    while ti < t.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi] == t[ti]) {
            pi += 1;
            ti += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star_p = Some(pi);
            pi += 1;
            star_t = ti;
        } else if let Some(sp) = star_p {
            pi = sp + 1;
            star_t += 1;
            ti = star_t;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' {
        pi += 1;
    }
    pi == p.len()
}

/// Extract optional `[fw|iw|pw|aw=expr]` weight clause from main command string.
fn extract_weight_clause(main: &str) -> (String, Option<(String, String)>) {
    let bytes = main.as_bytes();
    let mut i = 0usize;
    let mut in_q = false;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            in_q = !in_q;
            i += 1;
            continue;
        }
        if !in_q && bytes[i] == b'[' {
            let lb = i;
            let Some(rel_rb) = main[lb + 1..].find(']') else {
                break;
            };
            let rb = lb + 1 + rel_rb;
            let inside = main[lb + 1..rb].trim();
            if let Some((wt, we)) = inside.split_once('=') {
                let wt_l = wt.trim().to_ascii_lowercase();
                if matches!(
                    wt_l.as_str(),
                    "fw" | "fweight"
                        | "fweights"
                        | "iw"
                        | "iweight"
                        | "iweights"
                        | "pw"
                        | "pweight"
                        | "pweights"
                        | "aw"
                        | "aweight"
                        | "aweights"
                ) {
                    let norm_wt = match &wt_l[..2] {
                        "fw" => "fweight",
                        "iw" => "iweight",
                        "aw" => "aweight",
                        _ => "pweight",
                    };
                    let cleaned = format!("{} {}", main[..lb].trim(), main[rb + 1..].trim())
                        .trim()
                        .to_string();
                    return (cleaned, Some((norm_wt.to_string(), we.trim().to_string())));
                }
            }
            i = rb + 1;
            continue;
        }
        i += 1;
    }
    (main.to_string(), None)
}

fn parse_cns_spec(raw: &str) -> Result<Vec<IrtConstraint>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        let Some((p, v)) = tok.split_once('@') else {
            return Err(rc_err(198, format!("invalid constraint '{tok}'; expected param@# or param@symbol")));
        };
        let p = p.trim().to_string();
        let v = v.trim();
        if p.is_empty() || v.is_empty() {
            return Err(rc_err(198, format!("invalid constraint '{tok}'")));
        }
        if let Ok(num) = v.parse::<f64>() {
            out.push(IrtConstraint::Fixed { param: p, value: num });
        } else {
            out.push(IrtConstraint::Symbolic { param: p, symbol: v.to_string() });
        }
    }
    Ok(out)
}

/// Resolve display label for a numeric value of `var` using dataset value labels if present.
fn format_group_label(ds: &Dataset, var_idx: usize, val: f64) -> String {
    let lbl_name = ds.variables[var_idx].value_label.as_str();
    if !lbl_name.is_empty() {
        let iv = val.round() as i32;
        if (val - iv as f64).abs() < 1e-12 {
            if let Some(txt) = ds
                .value_labels
                .iter()
                .find(|s| s.name() == lbl_name)
                .and_then(|s| s.entries().iter().find(|e| e.value() == iv))
                .map(|e| e.label().to_string())
            {
                return txt;
            }
        }
    }
    format_cat(val)
}

fn parse_startvalues(inner: &str) -> Result<IrtStartValues, String> {
    let t = inner.trim();
    let low = t.to_ascii_lowercase();
    if low == "zero" {
        return Ok(IrtStartValues::Zero);
    }
    if low == "constantonly" || low == "const" {
        return Ok(IrtStartValues::ConstantOnly);
    }
    let iter_opt = parse_paren_option(t, &["iterate", "iter"])
        .and_then(|s| s.trim().parse::<usize>().ok());
    if low.starts_with("fixedonly") || low.starts_with("fixed") {
        return Ok(IrtStartValues::FixedOnly { iterate: iter_opt });
    }
    if low.starts_with("ivloadings") || low.starts_with("iv") || low.starts_with("iterate") || low.starts_with("iter") {
        return Ok(IrtStartValues::IvLoadings { iterate: iter_opt });
    }
    Err(rc_err(198, format!("invalid startvalues({inner})")))
}

fn parse_display_opts(opts: &[String]) -> (bool, bool, bool, bool, bool, Option<f64>) {
    let mut noheader = false;
    let mut notable = false;
    let mut estmetric = false;
    let mut coeflegend = false;
    let mut noci = false;
    let mut level = None;
    for opt in opts {
        let low = opt.to_ascii_lowercase();
        if low == "noheader" || low == "nohead" {
            noheader = true;
        } else if low == "notable" || low == "notab" {
            notable = true;
        } else if low == "estmetric" || low == "estm" || low == "est" {
            estmetric = true;
        } else if low == "coeflegend" || low == "coefl" {
            coeflegend = true;
        } else if low == "noci" {
            noci = true;
        } else if let Some(inner) = parse_paren_option(opt, &["level", "lev"]) {
            if let Ok(lv) = inner.trim().parse::<f64>() {
                level = Some(lv);
            }
        }
    }
    (noheader, notable, estmetric, coeflegend, noci, level)
}

fn parse_opt_cformat(opts: &[String]) -> Option<String> {
    for opt in opts {
        if let Some(s) = parse_paren_option(opt, &["cformat", "cfmt"]) {
            return Some(s);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Table printers (Stata 19 layout)
// ---------------------------------------------------------------------------

fn parse_irt_item_filter(model: &IrtFittedModel, main: &str) -> Result<Option<Vec<String>>, String> {
    if main.trim().is_empty() {
        return Ok(None);
    }
    let mut list = Vec::new();
    for tok in split_names(main) {
        if let Some((a, b)) = tok.split_once('-') {
            if !a.is_empty() && !b.is_empty() {
                let ia = model
                    .items
                    .iter()
                    .position(|it| it.name == a)
                    .ok_or_else(|| rc_err(111, format!("variable {a} not found in model")))?;
                let ib = model
                    .items
                    .iter()
                    .position(|it| it.name == b)
                    .ok_or_else(|| rc_err(111, format!("variable {b} not found in model")))?;
                let (lo, hi) = if ia <= ib { (ia, ib) } else { (ib, ia) };
                for it in &model.items[lo..=hi] {
                    if !list.contains(&it.name) {
                        list.push(it.name.clone());
                    }
                }
                continue;
            }
        }
        if tok.contains('*') || tok.contains('?') {
            let mut matched = false;
            for it in &model.items {
                if glob_match(&tok, &it.name) {
                    matched = true;
                    if !list.contains(&it.name) {
                        list.push(it.name.clone());
                    }
                }
            }
            if !matched {
                return Err(rc_err(111, format!("no items match '{tok}'")));
            }
        } else {
            if !model.items.iter().any(|it| it.name == tok) {
                return Err(rc_err(111, format!("variable {tok} not found in model")));
            }
            if !list.contains(&tok) {
                list.push(tok);
            }
        }
    }
    Ok(Some(list))
}

#[allow(clippy::too_many_arguments)]
fn print_irt_table(
    model: &IrtFittedModel,
    noheader: bool,
    notable: bool,
    estmetric: bool,
    coeflegend: bool,
    noci: bool,
    level: f64,
    cformat: Option<&str>,
) {
    let df_r = model.df_r.map(|d| d as f64).filter(|&d| d > 0.0);
    let alpha = (1.0 - level / 100.0).clamp(1e-6, 0.999999);
    let crit = match df_r {
        Some(df) => t_inv_cdf(1.0 - alpha / 2.0, df),
        None => normal_inv_cdf(1.0 - alpha / 2.0),
    };
    let (stat_lbl, p_lbl) = if df_r.is_some() { ("t", "P>|t|") } else { ("z", "P>|z|") };
    let lv_disp = if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level}")
    };

    if !noheader {
        let n_str = fmt_int_commas(model.n_obs);
        println!("{:<48} Number of obs = {:>6}", model.title, n_str);
        if let (Some(nst), Some(npu), Some(dfr)) = (model.n_strata, model.n_psu, model.df_r) {
            println!("Number of strata = {nst:<29} Number of PSUs = {npu:>5}");
            println!("Design df        = {dfr:<6}");
        }
        println!("Log likelihood = {:<12}", fmt_g_prec(model.ll, 8));
        if estmetric && !model.constraint_lines.is_empty() {
            for (idx, line) in model.constraint_lines.iter().enumerate() {
                println!(" ({:>2})  {line}", idx + 1);
            }
        }
    }
    if notable {
        return;
    }

    if estmetric {
        let p = model.slots.len();
        for g in 0..model.n_groups {
            if model.groupvar.is_some() {
                println!("Group: {:<40} Number of obs = {:>6}", model.group_labels[g], fmt_int_commas(model.n_group_obs[g]));
            }
            if coeflegend {
                println!("{:>12}    {:>11}  Legend", "", "Coefficient");
                println!("{:-<70}", "");
            } else if noci {
                println!("{:>12}   Coefficient  Std. err.      {stat_lbl}    {p_lbl}", "");
                println!("{:-<59}", "");
            } else {
                println!("{:>12}   Coefficient  Std. err.      {stat_lbl}    {p_lbl}     [{lv_disp}% conf. interval]", "");
                println!("{:-<79}", "");
            }
            let mut prev_eq = String::new();
            for s in 0..p {
                let sl = &model.slots[s];
                if sl.group_idx != Some(g) {
                    continue;
                }
                let is_latent = sl.eq == "/" && (sl.name.starts_with("mean(Theta)") || sl.name.starts_with("var(Theta)"));
                if is_latent {
                    let lbl = if sl.name.starts_with("mean(Theta)") { "mean(Theta)" } else { "var(Theta)" };
                    let b = model.eb[s];
                    let vdiag = model.ev[s * p + s];
                    let se = if vdiag > 0.0 && vdiag.is_finite() { vdiag.sqrt() } else { 0.0 };
                    let is_var = sl.is_ln_var;
                    if g == 0 {
                        let tag = if is_var { "(constrained)" } else { "(omitted)" };
                        println!("{lbl:>12}  {}  {tag}", fmt_g(b, 11));
                    } else {
                        print_coef_row(lbl, b, se, is_var, is_var, false, false, crit, df_r, noci, coeflegend, &format!("[/]{}", sl.name), cformat);
                    }
                    continue;
                }
                if sl.eq != prev_eq {
                    println!("{}", sl.eq);
                    prev_eq = sl.eq.clone();
                }
                let disp_name = if sl.eq == "/" {
                    sl.name.split_once('#').map(|(head, _)| head).unwrap_or(sl.name.as_str())
                } else if sl.name.contains("c.Theta") || sl.name == "Theta" {
                    "Theta"
                } else {
                    "_cons"
                };
                let b = model.eb[s];
                let vdiag = model.ev[s * p + s];
                let se = if vdiag > 0.0 && vdiag.is_finite() { vdiag.sqrt() } else { 0.0 };
                let is_fixed = matches!(sl.state, SlotState::Fixed(_));
                print_coef_row(disp_name, b, se, false, false, is_fixed, false, crit, df_r, noci, coeflegend, &format!("[{}]{}", sl.eq, sl.name), cformat);
            }
            println!("{:-<79}", "");
        }
        return;
    }

    // Standard IRT metric table
    for g in 0..model.n_groups {
        if model.groupvar.is_some() {
            println!("Group: {}", model.group_labels[g]);
        }
        if coeflegend {
            println!("{:>12}    {:>11}  Legend", "", "Coefficient");
            println!("{:-<70}", "");
        } else if noci {
            println!("{:>12}   Coefficient  Std. err.      {stat_lbl}    {p_lbl}", "");
            println!("{:-<59}", "");
        } else {
            println!("{:>12}   Coefficient  Std. err.      {stat_lbl}    {p_lbl}     [{lv_disp}% conf. interval]", "");
            println!("{:-<79}", "");
        }

        let g_rows: Vec<&IrtReportRow> = model.irt_rows.iter().filter(|r| r.group_idx == g).collect();
        // Print shared Discrim first for pure 1PL / PCM / RSM (non-hybrid)
        if !model.is_hybrid && matches!(model.eq_models[0], IrtModelKind::OnePl | IrtModelKind::Pcm | IrtModelKind::Rsm) {
            if let Some(dr) = g_rows.iter().find(|r| r.param_kind == IrtParamKind::Discrim) {
                print_coef_row("Discrim", dr.value, dr.se, false, false, dr.is_constrained, false, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", dr.coef_eq, dr.coef_name), cformat);
                println!();
            }
        }

        let mut prev_eq = usize::MAX;
        let mut prev_item: Option<usize> = None;
        let mut printed_diff_header_for: Option<(usize, usize)> = None;
        let mut printed_disc_header_for: Option<(usize, usize)> = None;

        for r in &g_rows {
            if r.param_kind == IrtParamKind::MeanTheta || r.param_kind == IrtParamKind::VarTheta {
                continue;
            }
            if !model.is_hybrid && matches!(model.eq_models[0], IrtModelKind::OnePl | IrtModelKind::Pcm | IrtModelKind::Rsm) && r.param_kind == IrtParamKind::Discrim {
                continue;
            }
            if !model.is_hybrid && model.eq_models[0] == IrtModelKind::ThreePl && !model.eq_sepguess[0] && r.param_kind == IrtParamKind::Guess {
                continue;
            }

            if model.is_hybrid && r.eq_idx != prev_eq {
                if let Some(m) = model.eq_models.get(r.eq_idx) {
                    println!("{}", m.as_str());
                }
                prev_eq = r.eq_idx;
                prev_item = None;
            }

            if r.item_idx != prev_item {
                if !r.item_name.is_empty() {
                    println!("{}", r.item_name);
                }
                prev_item = r.item_idx;
                printed_diff_header_for = None;
                printed_disc_header_for = None;
            }

            let is_nrm = r.model == Some(IrtModelKind::Nrm);
            let is_multi_diff = matches!(r.model, Some(IrtModelKind::Grm | IrtModelKind::Nrm | IrtModelKind::Pcm | IrtModelKind::Gpcm | IrtModelKind::Rsm));

            if is_nrm && r.param_kind == IrtParamKind::Discrim {
                let key = (r.eq_idx, r.item_idx.unwrap_or(0));
                if printed_disc_header_for != Some(key) {
                    println!("Discrim");
                    printed_disc_header_for = Some(key);
                }
            }
            if is_multi_diff && r.param_kind == IrtParamKind::Diff {
                let key = (r.eq_idx, r.item_idx.unwrap_or(0));
                if printed_diff_header_for != Some(key) {
                    println!("Diff");
                    printed_diff_header_for = Some(key);
                }
            }
            print_coef_row(&r.label, r.value, r.se, r.omit_z, r.is_var, r.is_constrained, r.is_omitted, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", r.coef_eq, r.coef_name), cformat);
        }

        // Trailing shared Guess for pure 3PL without sepguessing
        if !model.is_hybrid && model.eq_models[0] == IrtModelKind::ThreePl && !model.eq_sepguess[0] {
            if let Some(gr) = g_rows.iter().find(|r| r.param_kind == IrtParamKind::Guess) {
                println!();
                print_coef_row("Guess", gr.value, gr.se, true, false, gr.is_constrained, false, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", gr.coef_eq, gr.coef_name), cformat);
            }
        }

        // Latent mean & variance for group models
        if model.groupvar.is_some() {
            println!();
            for r in g_rows.iter().filter(|r| r.param_kind == IrtParamKind::MeanTheta || r.param_kind == IrtParamKind::VarTheta) {
                print_coef_row(&r.label, r.value, r.se, r.omit_z, r.is_var, r.is_constrained, r.is_omitted, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", r.coef_eq, r.coef_name), cformat);
            }
        }
        println!("{:-<79}", "");
    }
}

#[allow(clippy::too_many_arguments)]
fn print_coef_row(
    label: &str,
    b: f64,
    se: f64,
    omit_z: bool,
    is_var: bool,
    is_constrained: bool,
    is_omitted: bool,
    crit: f64,
    df_r: Option<f64>,
    noci: bool,
    coeflegend: bool,
    legend: &str,
    cformat: Option<&str>,
) {
    let b_str = if let Some(cf) = cformat {
        fmt_with_pct_fmt(b, cf, 6, 11)
    } else {
        fmt_g(b, 11)
    };
    if coeflegend {
        println!("{label:>12}   {b_str}  {legend}");
        return;
    }
    if is_omitted {
        println!("{label:>12}   {b_str}  (omitted)");
        return;
    }
    if is_constrained {
        println!("{label:>12}   {b_str}  (constrained)");
        return;
    }
    let se_str = if se > 0.0 && se.is_finite() { fmt_g(se, 10) } else { format!("{:>10}", ".") };
    let (z_str, p_str) = if !omit_z && se > 0.0 && b.is_finite() {
        let stat = b / se;
        let p = match df_r {
            Some(df) => t_two_sided_p(stat.abs(), df),
            None => 2.0 * (1.0 - normal_cdf(stat.abs())),
        };
        (format!("{stat:>7.2}"), format!("{p:>8.3}"))
    } else {
        ("       ".to_string(), "        ".to_string())
    };
    if noci {
        println!("{label:>12}   {b_str} {se_str} {z_str} {p_str}");
    } else {
        let (lo, hi) = if se > 0.0 && b.is_finite() {
            if is_var && b > 0.0 {
                let s = se / b;
                (b * (-crit * s).exp(), b * (crit * s).exp())
            } else {
                (b - crit * se, b + crit * se)
            }
        } else {
            (f64::NAN, f64::NAN)
        };
        println!("{label:>12}   {b_str} {se_str} {z_str} {p_str}   {}  {}", fmt_g(lo, 11), fmt_g(hi, 11));
    }
}

// ---------------------------------------------------------------------------
// Interpreter methods
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn active_irt(&self) -> Option<&IrtFittedModel> {
        let is_irt = matches!(self.e_results.get("cmd2"), Some(Cell::String(c)) if c == "irt");
        let is_resamp = matches!(
            self.e_results.get("prefix"),
            Some(Cell::String(p)) if matches!(p.as_str(), "bootstrap" | "jackknife")
        ) || matches!(
            self.e_results.get("vce"),
            Some(Cell::String(v)) if matches!(v.as_str(), "bootstrap" | "jackknife")
        );
        if is_irt && !is_resamp {
            self.last_irt.as_ref()
        } else {
            None
        }
    }

    pub(super) fn exec_irt(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Replay mode: bare `irt` or `irt, options`
        if trimmed.is_empty() || trimmed.starts_with(',') {
            let opts_str = trimmed.strip_prefix(',').unwrap_or("");
            let opts = split_option_tokens(opts_str);
            let (noheader, notable, estmetric, coeflegend, noci, lv_opt) = parse_display_opts(&opts);
            let cformat = parse_opt_cformat(&opts);
            let model = self
                .active_irt()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let level = lv_opt.unwrap_or(self.level);
            let df_r = model.df_r.map(|d| d as f64).filter(|&d| d > 0.0);
            if !quiet {
                print_irt_table(model, noheader, notable, estmetric, coeflegend, noci, level, cformat.as_deref());
            }
            // Refresh r(table)
            let p = model.slots.len();
            let ses: Vec<f64> = (0..p).map(|j| {
                let d = model.ev[j * p + j];
                if d > 0.0 && d.is_finite() { d.sqrt() } else { 0.0 }
            }).collect();
            let omit_z: Vec<bool> = model.slots.iter().map(|s| s.is_ln_var).collect();
            let is_var = omit_z.clone();
            let stat_row = if df_r.is_some() { "t" } else { "z" };
            let rtbl = StataMatrix {
                rows: 9,
                cols: p,
                data: build_r_table_data(&model.eb, &ses, &omit_z, &is_var, level, df_r),
                row_names: vec!["b", "se", stat_row, "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect(),
                col_names: model.slots.iter().map(|s| s.name.clone()).collect(),
                row_eqs: vec![String::new(); 9],
                col_eqs: model.slots.iter().map(|s| s.eq.clone()).collect(),
            };
            self.r_matrices.insert("table".to_string(), rtbl);
            return Ok(());
        }

        self.exec_irt_fit(rest, None, quiet)
    }

    pub(super) fn exec_irt_svy(
        &mut self,
        rest: &str,
        psu: Option<&str>,
        strata: Option<&str>,
        pweight: Option<&str>,
        subpop_mask: Option<&[bool]>,
        quiet: bool,
    ) -> Result<(), String> {
        let svy_ctx = (psu, strata, pweight, subpop_mask);
        self.exec_irt_fit(rest, Some(svy_ctx), quiet)
    }

    #[allow(clippy::type_complexity)]
    fn exec_irt_fit(
        &mut self,
        rest: &str,
        svy_ctx: Option<(Option<&str>, Option<&str>, Option<&str>, Option<&[bool]>)>,
        quiet: bool,
    ) -> Result<(), String> {
        let cmdline = format!("irt {}", rest.trim());
        // Split top-level options (comma outside parentheses)
        let (main_part, opts_str) = split_comma_outside_parens(rest);
        let opts = split_option_tokens(opts_str);

        let mut groupvar: Option<String> = None;
        let mut top_cns: Vec<IrtConstraint> = Vec::new();
        let mut listwise = false;
        let mut top_sepguess = false;
        let mut top_gsepguess = false;
        let mut intmethod = IrtIntMethod::MvagHermite;
        let mut intpoints = 7usize;
        let mut startvalues = IrtStartValues::IvLoadings { iterate: None };
        let mut noestimate = false;
        let mut dnumerical = false;
        let mut maxiter = 100usize;
        let mut tolerance = 1e-6_f64;
        let mut ltolerance = 1e-7_f64;
        let mut nrtolerance = 1e-5_f64;
        let mut log = true;
        let mut vce_mode = "oim".to_string();
        let mut vce_explicit = false;
        let mut clustvar: Option<String> = None;
        let mut from_spec: Option<String> = None;
        let (noheader, notable, estmetric, coeflegend, noci, lv_opt) = parse_display_opts(&opts);
        let cformat = parse_opt_cformat(&opts);
        let level = lv_opt.unwrap_or(self.level);

        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["group", "gr"]) {
                groupvar = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(opt, &["cns"]) {
                top_cns.extend(parse_cns_spec(&inner)?);
            } else if low == "listwise" || low == "listw" {
                listwise = true;
            } else if low == "sepguessing" || low == "sepguess" || low == "sepg" {
                top_sepguess = true;
            } else if low == "gsepguessing" || low == "gsepguess" || low == "gsepg" {
                top_gsepguess = true;
            } else if let Some(inner) = parse_paren_option(opt, &["intmethod", "intm"]) {
                intmethod = match inner.trim().to_ascii_lowercase().as_str() {
                    "mvaghermite" | "mvagh" | "mvag" => IrtIntMethod::MvagHermite,
                    "mcaghermite" | "mcagh" | "mcag" => IrtIntMethod::McagHermite,
                    "ghermite" | "gh" | "gherm" => IrtIntMethod::GHermite,
                    other => return Err(rc_err(198, format!("invalid intmethod({other})"))),
                };
            } else if let Some(inner) = parse_paren_option(opt, &["intpoints", "intp"]) {
                intpoints = inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({inner})")))?;
                if intpoints < 1 {
                    return Err(rc_err(198, "intpoints() must be >= 1"));
                }
            } else if let Some(inner) = parse_paren_option(opt, &["startvalues", "startval", "startv"]) {
                startvalues = parse_startvalues(&inner)?;
            } else if low == "noestimate" || low == "noest" {
                noestimate = true;
            } else if low == "dnumerical" || low == "dnum" {
                dnumerical = true;
            } else if let Some(inner) = parse_paren_option(opt, &["iterate", "iter"]) {
                maxiter = inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?;
            } else if let Some(inner) = parse_paren_option(opt, &["tolerance", "tol"]) {
                tolerance = inner.trim().parse::<f64>().unwrap_or(1e-6);
            } else if let Some(inner) = parse_paren_option(opt, &["ltolerance", "ltol"]) {
                ltolerance = inner.trim().parse::<f64>().unwrap_or(1e-7);
            } else if let Some(inner) = parse_paren_option(opt, &["nrtolerance", "nrtol"]) {
                nrtolerance = inner.trim().parse::<f64>().unwrap_or(1e-5);
            } else if low == "nolog" {
                log = false;
            } else if low == "log" {
                log = true;
            } else if let Some(inner) = parse_paren_option(opt, &["vce"]) {
                vce_explicit = true;
                let (vk, vr) = split_word(&inner);
                match vk.to_ascii_lowercase().as_str() {
                    "oim" => vce_mode = "oim".to_string(),
                    "robust" | "r" | "rob" => vce_mode = "robust".to_string(),
                    "cluster" | "cl" | "clu" => {
                        vce_mode = "cluster".to_string();
                        clustvar = Some(vr.trim().to_string());
                    }
                    other => return Err(rc_err(198, format!("unsupported vce({other}) for irt"))),
                }
            } else if let Some(inner) = parse_paren_option(opt, &["from"]) {
                from_spec = Some(inner);
            } else if matches!(low.as_str(), "noheader" | "nohead" | "notable" | "notab" | "estmetric" | "estm" | "est" | "coeflegend" | "coefl" | "noci" | "nopvalues" | "nolstretch" | "difficult" | "diff" | "showstep" | "hessian" | "gradient" | "trace" | "showtolerance" | "nonrtolerance")
                || parse_paren_option(opt, &["level", "lev", "cformat", "cfmt", "pformat", "pfmt", "sformat", "sfmt", "technique", "tech"]).is_some()
            {
                // Accepted display / maximization options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Parse equations: hybrid `(m1 v1) (m2 v2)` vs single-eq `model varlist`
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(198, "no data in memory"))?;
        let main_t = main_part.trim();
        let (first_tok, after_first) = split_word(main_t);
        let first_low = first_tok.to_ascii_lowercase();
        let is_hybrid: bool;
        let mut equations: Vec<IrtEquationSpec> = Vec::new();
        let remainder: String;

        if first_low == "hybrid" || main_t.starts_with('(') {
            is_hybrid = true;
            let eq_src = if first_low == "hybrid" { after_first.trim() } else { main_t };
            let (groups, rem) = extract_paren_groups(eq_src)?;
            if groups.is_empty() {
                return Err(rc_err(198, "irt hybrid requires at least one model specification"));
            }
            remainder = rem;
            for grp_str in groups {
                let (eq_main, eq_opts_s) = split_comma(&grp_str);
                let mut eq_m = eq_main.trim();
                let mut group_val: Option<f64> = None;
                if let Some((lhs, rhs)) = eq_m.split_once(':') {
                    let gv = lhs.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid group prefix '{lhs}:'")))?;
                    group_val = Some(gv);
                    eq_m = rhs.trim();
                }
                let (mk_s, items_s) = split_word(eq_m);
                let model = IrtModelKind::parse(mk_s)
                    .ok_or_else(|| rc_err(198, format!("unknown IRT model '{mk_s}'")))?;
                let items = expand_irt_varlist(ds, items_s)?;
                if items.is_empty() {
                    return Err(rc_err(198, format!("irt {mk_s}: no item variables specified")));
                }
                let mut eq_cns = top_cns.clone();
                let mut sepguess = top_sepguess;
                let mut gsepguess = top_gsepguess;
                for o in split_option_tokens(eq_opts_s) {
                    let ol = o.to_ascii_lowercase();
                    if let Some(inner) = parse_paren_option(&o, &["cns"]) {
                        eq_cns.extend(parse_cns_spec(&inner)?);
                    } else if ol == "sepguessing" || ol == "sepguess" || ol == "sepg" {
                        sepguess = true;
                    } else if ol == "gsepguessing" || ol == "gsepguess" || ol == "gsepg" {
                        gsepguess = true;
                    } else {
                        return Err(rc_err(198, format!("invalid model option '{o}'")));
                    }
                }
                equations.push(IrtEquationSpec {
                    group_value: group_val,
                    model,
                    items,
                    constraints: eq_cns,
                    sepguessing: sepguess,
                    gsepguessing: gsepguess,
                });
            }
        } else {
            is_hybrid = false;
            let model = IrtModelKind::parse(&first_low)
                .ok_or_else(|| rc_err(198, format!("unknown IRT model '{first_tok}'")))?;
            let (no_w, _) = extract_weight_clause(after_first);
            let (var_s, _) = split_qualifiers(&no_w)?;
            let items = expand_irt_varlist(ds, &var_s)?;
            if items.is_empty() {
                return Err(rc_err(198, format!("irt {first_low}: no item variables specified")));
            }
            equations.push(IrtEquationSpec {
                group_value: None,
                model,
                items,
                constraints: top_cns,
                sepguessing: top_sepguess,
                gsepguessing: top_gsepguess,
            });
            remainder = after_first.to_string();
        }

        // Parse weights & if/in qualifiers from remainder (or original main for single-eq)
        let (rem_no_w, w_opt) = extract_weight_clause(&remainder);
        let (_, qualifiers) = if is_hybrid {
            split_qualifiers(&rem_no_w)?
        } else {
            let (no_w, _) = extract_weight_clause(after_first);
            split_qualifiers(&no_w)?
        };
        let base_mask = self.selected_mask(ds, &qualifiers)?;
        let mut mask = base_mask.clone();
        let (wtype, wexp, w_col_name) = if let Some((psu_c, strata_c, pw_c, sm_opt)) = svy_ctx {
            vce_mode = "svy".to_string();
            let _ = (psu_c, strata_c);
            if let Some(sm) = sm_opt {
                for (r, &s) in sm.iter().enumerate() {
                    if !s {
                        mask[r] = false;
                    }
                }
            }
            if let Some(pw) = pw_c {
                ("pweight".to_string(), format!("= {pw}"), Some(pw.to_string()))
            } else {
                (String::new(), String::new(), None)
            }
        } else if let Some((wt, we)) = w_opt {
            (wt, format!("= {we}"), Some(we))
        } else {
            (String::new(), String::new(), None)
        };
        if wtype == "aweight" {
            return Err(rc_err(101, "aweights not allowed"));
        }
        if svy_ctx.is_none() && wtype == "pweight" {
            if !vce_explicit {
                vce_mode = "robust".to_string();
            } else if vce_mode == "oim" {
                return Err(rc_err(198, "pweight not allowed with vce(oim)"));
            }
        }

        // Unique item names in order of first appearance
        let mut item_names: Vec<String> = Vec::new();
        for eq in &equations {
            for nm in &eq.items {
                if !item_names.contains(nm) {
                    item_names.push(nm.clone());
                }
            }
        }
        let item_cols: Vec<usize> = item_names
            .iter()
            .map(|nm| ds.column_index(nm))
            .collect::<Result<Vec<_>, _>>()?;

        let g_col = match groupvar {
            Some(ref gn) => Some(ds.column_index(gn)?),
            None => None,
        };
        let c_col = match clustvar {
            Some(ref cn) => Some(ds.column_index(cn)?),
            None => None,
        };
        let w_col = match w_col_name {
            Some(ref wn) => Some(ds.column_index(wn)?),
            None => None,
        };
        let svy_strata_col = match svy_ctx.and_then(|s| s.1) {
            Some(sn) => Some(ds.column_index(sn)?),
            None => None,
        };
        let svy_psu_col = match svy_ctx.and_then(|s| s.0) {
            Some(pn) => Some(ds.column_index(pn)?),
            None => None,
        };

        // Determine distinct group values sorted ascending
        let mut group_values: Vec<f64> = Vec::new();
        let mut group_labels: Vec<String> = Vec::new();
        if let Some(gc) = g_col {
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Some(gv) = ds.rows[r][gc].as_number() {
                    if !group_values.iter().any(|&u| (u - gv).abs() < 1e-12) {
                        group_values.push(gv);
                    }
                }
            }
            group_values.sort_by(|a, b| a.total_cmp(b));
            if group_values.len() < 2 {
                return Err(rc_err(198, "group() variable must have at least 2 distinct values"));
            }
            for &gv in &group_values {
                group_labels.push(format_group_label(ds, gc, gv));
            }
        } else {
            group_values.push(0.0);
            group_labels.push(String::new());
        }

        // Gather estimation sample observations
        let total_rows = ds.row_count();
        let mut obs_rows = Vec::new();
        let mut obs_group = Vec::new();
        let mut raw_responses = Vec::new();
        let mut weights = Vec::new();
        let mut cluster_ids = if c_col.is_some() { Some(Vec::new()) } else { None };
        let mut svy_strata = if svy_strata_col.is_some() { Some(Vec::new()) } else { None };
        let mut svy_psu = if svy_psu_col.is_some() { Some(Vec::new()) } else { None };

        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let g_idx = if let Some(gc) = g_col {
                let Some(gv) = ds.rows[r][gc].as_number() else {
                    continue;
                };
                match group_values.iter().position(|&u| (u - gv).abs() < 1e-12) {
                    Some(pos) => pos,
                    None => continue,
                }
            } else {
                0
            };
            let wv = if let Some(wc) = w_col {
                let Some(w) = ds.rows[r][wc].as_number() else {
                    continue;
                };
                if wtype == "fweight" {
                    if w < 0.0 || (w - w.round()).abs() > 1e-9 {
                        return Err(rc_err(401, "may not use noninteger or negative frequency weights"));
                    }
                } else if w < 0.0 {
                    return Err(rc_err(402, "negative weights encountered"));
                }
                if w == 0.0 {
                    continue;
                }
                w
            } else {
                1.0
            };
            if let Some(cc) = c_col {
                if ds.rows[r][cc].as_number().is_none() {
                    continue;
                }
            }
            let mut resp = Vec::with_capacity(item_cols.len());
            let mut any_missing = false;
            let mut any_nonmissing = false;
            for &ic in &item_cols {
                match ds.rows[r][ic].as_number() {
                    Some(v) => {
                        any_nonmissing = true;
                        resp.push(Some(v));
                    }
                    None => {
                        any_missing = true;
                        resp.push(None);
                    }
                }
            }
            if !any_nonmissing || (listwise && any_missing) {
                continue;
            }
            obs_rows.push(r);
            obs_group.push(g_idx);
            raw_responses.push(resp);
            weights.push(wv);
            if let (Some(cc), Some(vec)) = (c_col, cluster_ids.as_mut()) {
                vec.push(ds.rows[r][cc].as_number().unwrap().round() as i64);
            }
            if let (Some(sc), Some(vec)) = (svy_strata_col, svy_strata.as_mut()) {
                vec.push(ds.rows[r][sc].as_number().unwrap_or(1.0).round() as i64);
            }
            if let (Some(pc), Some(vec)) = (svy_psu_col, svy_psu.as_mut()) {
                vec.push(ds.rows[r][pc].as_number().unwrap_or(r as f64).round() as i64);
            }
        }

        let mut svy_design_psus: Option<Vec<(i64, i64)>> = None;
        if vce_mode == "svy" {
            let mut seen_psus: BTreeSet<(i64, i64)> = BTreeSet::new();
            for (r, &sel) in base_mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Some(wc) = w_col {
                    match ds.rows[r][wc].as_number() {
                        Some(w) if w > 0.0 => {}
                        _ => continue,
                    }
                }
                let st = match svy_strata_col {
                    Some(sc) => match ds.rows[r][sc].as_number() {
                        Some(v) => v.round() as i64,
                        None => continue,
                    },
                    None => 1,
                };
                let pu = match svy_psu_col {
                    Some(pc) => match ds.rows[r][pc].as_number() {
                        Some(v) => v.round() as i64,
                        None => continue,
                    },
                    None => r as i64,
                };
                seen_psus.insert((st, pu));
            }
            svy_design_psus = Some(seen_psus.into_iter().collect());
        }

        // Parse from() spec if present
        let mut from_vec = None;
        let mut from_overrides = HashMap::new();
        if let Some(ref fs) = from_spec {
            let (fmain, fopts_str) = split_comma(fs);
            let fopts = split_option_tokens(fopts_str);
            let mut from_copy = false;
            for o in &fopts {
                let ol = o.to_ascii_lowercase();
                if ol == "copy" {
                    from_copy = true;
                } else if ol == "skip" {
                    // Unmatched columns are skipped silently.
                } else {
                    return Err(rc_err(198, format!("invalid from() option '{o}'")));
                }
            }
            let ftrim = fmain.trim();
            if ftrim.is_empty() {
                return Err(rc_err(198, "invalid from()"));
            }
            if let Some(mat) = self.matrices.get(ftrim) {
                if from_copy {
                    from_vec = Some(mat.data.clone());
                } else {
                    for (c, cn) in mat.col_names.iter().enumerate() {
                        let ce = mat.col_eqs.get(c).cloned().unwrap_or_default();
                        if let Some(&v) = mat.data.get(c) {
                            from_overrides.insert((ce, cn.clone()), v);
                        }
                    }
                }
            } else if from_copy {
                let toks: Vec<&str> = ftrim.split_whitespace().collect();
                let vals: Result<Vec<f64>, _> = toks.iter().map(|t| t.parse::<f64>()).collect();
                match vals {
                    Ok(v) if !v.is_empty() => {
                        from_vec = Some(v);
                    }
                    _ if toks.len() == 1 => {
                        return Err(rc_err(111, format!("matrix {ftrim} not found")));
                    }
                    _ => {
                        return Err(rc_err(198, format!("invalid from({fs})")));
                    }
                }
            } else {
                let toks: Vec<&str> = ftrim.split_whitespace().collect();
                if toks.len() == 1 && !toks[0].contains(':') {
                    return Err(rc_err(111, format!("matrix {ftrim} not found")));
                }
                if toks.is_empty() || !toks.len().is_multiple_of(2) {
                    return Err(rc_err(198, format!("invalid from({fs})")));
                }
                let mut idx = 0;
                while idx + 1 < toks.len() {
                    let (eq, nm) = toks[idx]
                        .split_once(':')
                        .ok_or_else(|| rc_err(198, format!("invalid from({fs})")))?;
                    let v = toks[idx + 1]
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid from({fs})")))?;
                    from_overrides.insert((eq.to_string(), nm.to_string()), v);
                    idx += 2;
                }
            }
        }

        let svy_spec = if vce_mode == "svy" {
            Some(IrtSvySpec {
                strata: svy_strata,
                psu: svy_psu,
                design_psus: svy_design_psus,
            })
        } else {
            None
        };

        let fit_opts = IrtFitOptions {
            is_hybrid,
            equations,
            groupvar: groupvar.clone(),
            group_values,
            group_labels,
            obs_group,
            listwise,
            intmethod,
            intpoints,
            startvalues,
            noestimate,
            dnumerical,
            maxiter,
            tolerance,
            ltolerance,
            nrtolerance,
            log,
            vce_mode,
            cluster_ids,
            clustvar,
            svy: svy_spec,
            weights,
            wtype,
            wexp,
            from_overrides,
            from_vec,
            item_names,
            raw_responses,
            obs_rows,
            total_rows,
            level,
            quiet,
            cmdline,
        };

        let fitted = fit_irt(&fit_opts)?;

        if !quiet {
            if noestimate {
                print_irt_table(&fitted, noheader, notable, true, true, true, level, cformat.as_deref());
            } else {
                print_irt_table(&fitted, noheader, notable, estmetric, coeflegend, noci, level, cformat.as_deref());
            }
        }

        // Populate e() and r(table)
        self.store_irt_results(fitted, level);
        Ok(())
    }

    fn store_irt_results(&mut self, fitted: IrtFittedModel, level: f64) {
        let p = fitted.slots.len();
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("N".to_string(), Cell::Number(fitted.n_obs as f64));
        self.e_results.insert("k".to_string(), Cell::Number(fitted.n_free as f64));
        self.e_results.insert("k_eq".to_string(), Cell::Number(fitted.eq_models.len() as f64));
        self.e_results.insert("k_dv".to_string(), Cell::Number(fitted.items.len() as f64));
        self.e_results.insert("k_rc".to_string(), Cell::Number(0.0));
        self.e_results.insert("k_rs".to_string(), Cell::Number(fitted.n_groups as f64));
        self.e_results.insert("irt_k_eq".to_string(), Cell::Number(fitted.eq_models.len() as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(fitted.ll));
        self.e_results.insert("N_groups".to_string(), Cell::Number(fitted.n_groups as f64));
        self.e_results.insert("n_quad".to_string(), Cell::Number(fitted.n_quad as f64));
        self.e_results.insert("rank".to_string(), Cell::Number(fitted.rank as f64));
        self.e_results.insert("ic".to_string(), Cell::Number(fitted.ic as f64));
        self.e_results.insert("rc".to_string(), Cell::Number(0.0));
        self.e_results.insert("converged".to_string(), Cell::Number(if fitted.converged { 1.0 } else { 0.0 }));
        if let Some(nc) = fitted.n_clust {
            self.e_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if fitted.vce_mode == "svy" {
            self.e_results.insert("prefix".to_string(), Cell::String("svy".to_string()));
        }
        if let Some(nst) = fitted.n_strata {
            self.e_results.insert("N_strata".to_string(), Cell::Number(nst as f64));
        }
        if let Some(npu) = fitted.n_psu {
            self.e_results.insert("N_psu".to_string(), Cell::Number(npu as f64));
        }
        if let Some(dfr) = fitted.df_r {
            self.e_results.insert("df_r".to_string(), Cell::Number(dfr as f64));
        }

        for (i, eq_m) in fitted.eq_models.iter().enumerate() {
            let idx = i + 1;
            self.e_results.insert(format!("model{idx}"), Cell::String(eq_m.as_str().to_string()));
            self.e_results.insert(format!("items{idx}"), Cell::String(fitted.eq_items[i].join(" ")));
            self.e_results.insert(format!("k_items{idx}"), Cell::Number(fitted.eq_items[i].len() as f64));
            if *eq_m == IrtModelKind::ThreePl {
                self.e_results.insert(format!("sepguess{idx}"), Cell::Number(if fitted.eq_sepguess[i] { 1.0 } else { 0.0 }));
            }
        }
        for (i, it) in fitted.items.iter().enumerate() {
            let idx = i + 1;
            if let Some(inst) = fitted.instances.iter().find(|x| x.item_idx == i) {
                self.e_results.insert(format!("family{idx}"), Cell::String(inst.model.family_str().to_string()));
                self.e_results.insert(format!("link{idx}"), Cell::String(inst.model.link_str().to_string()));
                if inst.model == IrtModelKind::Grm {
                    self.e_results.insert(format!("k_cat{idx}"), Cell::Number(it.categories.len() as f64));
                    self.e_matrices.insert(format!("cat{idx}"), StataMatrix::new(1, it.categories.len(), it.categories.clone()));
                } else if matches!(inst.model, IrtModelKind::Nrm | IrtModelKind::Pcm | IrtModelKind::Gpcm | IrtModelKind::Rsm) {
                    self.e_results.insert(format!("k_out{idx}"), Cell::Number(it.categories.len() as f64));
                    self.e_matrices.insert(format!("out{idx}"), StataMatrix::new(1, it.categories.len(), it.categories.clone()));
                }
            }
        }

        self.e_results.insert("cmd".to_string(), Cell::String("gsem".to_string()));
        self.e_results.insert("cmd2".to_string(), Cell::String("irt".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(fitted.cmdline.clone()));
        self.e_results.insert("depvar".to_string(), Cell::String(fitted.items.iter().map(|i| i.name.as_str()).collect::<Vec<_>>().join(" ")));
        self.e_results.insert("wtype".to_string(), Cell::String(fitted.wtype.clone()));
        self.e_results.insert("wexp".to_string(), Cell::String(fitted.wexp.clone()));
        self.e_results.insert("title".to_string(), Cell::String(fitted.title.clone()));
        if let Some(ref cv) = fitted.clustvar {
            self.e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        if let Some(ref gv) = fitted.groupvar {
            self.e_results.insert("groupvar".to_string(), Cell::String(gv.clone()));
        }
        self.e_results.insert("intmethod".to_string(), Cell::String(fitted.intmethod.as_str().to_string()));
        self.e_results.insert("vce".to_string(), Cell::String(fitted.vce_mode.clone()));
        self.e_results.insert("vcetype".to_string(), Cell::String(match fitted.vce_mode.as_str() {
            "robust" => "Robust",
            "cluster" => "Robust",
            "svy" => "Linearized",
            _ => "OIM",
        }.to_string()));
        self.e_results.insert("opt".to_string(), Cell::String("moptimize".to_string()));
        self.e_results.insert("which".to_string(), Cell::String("max".to_string()));
        self.e_results.insert("method".to_string(), Cell::String("ml".to_string()));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("estat_cmd".to_string(), Cell::String("irt_estat".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("irt_p".to_string()));

        let col_names: Vec<String> = fitted.slots.iter().map(|s| s.name.clone()).collect();
        let col_eqs: Vec<String> = fitted.slots.iter().map(|s| s.eq.clone()).collect();
        let eb_mat = StataMatrix {
            rows: 1,
            cols: p,
            data: fitted.eb.clone(),
            row_names: vec!["y1".to_string()],
            col_names: col_names.clone(),
            row_eqs: vec![String::new()],
            col_eqs: col_eqs.clone(),
        };
        let ev_mat = StataMatrix {
            rows: p,
            cols: p,
            data: fitted.ev.clone(),
            row_names: col_names.clone(),
            col_names: col_names.clone(),
            row_eqs: col_eqs.clone(),
            col_eqs: col_eqs.clone(),
        };
        let evm_mat = StataMatrix {
            rows: p,
            cols: p,
            data: fitted.ev_modelbased.clone(),
            row_names: col_names.clone(),
            col_names: col_names.clone(),
            row_eqs: col_eqs.clone(),
            col_eqs: col_eqs.clone(),
        };
        let pclass_mat = StataMatrix {
            rows: 1,
            cols: p,
            data: fitted.slots.iter().map(|s| s.pclass as f64).collect(),
            row_names: vec!["pclass".to_string()],
            col_names: col_names.clone(),
            row_eqs: vec![String::new()],
            col_eqs: col_eqs.clone(),
        };
        let n_vec_mat = StataMatrix {
            rows: 1,
            cols: fitted.items.len(),
            data: fitted.items.iter().map(|i| i.n_obs as f64).collect(),
            row_names: vec!["N".to_string()],
            col_names: fitted.items.iter().map(|i| i.name.clone()).collect(),
            row_eqs: vec![String::new()],
            col_eqs: vec![String::new(); fitted.items.len()],
        };
        self.e_matrices.insert("b".to_string(), eb_mat);
        self.e_matrices.insert("V".to_string(), ev_mat);
        self.e_matrices.insert("V_modelbased".to_string(), evm_mat);
        self.e_matrices.insert("b_pclass".to_string(), pclass_mat);
        self.e_matrices.insert("_N".to_string(), n_vec_mat);
        self.e_matrices.insert("groupvalue".to_string(), StataMatrix::new(1, fitted.n_groups, fitted.group_values.clone()));
        self.e_matrices.insert("nobs".to_string(), StataMatrix::new(1, fitted.n_groups, fitted.n_group_obs.iter().map(|&n| n as f64).collect()));
        if !fitted.ilog.is_empty() {
            let n_il = fitted.ilog.len().min(20);
            self.e_matrices.insert("ilog".to_string(), StataMatrix::new(1, n_il, fitted.ilog[..n_il].to_vec()));
        }
        if !fitted.gradient_free.is_empty() {
            self.e_matrices.insert("gradient".to_string(), StataMatrix::new(1, fitted.gradient_free.len(), fitted.gradient_free.clone()));
        }
        if !fitted.cns_rows.is_empty() {
            let cr = fitted.cns_rows.len();
            let cc = p + 1;
            let data: Vec<f64> = fitted.cns_rows.iter().flatten().copied().collect();
            self.e_matrices.insert("Cns".to_string(), StataMatrix::new(cr, cc, data));
        }

        // Populate _b[] and _se[] lookup maps
        let mut bm = HashMap::new();
        let mut sm = HashMap::new();
        let mut ses = Vec::with_capacity(p);
        for s in 0..p {
            let sl = &fitted.slots[s];
            let b = fitted.eb[s];
            let vd = fitted.ev[s * p + s];
            let se = if vd > 0.0 && vd.is_finite() { vd.sqrt() } else { 0.0 };
            ses.push(se);
            let full_key = format!("{}:{}", sl.eq, sl.name);
            bm.insert(full_key.clone(), b);
            sm.insert(full_key, se);
            if sl.eq == "/" {
                // Stata supports both `_b[/:c]` and `_b[/c]`
                bm.insert(format!("/{}", sl.name), b);
                sm.insert(format!("/{}", sl.name), se);
            }
            bm.entry(sl.name.clone()).or_insert(b);
            sm.entry(sl.name.clone()).or_insert(se);
        }
        self.b_coefs = Some(bm);
        self.se_coefs = Some(sm);
        self.e_sample = Some(fitted.sample_mask.clone());

        // Populate r(table)
        let omit_z: Vec<bool> = fitted.slots.iter().map(|s| s.is_ln_var).collect();
        let is_var = omit_z.clone();
        let df_r = fitted.df_r.map(|d| d as f64).filter(|&d| d > 0.0);
        let stat_row = if df_r.is_some() { "t" } else { "z" };
        let rtbl = StataMatrix {
            rows: 9,
            cols: p,
            data: build_r_table_data(&fitted.eb, &ses, &omit_z, &is_var, level, df_r),
            row_names: vec!["b", "se", stat_row, "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect(),
            col_names: col_names.clone(),
            row_eqs: vec![String::new(); 9],
            col_eqs: col_eqs.clone(),
        };
        self.r_matrices.insert("table".to_string(), rtbl);

        // Populate last_regression stub so lrtest / estat ic / estat vce / estat summarize / estimates store work!
        let vcov_2d: Vec<Vec<f64>> = (0..p).map(|i| fitted.ev[i * p..(i + 1) * p].to_vec()).collect();
        let term_names: Vec<String> = (0..p).map(|i| format!("{}:{}", col_eqs[i], col_names[i])).collect();
        let reg_stub = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: 0,
            depvar_name: fitted.items.iter().map(|i| i.name.as_str()).collect::<Vec<_>>().join(" "),
            term_names,
            terms: Vec::new(),
            coefs: fitted.eb.clone(),
            ses,
            vcov: vcov_2d,
            noconstant: true,
            sample_mask: fitted.sample_mask.clone(),
            n_obs: fitted.n_obs,
            df_m: fitted.rank,
            df_r: fitted.df_r.unwrap_or(0),
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(fitted.ll),
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: fitted.rank,
            vce: match fitted.vce_mode.as_str() {
                "robust" => VceMode::Robust,
                "cluster" => VceMode::Cluster(fitted.clustvar.clone().unwrap_or_default()),
                _ => VceMode::Ols,
            },
            n_clust: fitted.n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        let _ = level;
        self.last_regression = Some(reg_stub);
        self.last_me = None;
        self.last_irt = Some(fitted);
    }

    // -----------------------------------------------------------------------
    // estat report
    // -----------------------------------------------------------------------

    pub(super) fn exec_irt_estat_report(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let model = self
            .active_irt()
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_str) = split_comma_outside_parens(rest);
        let opts = split_option_tokens(opts_str);

        let mut sort_p: Option<(String, bool)> = None;
        let mut byparm = false;
        let mut alabel = "Discrim".to_string();
        let mut blabel = "Diff".to_string();
        let mut clabel = "Guess".to_string();
        let mut seqlabel = false;
        let mut post = false;
        let mut verbose = false;
        let mut coeflegend = false;
        let mut noci = false;
        let mut level = model.level;
        let cformat = parse_opt_cformat(&opts);

        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["sort"]) {
                let (sp, so) = split_comma(&inner);
                let desc = split_option_tokens(so).iter().any(|x| x.to_ascii_lowercase().starts_with("desc"));
                let pk = sp.trim().to_ascii_lowercase();
                if !matches!(pk.as_str(), "a" | "b" | "c") {
                    return Err(rc_err(198, format!("invalid sort({inner})")));
                }
                sort_p = Some((pk, desc));
            } else if low == "byparm" || low == "bypar" {
                byparm = true;
            } else if let Some(s) = parse_paren_option(opt, &["alabel", "alab"]) {
                alabel = strip_quotes(s.trim()).to_string();
            } else if let Some(s) = parse_paren_option(opt, &["blabel", "blab"]) {
                blabel = strip_quotes(s.trim()).to_string();
            } else if let Some(s) = parse_paren_option(opt, &["clabel", "clab"]) {
                clabel = strip_quotes(s.trim()).to_string();
            } else if low == "seqlabel" || low == "seqlab" {
                seqlabel = true;
            } else if low == "post" {
                post = true;
                verbose = true;
            } else if low == "verbose" || low == "verb" {
                verbose = true;
            } else if low == "coeflegend" || low == "coefl" {
                coeflegend = true;
            } else if low == "noci" {
                noci = true;
            } else if let Some(inner) = parse_paren_option(opt, &["level", "lev"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    level = lv;
                }
            } else if matches!(low.as_str(), "nopvalues" | "nolstretch")
                || parse_paren_option(opt, &["cformat", "cfmt", "pformat", "pfmt", "sformat", "sfmt"]).is_some()
            {
                // Accepted reporting options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Optional item subset `[varlist]` supporting names, `a-b` ranges, and `*`/`?` globs
        let filter_items = parse_irt_item_filter(&model, main)?;

        // Filter & sort rows
        let selected: Vec<IrtReportRow> = model
            .irt_rows
            .iter()
            .filter(|r| {
                if r.param_kind == IrtParamKind::MeanTheta || r.param_kind == IrtParamKind::VarTheta {
                    return true;
                }
                if let Some(ref fl) = filter_items {
                    fl.iter().any(|nm| nm == &r.item_name)
                } else {
                    true
                }
            })
            .cloned()
            .collect();

        // Build item sort order (based on group 0)
        let mut item_order: Vec<String> = model.items.iter().map(|i| i.name.clone()).collect();
        if let Some((ref pk, desc)) = sort_p {
            let key_val = |nm: &str| -> f64 {
                selected
                    .iter()
                    .find(|r| r.group_idx == 0 && r.item_name == nm)
                    .or_else(|| selected.iter().find(|r| r.item_name == nm))
                    .map(|r| match pk.as_str() {
                        "a" => r.sort_a,
                        "c" => r.sort_c,
                        _ => r.sort_b,
                    })
                    .unwrap_or(f64::NAN)
            };
            item_order.sort_by(|a, b| {
                let va = key_val(a);
                let vb = key_val(b);
                let ord = va.total_cmp(&vb);
                if desc { ord.reverse() } else { ord }
            });
        }
        let item_rank = |nm: &str| -> usize {
            item_order.iter().position(|x| x == nm).unwrap_or(usize::MAX)
        };

        // Print & collect output matrix
        let df_r = model.df_r.map(|d| d as f64).filter(|&d| d > 0.0);
        let alpha = (1.0 - level / 100.0).clamp(1e-6, 0.999999);
        let crit = match df_r {
            Some(df) => t_inv_cdf(1.0 - alpha / 2.0, df),
            None => normal_inv_cdf(1.0 - alpha / 2.0),
        };
        let (stat_lbl, p_lbl) = if df_r.is_some() { ("t", "P>|t|") } else { ("z", "P>|z|") };
        let lv_disp = if (level - level.round()).abs() < 1e-9 { format!("{}", level.round() as i64) } else { format!("{level}") };
        let is_pure_1pl = !model.is_hybrid && model.eq_models[0] == IrtModelKind::OnePl;
        let is_pure_3pl_shared = !model.is_hybrid && model.eq_models[0] == IrtModelKind::ThreePl && !model.eq_sepguess[0];
        let is_pure_pcm_rsm = !model.is_hybrid && matches!(model.eq_models[0], IrtModelKind::Pcm | IrtModelKind::Rsm);

        // Build ordered rows for r(b), r(V), r(table)
        let mut out_rows: Vec<IrtReportRow> = Vec::new();
        for g in 0..model.n_groups {
            let mut g_rows: Vec<IrtReportRow> = selected.iter().filter(|r| r.group_idx == g).cloned().collect();
            if byparm {
                g_rows.sort_by(|a, b| {
                    let ka = match a.param_kind {
                        IrtParamKind::Discrim => 0,
                        IrtParamKind::Diff => 1,
                        IrtParamKind::Guess => 2,
                        IrtParamKind::MeanTheta => 3,
                        IrtParamKind::VarTheta => 4,
                    };
                    let kb = match b.param_kind {
                        IrtParamKind::Discrim => 0,
                        IrtParamKind::Diff => 1,
                        IrtParamKind::Guess => 2,
                        IrtParamKind::MeanTheta => 3,
                        IrtParamKind::VarTheta => 4,
                    };
                    ka.cmp(&kb)
                        .then_with(|| item_rank(&a.item_name).cmp(&item_rank(&b.item_name)))
                        .then_with(|| a.cat_idx.cmp(&b.cat_idx))
                });
            } else {
                g_rows.sort_by(|a, b| {
                    let ka = if matches!(a.param_kind, IrtParamKind::MeanTheta | IrtParamKind::VarTheta) { 1 } else { 0 };
                    let kb = if matches!(b.param_kind, IrtParamKind::MeanTheta | IrtParamKind::VarTheta) { 1 } else { 0 };
                    ka.cmp(&kb)
                        .then_with(|| item_rank(&a.item_name).cmp(&item_rank(&b.item_name)))
                        .then_with(|| {
                            let pa = match a.param_kind {
                                IrtParamKind::Discrim => 0,
                                IrtParamKind::Diff => 1,
                                IrtParamKind::Guess => 2,
                                _ => 3,
                            };
                            let pb = match b.param_kind {
                                IrtParamKind::Discrim => 0,
                                IrtParamKind::Diff => 1,
                                IrtParamKind::Guess => 2,
                                _ => 3,
                            };
                            pa.cmp(&pb)
                        })
                        .then_with(|| a.cat_idx.cmp(&b.cat_idx))
                });
            }
            if !verbose && (is_pure_1pl || is_pure_pcm_rsm) {
                let mut seen_disc = false;
                let mut shared_disc: Option<IrtReportRow> = None;
                let mut rest_rows = Vec::with_capacity(g_rows.len());
                for r in g_rows {
                    if r.param_kind == IrtParamKind::Discrim {
                        if !seen_disc {
                            seen_disc = true;
                            shared_disc = Some(r);
                        }
                    } else {
                        rest_rows.push(r);
                    }
                }
                g_rows = Vec::with_capacity(rest_rows.len() + usize::from(shared_disc.is_some()));
                if let Some(dr) = shared_disc {
                    g_rows.push(dr);
                }
                g_rows.extend(rest_rows);
            }
            if !verbose && is_pure_3pl_shared {
                let mut seen_guess = false;
                let mut shared_guess: Option<IrtReportRow> = None;
                let mut item_rows = Vec::with_capacity(g_rows.len());
                let mut latent_rows = Vec::new();
                for r in g_rows {
                    if r.param_kind == IrtParamKind::Guess {
                        if !seen_guess {
                            seen_guess = true;
                            shared_guess = Some(r);
                        }
                    } else if matches!(r.param_kind, IrtParamKind::MeanTheta | IrtParamKind::VarTheta) {
                        latent_rows.push(r);
                    } else {
                        item_rows.push(r);
                    }
                }
                g_rows = item_rows;
                if let Some(gr) = shared_guess {
                    g_rows.push(gr);
                }
                g_rows.extend(latent_rows);
            }
            out_rows.extend(g_rows);
        }

        if !quiet {
            println!("{:<48} Number of obs = {:>6}", model.title, fmt_int_commas(model.n_obs));
            println!("Log likelihood = {:<12}", fmt_g_prec(model.ll, 8));
            for g in 0..model.n_groups {
                if model.groupvar.is_some() {
                    println!("Group: {}", model.group_labels[g]);
                }
                if coeflegend {
                    println!("{:>12}    {:>11}  Legend", "", "Coefficient");
                    println!("{:-<70}", "");
                } else if noci {
                    println!("{:>12}   Coefficient  Std. err.      {stat_lbl}    {p_lbl}", "");
                    println!("{:-<59}", "");
                } else {
                    println!("{:>12}   Coefficient  Std. err.      {stat_lbl}    {p_lbl}     [{lv_disp}% conf. interval]", "");
                    println!("{:-<79}", "");
                }
                let g_rows: Vec<&IrtReportRow> = out_rows.iter().filter(|r| r.group_idx == g).collect();
                if byparm {
                    let mut printed_disc_shared = false;
                    let mut printed_guess_shared = false;
                    let mut prev_kind: Option<IrtParamKind> = None;
                    for r in &g_rows {
                        if !verbose && (is_pure_1pl || is_pure_pcm_rsm) && r.param_kind == IrtParamKind::Discrim {
                            if !printed_disc_shared {
                                printed_disc_shared = true;
                                print_coef_row(&alabel, r.value, r.se, false, false, r.is_constrained, false, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", r.coef_eq, alabel), cformat.as_deref());
                            }
                            continue;
                        }
                        if !verbose && is_pure_3pl_shared && r.param_kind == IrtParamKind::Guess {
                            if !printed_guess_shared {
                                printed_guess_shared = true;
                                println!();
                                print_coef_row(&clabel, r.value, r.se, true, false, r.is_constrained, false, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", r.coef_eq, clabel), cformat.as_deref());
                            }
                            continue;
                        }
                        if prev_kind != Some(r.param_kind) {
                            match r.param_kind {
                                IrtParamKind::Discrim => println!("{alabel}"),
                                IrtParamKind::Diff => println!("{blabel}"),
                                IrtParamKind::Guess => println!("{clabel}"),
                                _ => {}
                            }
                            prev_kind = Some(r.param_kind);
                        }
                        let row_lbl = if matches!(r.param_kind, IrtParamKind::MeanTheta | IrtParamKind::VarTheta) {
                            r.label.clone()
                        } else if seqlabel && r.cat_idx.is_some() {
                            format!("{}:{}", r.item_name, r.cat_idx.unwrap())
                        } else if r.cat_idx.is_some() {
                            format!("{}:{}", r.item_name, r.label)
                        } else {
                            r.item_name.clone()
                        };
                        let pname = match r.param_kind {
                            IrtParamKind::Discrim => alabel.as_str(),
                            IrtParamKind::Diff => blabel.as_str(),
                            IrtParamKind::Guess => clabel.as_str(),
                            _ => r.coef_name.as_str(),
                        };
                        print_coef_row(&row_lbl, r.value, r.se, r.omit_z, r.is_var, r.is_constrained, r.is_omitted, crit, df_r, noci, coeflegend, &format!("_b[{}:{pname}]", r.coef_eq), cformat.as_deref());
                    }
                } else {
                    let mut printed_disc_shared = false;
                    let mut prev_item: Option<String> = None;
                    if !verbose && (is_pure_1pl || is_pure_pcm_rsm) {
                        if let Some(dr) = g_rows.iter().find(|r| r.param_kind == IrtParamKind::Discrim) {
                            printed_disc_shared = true;
                            print_coef_row(&alabel, dr.value, dr.se, false, false, dr.is_constrained, false, crit, df_r, noci, coeflegend, &format!("_b[{}:{alabel}]", dr.coef_eq), cformat.as_deref());
                            println!();
                        }
                    }
                    for r in &g_rows {
                        if !verbose && (is_pure_1pl || is_pure_pcm_rsm) && r.param_kind == IrtParamKind::Discrim && printed_disc_shared {
                            continue;
                        }
                        if !verbose && is_pure_3pl_shared && r.param_kind == IrtParamKind::Guess {
                            continue;
                        }
                        if !r.item_name.is_empty() && prev_item.as_deref() != Some(r.item_name.as_str()) {
                            println!("{}", r.item_name);
                            prev_item = Some(r.item_name.clone());
                        }
                        let row_lbl = match r.param_kind {
                            IrtParamKind::Discrim => match r.cat_idx {
                                Some(ci) if seqlabel => format!("a{ci}"),
                                Some(_) => r.label.clone(),
                                None => alabel.clone(),
                            },
                            IrtParamKind::Diff => match r.cat_idx {
                                Some(ci) if seqlabel => format!("b{ci}"),
                                Some(_) => r.label.clone(),
                                None => blabel.clone(),
                            },
                            IrtParamKind::Guess => clabel.clone(),
                            _ => r.label.clone(),
                        };
                        print_coef_row(&row_lbl, r.value, r.se, r.omit_z, r.is_var, r.is_constrained, r.is_omitted, crit, df_r, noci, coeflegend, &format!("_b[{}:{}]", r.coef_eq, row_lbl), cformat.as_deref());
                    }
                    if !verbose && is_pure_3pl_shared {
                        if let Some(gr) = g_rows.iter().find(|r| r.param_kind == IrtParamKind::Guess) {
                            println!();
                            print_coef_row(&clabel, gr.value, gr.se, true, false, gr.is_constrained, false, crit, df_r, noci, coeflegend, &format!("_b[{}:{clabel}]", gr.coef_eq), cformat.as_deref());
                        }
                    }
                }
                println!("{:-<79}", "");
            }
        }

        // Build r(b), r(V), r(b_pclass), r(table), r(level)
        let k = out_rows.len();
        let m_full = model.irt_b.len();
        let mut rb_data = Vec::with_capacity(k);
        let mut r_ses = Vec::with_capacity(k);
        let mut r_omit_z = Vec::with_capacity(k);
        let mut r_is_var = Vec::with_capacity(k);
        let mut r_eqs = Vec::with_capacity(k);
        let mut r_nms = Vec::with_capacity(k);
        let mut r_pclass = Vec::with_capacity(k);
        for r in &out_rows {
            rb_data.push(r.value);
            r_ses.push(r.se);
            r_omit_z.push(r.omit_z);
            r_is_var.push(r.is_var);
            let cname = match r.param_kind {
                IrtParamKind::Discrim => if r.cat_idx.is_some() { r.coef_name.clone() } else { alabel.clone() },
                IrtParamKind::Diff => if r.cat_idx.is_some() { r.coef_name.clone() } else { blabel.clone() },
                IrtParamKind::Guess => clabel.clone(),
                _ => r.coef_name.clone(),
            };
            r_eqs.push(r.coef_eq.clone());
            r_nms.push(cname);
            r_pclass.push(model.irt_pclass[r.irt_idx] as f64);
        }
        let mut rv_data = vec![0.0; k * k];
        for i in 0..k {
            let ri = out_rows[i].irt_idx;
            for j in 0..k {
                let rj = out_rows[j].irt_idx;
                rv_data[i * k + j] = model.irt_v[ri * m_full + rj];
            }
        }
        let rb_mat = StataMatrix {
            rows: 1,
            cols: k,
            data: rb_data.clone(),
            row_names: vec!["y1".to_string()],
            col_names: r_nms.clone(),
            row_eqs: vec![String::new()],
            col_eqs: r_eqs.clone(),
        };
        let rv_mat = StataMatrix {
            rows: k,
            cols: k,
            data: rv_data.clone(),
            row_names: r_nms.clone(),
            col_names: r_nms.clone(),
            row_eqs: r_eqs.clone(),
            col_eqs: r_eqs.clone(),
        };
        let rpc_mat = StataMatrix {
            rows: 1,
            cols: k,
            data: r_pclass,
            row_names: vec!["pclass".to_string()],
            col_names: r_nms.clone(),
            row_eqs: vec![String::new()],
            col_eqs: r_eqs.clone(),
        };
        let stat_row = if df_r.is_some() { "t" } else { "z" };
        let rtbl = StataMatrix {
            rows: 9,
            cols: k,
            data: build_r_table_data(&rb_data, &r_ses, &r_omit_z, &r_is_var, level, df_r),
            row_names: vec!["b", "se", stat_row, "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect(),
            col_names: r_nms.clone(),
            row_eqs: vec![String::new(); 9],
            col_eqs: r_eqs.clone(),
        };

        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_matrices.insert("b".to_string(), rb_mat.clone());
        self.r_matrices.insert("V".to_string(), rv_mat.clone());
        self.r_matrices.insert("b_pclass".to_string(), rpc_mat);
        self.r_matrices.insert("table".to_string(), rtbl);

        if post {
            self.post_irt_report_to_e(rb_mat, rv_mat, &r_eqs, &r_nms, &rb_data, &rv_data, &r_ses, model.n_obs, model.ll, level);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // estat greport
    // -----------------------------------------------------------------------

    pub(super) fn exec_irt_estat_greport(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let model = self
            .active_irt()
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_str) = split_comma_outside_parens(rest);
        let opts = split_option_tokens(opts_str);

        let mut sort_p: Option<(String, bool)> = None;
        let mut byparm = false;
        let mut alabel = "Discrim".to_string();
        let mut blabel = "Diff".to_string();
        let mut clabel = "Guess".to_string();
        let mut seqlabel = false;
        let mut post = false;
        let mut show_se = false;
        let mut show_t = false;
        let mut show_p = false;
        let mut b_fmt: Option<String> = None;
        let mut se_fmt: Option<String> = None;
        let mut t_fmt: Option<String> = None;
        let mut p_fmt: Option<String> = None;
        let mut parm_w = 12usize;
        let mut gr_w = 12usize;
        let mut style = "oneline".to_string();
        let mut grlabels: Option<Vec<String>> = None;
        let mut title: Option<String> = None;

        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["sort"]) {
                let (sp, so) = split_comma(&inner);
                let desc = split_option_tokens(so).iter().any(|x| x.to_ascii_lowercase().starts_with("desc"));
                let pk = sp.trim().to_ascii_lowercase();
                if !matches!(pk.as_str(), "a" | "b" | "c") {
                    return Err(rc_err(198, format!("invalid sort({inner})")));
                }
                sort_p = Some((pk, desc));
            } else if low == "byparm" || low == "bypar" {
                byparm = true;
            } else if let Some(s) = parse_paren_option(opt, &["alabel", "alab"]) {
                alabel = strip_quotes(s.trim()).to_string();
            } else if let Some(s) = parse_paren_option(opt, &["blabel", "blab"]) {
                blabel = strip_quotes(s.trim()).to_string();
            } else if let Some(s) = parse_paren_option(opt, &["clabel", "clab"]) {
                clabel = strip_quotes(s.trim()).to_string();
            } else if low == "seqlabel" || low == "seqlab" {
                seqlabel = true;
            } else if low == "post" {
                post = true;
            } else if low == "se" {
                show_se = true;
            } else if let Some(s) = parse_paren_option(opt, &["se"]) {
                show_se = true;
                let st = strip_quotes(s.trim());
                if !st.is_empty() {
                    se_fmt = Some(st.to_string());
                }
            } else if low == "t" {
                show_t = true;
            } else if let Some(s) = parse_paren_option(opt, &["t"]) {
                show_t = true;
                let st = strip_quotes(s.trim());
                if !st.is_empty() {
                    t_fmt = Some(st.to_string());
                }
            } else if low == "p" {
                show_p = true;
            } else if let Some(s) = parse_paren_option(opt, &["p"]) {
                show_p = true;
                let st = strip_quotes(s.trim());
                if !st.is_empty() {
                    p_fmt = Some(st.to_string());
                }
            } else if low == "b" {
                // Coefficients are always displayed.
            } else if let Some(s) = parse_paren_option(opt, &["b"]) {
                let st = strip_quotes(s.trim());
                if !st.is_empty() {
                    b_fmt = Some(st.to_string());
                }
            } else if let Some(s) = parse_paren_option(opt, &["parmwidth", "parmw"]) {
                parm_w = s.trim().parse::<usize>().unwrap_or(12).max(6);
            } else if let Some(s) = parse_paren_option(opt, &["grwidth", "grw"]) {
                gr_w = s.trim().parse::<usize>().unwrap_or(12).max(6);
            } else if let Some(s) = parse_paren_option(opt, &["style"]) {
                style = s.trim().to_ascii_lowercase();
            } else if let Some(s) = parse_paren_option(opt, &["grlabel", "grlab"]) {
                grlabels = Some(split_names(&s));
            } else if let Some(s) = parse_paren_option(opt, &["title", "ti"]) {
                title = Some(strip_quotes(s.trim()).to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Optional item subset `[varlist]` supporting names, `a-b` ranges, and `*`/`?` globs
        let filter_items = parse_irt_item_filter(&model, main)?;

        let headers: Vec<String> = grlabels.unwrap_or_else(|| {
            if model.groupvar.is_some() {
                model.group_labels.clone()
            } else {
                vec!["Estimate".to_string()]
            }
        });

        let mut item_order: Vec<String> = model
            .items
            .iter()
            .map(|i| i.name.clone())
            .filter(|nm| filter_items.as_ref().is_none_or(|fl| fl.contains(nm)))
            .collect();
        if let Some((ref pk, desc)) = sort_p {
            let key_val = |nm: &str| -> f64 {
                model
                    .irt_rows
                    .iter()
                    .find(|r| r.group_idx == 0 && r.item_name == nm)
                    .or_else(|| model.irt_rows.iter().find(|r| r.item_name == nm))
                    .map(|r| match pk.as_str() {
                        "a" => r.sort_a,
                        "c" => r.sort_c,
                        _ => r.sort_b,
                    })
                    .unwrap_or(f64::NAN)
            };
            item_order.sort_by(|a, b| {
                let ord = key_val(a).total_cmp(&key_val(b));
                if desc { ord.reverse() } else { ord }
            });
        }

        let sep = match style.as_str() {
            "noline" => " ",
            "columns" => " | ",
            _ => " ",
        };
        let hdr_sep = if style == "columns" { " | " } else { "  " };

        let fmt_stat = |v: Option<f64>, fmt: Option<&str>, default_dec: usize| -> String {
            match v {
                Some(x) => {
                    if let Some(f) = fmt {
                        fmt_with_pct_fmt(x, f, default_dec, gr_w)
                    } else {
                        fmt_g(x, gr_w)
                    }
                }
                None => format!("{:>gr_w$}", ""),
            }
        };

        let find_cell = |item: &str, kind: IrtParamKind, cat: Option<usize>, g: usize| -> Option<&IrtReportRow> {
            model.irt_rows.iter().find(|r| r.group_idx == g && r.item_name == item && r.param_kind == kind && r.cat_idx == cat)
        };

        let print_stat_rows = |row_lbl: &str, rows_by_g: &[Option<&IrtReportRow>]| {
            let cells: Vec<String> = rows_by_g
                .iter()
                .map(|ro| fmt_stat(ro.map(|r| r.value), b_fmt.as_deref(), 4))
                .collect();
            println!("{row_lbl:>parm_w$}{hdr_sep}{}", cells.join(sep));
            if show_se {
                let se_cells: Vec<String> = rows_by_g
                    .iter()
                    .map(|ro| fmt_stat(ro.filter(|r| r.se > 0.0).map(|r| r.se), se_fmt.as_deref(), 4))
                    .collect();
                println!("{:>parm_w$}{hdr_sep}{}", "", se_cells.join(sep));
            }
            if show_t {
                let t_cells: Vec<String> = rows_by_g
                    .iter()
                    .map(|ro| fmt_stat(ro.filter(|r| !r.omit_z && r.se > 0.0).map(|r| r.value / r.se), t_fmt.as_deref(), 2))
                    .collect();
                println!("{:>parm_w$}{hdr_sep}{}", "", t_cells.join(sep));
            }
            if show_p {
                let p_cells: Vec<String> = rows_by_g
                    .iter()
                    .map(|ro| {
                        fmt_stat(
                            ro.filter(|r| !r.omit_z && r.se > 0.0)
                                .map(|r| 2.0 * (1.0 - normal_cdf((r.value / r.se).abs()))),
                            p_fmt.as_deref(),
                            4,
                        )
                    })
                    .collect();
                println!("{:>parm_w$}{hdr_sep}{}", "", p_cells.join(sep));
            }
        };

        if !quiet {
            if let Some(ref ti) = title {
                println!("{ti}");
            }
            let h_cols: Vec<String> = headers.iter().map(|h| format!("{h:>gr_w$}")).collect();
            println!("{:>parm_w$}{hdr_sep}{}", "Parameter", h_cols.join(sep));
            let line_len = parm_w + hdr_sep.len() + headers.len() * gr_w + headers.len().saturating_sub(1) * sep.len();
            println!("{:-<line_len$}", "");

            if byparm {
                for (kind, klbl) in [(IrtParamKind::Discrim, &alabel), (IrtParamKind::Diff, &blabel), (IrtParamKind::Guess, &clabel)] {
                    let has_any = model
                        .irt_rows
                        .iter()
                        .any(|r| r.param_kind == kind && item_order.contains(&r.item_name));
                    if !has_any {
                        continue;
                    }
                    println!("{klbl}");
                    for nm in &item_order {
                        let mut cats: Vec<Option<usize>> = Vec::new();
                        for r in model.irt_rows.iter().filter(|r| r.item_name == *nm && r.param_kind == kind) {
                            if !cats.contains(&r.cat_idx) {
                                cats.push(r.cat_idx);
                            }
                        }
                        for copt in cats {
                            let rows_by_g: Vec<Option<&IrtReportRow>> = (0..model.n_groups)
                                .map(|g| find_cell(nm, kind, copt, g))
                                .collect();
                            if rows_by_g.iter().all(|r| r.is_none()) {
                                continue;
                            }
                            let row_lbl = if let Some(ci) = copt {
                                if seqlabel {
                                    format!("{nm}:{ci}")
                                } else {
                                    let lbl = rows_by_g
                                        .iter()
                                        .flatten()
                                        .next()
                                        .map(|r| r.label.as_str())
                                        .unwrap_or("");
                                    format!("{nm}:{lbl}")
                                }
                            } else {
                                nm.clone()
                            };
                            print_stat_rows(&row_lbl, &rows_by_g);
                        }
                    }
                }
            } else {
                for nm in &item_order {
                    println!("{nm}");
                    for (kind, klbl) in [(IrtParamKind::Discrim, &alabel), (IrtParamKind::Diff, &blabel), (IrtParamKind::Guess, &clabel)] {
                        let mut cats: Vec<Option<usize>> = Vec::new();
                        for r in model.irt_rows.iter().filter(|r| r.item_name == *nm && r.param_kind == kind) {
                            if !cats.contains(&r.cat_idx) {
                                cats.push(r.cat_idx);
                            }
                        }
                        for copt in cats {
                            let rows_by_g: Vec<Option<&IrtReportRow>> = (0..model.n_groups)
                                .map(|g| find_cell(nm, kind, copt, g))
                                .collect();
                            let row_lbl = match (kind, copt) {
                                (IrtParamKind::Discrim, Some(ci)) if seqlabel => format!("a{ci}"),
                                (IrtParamKind::Diff, Some(ci)) if seqlabel => format!("b{ci}"),
                                (_, Some(_)) => rows_by_g
                                    .iter()
                                    .flatten()
                                    .next()
                                    .map(|r| r.label.clone())
                                    .unwrap_or_else(|| klbl.clone()),
                                _ => klbl.clone(),
                            };
                            print_stat_rows(&row_lbl, &rows_by_g);
                        }
                    }
                }
            }

            if model.groupvar.is_some() {
                println!();
                for (kind, lbl) in [(IrtParamKind::MeanTheta, "mean(Theta)"), (IrtParamKind::VarTheta, "var(Theta)")] {
                    let rows_by_g: Vec<Option<&IrtReportRow>> = (0..model.n_groups)
                        .map(|g| model.irt_rows.iter().find(|r| r.group_idx == g && r.param_kind == kind))
                        .collect();
                    print_stat_rows(lbl, &rows_by_g);
                }
            }
            println!("{:-<line_len$}", "");
        }

        // Build filtered & sorted out_rows for r(b), r(V), r(b_pclass)
        let mut out_rows: Vec<&IrtReportRow> = Vec::new();
        for g in 0..model.n_groups {
            if byparm {
                for kind in [IrtParamKind::Discrim, IrtParamKind::Diff, IrtParamKind::Guess] {
                    for nm in &item_order {
                        for r in model
                            .irt_rows
                            .iter()
                            .filter(|r| r.group_idx == g && r.item_name == *nm && r.param_kind == kind)
                        {
                            out_rows.push(r);
                        }
                    }
                }
            } else {
                for nm in &item_order {
                    for kind in [IrtParamKind::Discrim, IrtParamKind::Diff, IrtParamKind::Guess] {
                        for r in model
                            .irt_rows
                            .iter()
                            .filter(|r| r.group_idx == g && r.item_name == *nm && r.param_kind == kind)
                        {
                            out_rows.push(r);
                        }
                    }
                }
            }
            for kind in [IrtParamKind::MeanTheta, IrtParamKind::VarTheta] {
                if let Some(r) = model
                    .irt_rows
                    .iter()
                    .find(|r| r.group_idx == g && r.param_kind == kind)
                {
                    out_rows.push(r);
                }
            }
        }

        let k = out_rows.len();
        let m_full = model.irt_b.len();
        let mut rb_data = Vec::with_capacity(k);
        let mut r_ses = Vec::with_capacity(k);
        let mut r_eqs = Vec::with_capacity(k);
        let mut r_nms = Vec::with_capacity(k);
        let mut r_pclass = Vec::with_capacity(k);
        for r in &out_rows {
            let (orig_eq, orig_nm) = &model.irt_names[r.irt_idx];
            rb_data.push(r.value);
            r_ses.push(r.se);
            let cname = match r.param_kind {
                IrtParamKind::Discrim => if r.cat_idx.is_some() { orig_nm.clone() } else { alabel.clone() },
                IrtParamKind::Diff => if r.cat_idx.is_some() { orig_nm.clone() } else { blabel.clone() },
                IrtParamKind::Guess => clabel.clone(),
                IrtParamKind::MeanTheta | IrtParamKind::VarTheta => orig_nm.clone(),
            };
            r_eqs.push(orig_eq.clone());
            r_nms.push(cname);
            r_pclass.push(model.irt_pclass[r.irt_idx] as f64);
        }
        let mut rv_data = vec![0.0; k * k];
        for i in 0..k {
            let ri = out_rows[i].irt_idx;
            for j in 0..k {
                let rj = out_rows[j].irt_idx;
                rv_data[i * k + j] = model.irt_v[ri * m_full + rj];
            }
        }
        let rb_mat = StataMatrix {
            rows: 1,
            cols: k,
            data: rb_data.clone(),
            row_names: vec!["y1".to_string()],
            col_names: r_nms.clone(),
            row_eqs: vec![String::new()],
            col_eqs: r_eqs.clone(),
        };
        let rv_mat = StataMatrix {
            rows: k,
            cols: k,
            data: rv_data.clone(),
            row_names: r_nms.clone(),
            col_names: r_nms.clone(),
            row_eqs: r_eqs.clone(),
            col_eqs: r_eqs.clone(),
        };
        let rpc_mat = StataMatrix {
            rows: 1,
            cols: k,
            data: r_pclass,
            row_names: vec!["pclass".to_string()],
            col_names: r_nms.clone(),
            row_eqs: vec![String::new()],
            col_eqs: r_eqs.clone(),
        };
        self.r_results.insert("names".to_string(), Cell::String(headers.join(" ")));
        self.r_matrices.insert("b".to_string(), rb_mat.clone());
        self.r_matrices.insert("V".to_string(), rv_mat.clone());
        self.r_matrices.insert("b_pclass".to_string(), rpc_mat);

        if post {
            self.post_irt_report_to_e(rb_mat, rv_mat, &r_eqs, &r_nms, &rb_data, &rv_data, &r_ses, model.n_obs, model.ll, model.level);
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn post_irt_report_to_e(
        &mut self,
        rb_mat: StataMatrix,
        rv_mat: StataMatrix,
        eqs: &[String],
        nms: &[String],
        b: &[f64],
        v: &[f64],
        ses: &[f64],
        n_obs: usize,
        ll: f64,
        level: f64,
    ) {
        let k = b.len();
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.remove("cmd");
        self.e_results.remove("cmd2");
        self.e_results.remove("estat_cmd");
        self.e_results.remove("predict");
        self.e_matrices.insert("b".to_string(), rb_mat);
        self.e_matrices.insert("V".to_string(), rv_mat);
        let mut bm = HashMap::new();
        let mut sm = HashMap::new();
        for i in 0..k {
            let fk = format!("{}:{}", eqs[i], nms[i]);
            bm.insert(fk.clone(), b[i]);
            sm.insert(fk, ses[i]);
            bm.entry(nms[i].clone()).or_insert(b[i]);
            sm.entry(nms[i].clone()).or_insert(ses[i]);
        }
        self.b_coefs = Some(bm);
        self.se_coefs = Some(sm);
        let vcov_2d: Vec<Vec<f64>> = (0..k).map(|i| v[i * k..(i + 1) * k].to_vec()).collect();
        let term_names: Vec<String> = (0..k).map(|i| format!("{}:{}", eqs[i], nms[i])).collect();
        let rank = ses.iter().filter(|&&s| s > 0.0 && s.is_finite()).count();
        if let Some(ref mut reg) = self.last_regression {
            reg.term_names = term_names;
            reg.coefs = b.to_vec();
            reg.ses = ses.to_vec();
            reg.vcov = vcov_2d;
            reg.rank = rank;
            reg.df_m = rank;
            reg.n_obs = n_obs;
            reg.ll = Some(ll);
            let _ = level;
        }
        self.last_irt = None;
    }

    // -----------------------------------------------------------------------
    // predict after irt
    // -----------------------------------------------------------------------

    pub(super) fn exec_irt_predict(&mut self, rest: &str) -> Result<(), String> {
        let model = self
            .active_irt()
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_str) = split_comma_outside_parens(rest);
        let (vars_part, qualifiers) = split_qualifiers(main)?;
        let raw_tokens = split_names(&vars_part);
        let (storage_type, newvar_tokens) = if let Some((first, tail)) = raw_tokens.split_first() {
            match first.to_ascii_lowercase().as_str() {
                "byte" => (VariableType::Byte, tail),
                "int" => (VariableType::Int, tail),
                "long" => (VariableType::Long, tail),
                "float" => (VariableType::Float, tail),
                "double" => (VariableType::Double, tail),
                _ => (self.default_type, raw_tokens.as_slice()),
            }
        } else {
            return Err(rc_err(198, "predict requires at least one new variable name"));
        };
        if newvar_tokens.is_empty() {
            return Err(rc_err(198, "predict requires at least one new variable name"));
        }

        let opts = split_option_tokens(opts_str);
        let mut is_latent = false;
        let mut is_scores = false;
        let mut is_xb = false;
        let mut is_marginal = false;
        let mut ctype = "ebmeans".to_string();
        let mut ebmodes = false;
        let mut se_var: Option<String> = None;
        let mut outcome_opt: Option<String> = None;
        let mut intpoints: Option<usize> = None;
        let mut maxiter = 100usize;
        let mut tol = 1e-8_f64;

        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if low == "latent" || low == "lat" {
                is_latent = true;
            } else if low == "scores" || low == "score" || low == "sc" {
                is_scores = true;
            } else if low == "xb" {
                is_xb = true;
            } else if low == "pr" || low == "p" {
                is_xb = false;
            } else if low == "marginal" || low == "marg" {
                is_marginal = true;
            } else if low == "ebmeans" || low == "ebmean" {
                ebmodes = false;
                ctype = "ebmeans".to_string();
            } else if low == "ebmodes" || low == "ebmode" {
                ebmodes = true;
                ctype = "ebmodes".to_string();
            } else if let Some(inner) = parse_paren_option(opt, &["conditional", "cond"]) {
                ctype = inner.trim().to_ascii_lowercase();
                if ctype == "ebmodes" || ctype == "ebmode" {
                    ebmodes = true;
                }
            } else if let Some(inner) = parse_paren_option(opt, &["se"]) {
                se_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(opt, &["outcome", "out"]) {
                outcome_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(opt, &["intpoints", "intp"]) {
                intpoints = inner.trim().parse::<usize>().ok();
            } else if let Some(inner) = parse_paren_option(opt, &["iterate", "iter"]) {
                maxiter = inner.trim().parse::<usize>().unwrap_or(100);
            } else if let Some(inner) = parse_paren_option(opt, &["tolerance", "tol"]) {
                tol = inner.trim().parse::<f64>().unwrap_or(1e-8);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(198, "no data in memory"))?;
        let nrows = ds.row_count();
        let sel_mask = self.selected_mask(ds, &qualifiers)?;
        let q_used = intpoints.unwrap_or(model.n_quad);

        let mut new_cols: Vec<(String, Vec<Cell>)> = Vec::new();
        let fixed_only = is_marginal || ctype.starts_with("fix");
        let need_live_resp = is_latent || is_scores || !fixed_only;

        let g_col = match model.groupvar {
            Some(ref gn) => Some(ds.column_index(gn)?),
            None => None,
        };
        let item_cols: Vec<usize> = if need_live_resp {
            model
                .items
                .iter()
                .map(|it| ds.column_index(&it.name))
                .collect::<Result<Vec<_>, _>>()?
        } else {
            Vec::new()
        };

        let mut row_group: Vec<Option<usize>> = vec![None; nrows];
        for r in 0..nrows {
            if !sel_mask[r] {
                continue;
            }
            row_group[r] = if let Some(gc) = g_col {
                ds.rows[r][gc]
                    .as_number()
                    .and_then(|gv| model.group_values.iter().position(|&u| (u - gv).abs() < 1e-12))
            } else {
                Some(0)
            };
        }

        let mut live_rows: Vec<usize> = Vec::new();
        let mut live_group: Vec<usize> = Vec::new();
        let mut live_resp: Vec<Vec<Option<usize>>> = Vec::new();
        if need_live_resp {
            let n_items = model.items.len();
            for (r, &g_opt) in row_group.iter().enumerate() {
                let Some(g) = g_opt else {
                    continue;
                };
                let mut resp = vec![None; n_items];
                let mut any_obs = false;
                for (i, &ic) in item_cols.iter().enumerate() {
                    if let Some(v) = ds.rows[r][ic].as_number() {
                        if let Some(cat_k) = model.items[i]
                            .categories
                            .iter()
                            .position(|&u| (u - v).abs() < 1e-12)
                        {
                            resp[i] = Some(cat_k);
                            if model.inst_lookup.contains_key(&(g, i)) {
                                any_obs = true;
                            }
                        }
                    }
                }
                if any_obs {
                    live_rows.push(r);
                    live_group.push(g);
                    live_resp.push(resp);
                }
            }
        }

        if is_latent {
            if newvar_tokens.len() != 1 {
                return Err(rc_err(
                    198,
                    "predict ..., latent requires one new variable name",
                ));
            }
            if !self.options.quiet {
                let mlabel = if ebmodes { "ebmodes" } else { "ebmeans" };
                println!("(option {mlabel} assumed)");
                if !ebmodes {
                    println!("(using {q_used} quadrature points)");
                }
            }
            let pred = predict_latent_for_data(
                &model,
                &live_group,
                &live_resp,
                ebmodes,
                intpoints,
                maxiter,
                tol,
            );
            let mut th_cells = vec![Cell::Missing; nrows];
            let mut se_cells = vec![Cell::Missing; nrows];
            for (k, &r) in live_rows.iter().enumerate() {
                th_cells[r] = Cell::Number(pred.theta[k]);
                se_cells[r] = Cell::Number(pred.se[k]);
            }
            new_cols.push((newvar_tokens[0].clone(), th_cells));
            if let Some(sv) = se_var {
                new_cols.push((sv, se_cells));
            }
        } else if is_scores {
            let p = model.slots.len();
            let vnames: Vec<String> = if newvar_tokens.len() == 1 && newvar_tokens[0].ends_with('*') {
                let stub = newvar_tokens[0].trim_end_matches('*');
                (1..=p).map(|i| format!("{stub}{i}")).collect()
            } else if newvar_tokens.len() != p {
                return Err(rc_err(
                    198,
                    format!(
                        "{p} variable(s) required for scores, {} specified",
                        newvar_tokens.len()
                    ),
                ));
            } else {
                newvar_tokens.to_vec()
            };
            let scores = predict_scores_for_data(&model, &live_group, &live_resp);
            for (c, vn) in vnames.into_iter().enumerate() {
                let mut cells = vec![Cell::Missing; nrows];
                for (k, &r) in live_rows.iter().enumerate() {
                    cells[r] = Cell::Number(scores[k][c]);
                }
                new_cols.push((vn, cells));
            }
        } else {
            let lat_opt = if !fixed_only {
                Some(predict_latent_for_data(
                    &model,
                    &live_group,
                    &live_resp,
                    ebmodes,
                    intpoints,
                    maxiter,
                    tol,
                ))
            } else {
                None
            };
            let (gh_x, gh_w) = gauss_hermite_standard_normal(q_used);

            // Build list of `(item_idx, cat_idx)` targets
            let targets: Vec<(usize, usize)> = if let Some(ref out_s) = outcome_opt {
                parse_outcome_target(&model, out_s, is_xb)?
            } else {
                let mut t = Vec::new();
                for (i, it) in model.items.iter().enumerate() {
                    let is_bin = model.instances.iter().any(|x| x.item_idx == i && x.model.is_binary());
                    let is_grm = model.instances.iter().any(|x| x.item_idx == i && x.model == IrtModelKind::Grm);
                    if is_bin {
                        t.push((i, 1));
                    } else if is_xb && is_grm {
                        t.push((i, 0));
                    } else {
                        for k in 0..it.categories.len() {
                            t.push((i, k));
                        }
                    }
                }
                t
            };

            let vnames: Vec<String> = if newvar_tokens.len() == 1 && newvar_tokens[0].ends_with('*') {
                let stub = newvar_tokens[0].trim_end_matches('*');
                (1..=targets.len()).map(|i| format!("{stub}{i}")).collect()
            } else if newvar_tokens.len() != targets.len() {
                return Err(rc_err(
                    198,
                    format!(
                        "{} variable(s) required, {} specified; specify stub* or outcome()",
                        targets.len(),
                        newvar_tokens.len()
                    ),
                ));
            } else {
                newvar_tokens.to_vec()
            };

            for (t_i, &(item_idx, cat_idx)) in targets.iter().enumerate() {
                let mut cells = vec![Cell::Missing; nrows];
                if fixed_only {
                    for (r, &g_opt) in row_group.iter().enumerate() {
                        let Some(g) = g_opt else {
                            continue;
                        };
                        let Some(&inst_idx) = model.inst_lookup.get(&(g, item_idx)) else {
                            continue;
                        };
                        let inst = &model.instances[inst_idx];
                        let val = if is_xb {
                            eval_instance_xb(inst, cat_idx, 0.0, &model.psi, true)
                        } else if is_marginal {
                            let mu_g = model.psi[model.group_mean_slots[g]];
                            let sd_g = (0.5 * model.psi[model.group_lnvar_slots[g]]).exp();
                            let mut acc = 0.0;
                            for (xk, wk) in gh_x.iter().zip(gh_w.iter()) {
                                let th = mu_g + sd_g * xk;
                                acc += wk * eval_instance_prob(inst, cat_idx, th, &model.psi);
                            }
                            acc
                        } else {
                            eval_instance_prob(inst, cat_idx, 0.0, &model.psi)
                        };
                        cells[r] = Cell::Number(val);
                    }
                } else {
                    let lat = lat_opt.as_ref().unwrap();
                    for (k, &r) in live_rows.iter().enumerate() {
                        let g = live_group[k];
                        let Some(&inst_idx) = model.inst_lookup.get(&(g, item_idx)) else {
                            continue;
                        };
                        let inst = &model.instances[inst_idx];
                        let th = lat.theta[k];
                        let val = if is_xb {
                            eval_instance_xb(inst, cat_idx, th, &model.psi, false)
                        } else {
                            eval_instance_prob(inst, cat_idx, th, &model.psi)
                        };
                        cells[r] = Cell::Number(val);
                    }
                }
                new_cols.push((vnames[t_i].clone(), cells));
            }
        }

        let ds_mut = self.dataset.as_mut().unwrap();
        for (vn, cells) in new_cols {
            if let Some(col) = ds_mut.variable_index(&vn) {
                for (r, c) in cells.into_iter().enumerate() {
                    ds_mut.rows[r][col] = c;
                }
            } else {
                ds_mut.add_variable(vn, storage_type, cells)?;
            }
        }
        self.data_changed = true;
        Ok(())
    }

    // -----------------------------------------------------------------------
    // irtgraph icc | tcc | iif | tif
    // -----------------------------------------------------------------------

    pub(super) fn exec_irtgraph(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let model = self
            .active_irt()
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (subcmd_raw, subrest_raw) = split_word(rest);
        let (subcmd, subrest_owned) = if let Some((s, after_c)) = subcmd_raw.split_once(',') {
            (s, format!(", {after_c} {subrest_raw}"))
        } else {
            (subcmd_raw, subrest_raw.to_string())
        };
        let sub = subcmd.to_ascii_lowercase();
        let (main_part, opts_str) = split_comma_outside_parens(&subrest_owned);
        let opts = split_option_tokens(opts_str);

        let mut range_lo = -4.0_f64;
        let mut range_hi = 4.0_f64;
        let mut range_explicit = false;
        let mut n_pts = 300usize;
        let mut data_file: Option<(String, bool)> = None;
        let mut title: Option<String> = None;
        let mut legend_off = false;
        let mut nodraw = false;
        let mut graph_name: Option<(String, bool)> = None;
        let mut saving: Option<(String, bool)> = None;
        let mut addplot_spec: Option<String> = None;
        let mut blocation = false;
        let mut plocation = false;
        let mut bcc = false;
        let mut ccc = false;
        let mut show_se = false;
        let mut thetalines: Vec<(Option<f64>, Vec<f64>)> = Vec::new();
        let mut scorelines: Vec<(Option<f64>, Vec<f64>)> = Vec::new();
        let mut global_color: Option<String> = None;
        let mut global_dash: Option<String> = None;
        let mut global_width: Option<f64> = None;
        let mut xticks_opt: Option<Vec<f64>> = None;
        let mut yticks_opt: Option<Vec<f64>> = None;

        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["range"]) {
                let nums = parse_irt_numlist(&inner);
                if nums.len() >= 2 {
                    range_lo = nums[0];
                    range_hi = nums[1];
                    range_explicit = true;
                }
            } else if let Some(inner) = parse_paren_option(opt, &["n"]) {
                n_pts = inner.trim().parse::<usize>().unwrap_or(300).max(2);
            } else if let Some(inner) = parse_paren_option(opt, &["data"]) {
                let (fp, fo) = split_comma(&inner);
                let rep = split_option_tokens(fo).iter().any(|x| x.eq_ignore_ascii_case("replace"));
                data_file = Some((strip_quotes(fp.trim()).to_string(), rep));
            } else if let Some(inner) = parse_paren_option(opt, &["title", "ti"]) {
                title = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(opt, &["legend"]) {
                if inner.trim().eq_ignore_ascii_case("off") {
                    legend_off = true;
                }
            } else if low == "nodraw" || low == "nodr" {
                nodraw = true;
            } else if let Some(inner) = parse_paren_option(opt, &["name"]) {
                let (nm, nopts) = split_comma(&inner);
                let rep = split_option_tokens(nopts).iter().any(|x| x.eq_ignore_ascii_case("replace"));
                graph_name = Some((strip_quotes(nm.trim()).to_string(), rep));
            } else if let Some(inner) = parse_paren_option(opt, &["saving"]) {
                let (fp, fo) = split_comma(&inner);
                let rep = split_option_tokens(fo).iter().any(|x| x.eq_ignore_ascii_case("replace"));
                saving = Some((strip_quotes(fp.trim()).to_string(), rep));
            } else if let Some(inner) = parse_paren_option(opt, &["addplot"]) {
                addplot_spec = Some(inner);
            } else if low == "blocation" || low == "bloc" || parse_paren_option(opt, &["blocation", "bloc"]).is_some() {
                blocation = true;
                bcc = true;
            } else if low == "plocation" || low == "ploc" || parse_paren_option(opt, &["plocation", "ploc"]).is_some() {
                plocation = true;
                bcc = true;
            } else if low == "bcc" {
                bcc = true;
            } else if low == "ccc" {
                ccc = true;
            } else if low == "se" || parse_paren_option(opt, &["se"]).is_some() {
                show_se = true;
            } else if let Some(inner) = parse_paren_option(opt, &["thetalines", "thetal"]) {
                let (lp, _) = split_comma(&inner);
                let (g_opt, nums_s) = if let Some((l, r)) = lp.split_once(':') {
                    (l.trim().parse::<f64>().ok(), r.trim())
                } else {
                    (None, lp.trim())
                };
                thetalines.push((g_opt, parse_irt_numlist(nums_s)));
            } else if let Some(inner) = parse_paren_option(opt, &["scorelines", "scorel"]) {
                let (lp, _) = split_comma(&inner);
                let (g_opt, nums_s) = if let Some((l, r)) = lp.split_once(':') {
                    (l.trim().parse::<f64>().ok(), r.trim())
                } else {
                    (None, lp.trim())
                };
                scorelines.push((g_opt, parse_irt_numlist(nums_s)));
            } else if let Some(inner) = parse_paren_option(opt, &["lcolor", "lc"]) {
                global_color = parse_stata_color(&inner);
            } else if let Some(inner) = parse_paren_option(opt, &["lpattern", "lp"]) {
                if let Some(d) = parse_stata_lpattern(&inner) {
                    global_dash = d;
                }
            } else if let Some(inner) = parse_paren_option(opt, &["lwidth", "lw"]) {
                global_width = parse_stata_lwidth(&inner);
            } else if let Some(inner) = parse_paren_option(opt, &["xlabel", "xlab"]) {
                let (lp, _) = split_comma(&inner);
                let nums = parse_irt_numlist(lp);
                if !nums.is_empty() {
                    xticks_opt = Some(nums);
                }
            } else if let Some(inner) = parse_paren_option(opt, &["ylabel", "ylab"]) {
                let (lp, _) = split_comma(&inner);
                let nums = parse_irt_numlist(lp);
                if !nums.is_empty() {
                    yticks_opt = Some(nums);
                }
            }
        }

        // Extend default range if difficulty exceeds [-4, 4] for icc
        if !range_explicit && sub == "icc" {
            for r in &model.irt_rows {
                if r.param_kind == IrtParamKind::Diff && r.value.is_finite() {
                    if r.value < range_lo && r.value > -10.0 {
                        range_lo = r.value.floor() - 0.5;
                    }
                    if r.value > range_hi && r.value < 10.0 {
                        range_hi = r.value.ceil() + 0.5;
                    }
                }
            }
        }

        let thetas: Vec<f64> = (0..n_pts)
            .map(|i| range_lo + (range_hi - range_lo) * (i as f64) / ((n_pts - 1) as f64))
            .collect();

        let mut curves: Vec<IrtCurve> = Vec::new();
        let mut droplines: Vec<IrtDropline> = Vec::new();
        let mut scatter_overlays: Vec<(Vec<f64>, Vec<f64>, String)> = Vec::new();
        let mut r_xvals: Vec<f64> = Vec::new();
        let mut r_yvals: Vec<f64> = Vec::new();
        let default_title;
        let y_title;
        let mut y2_title: Option<String> = None;
        let mut y2_curves: Vec<IrtCurve> = Vec::new();
        let mut data_cols: Vec<(String, Vec<f64>)> = vec![("theta".to_string(), thetas.clone())];

        let palette = ["#1a476f", "#90353b", "#55752f", "#e37e00", "#6e8e84", "#c10534", "#938dd2", "#cac27e", "#a0522d"];

        match sub.as_str() {
            "icc" => {
                let specs = parse_graph_item_specs(&model, main_part.trim(), blocation, plocation, bcc, ccc, &global_color, &global_dash, global_width)?;
                let mut any_bcc = bcc;
                let mut any_ccc = false;
                for sp in &specs {
                    if sp.bcc {
                        any_bcc = true;
                    }
                    let g_list: Vec<usize> = match sp.group_idx {
                        Some(g) => vec![g],
                        None => (0..model.n_groups).collect(),
                    };
                    let mut seen_sig: Vec<Vec<u64>> = Vec::new();
                    for &g in &g_list {
                        let Some(&inst_idx) = model.inst_lookup.get(&(g, sp.item_idx)) else {
                            continue;
                        };
                        let inst = &model.instances[inst_idx];
                        let item = &model.items[sp.item_idx];
                        let is_bin = inst.model.is_binary();
                        let cats_to_plot: Vec<(usize, bool)> = if let Some(c_fixed) = sp.cat_idx {
                            vec![(c_fixed, false)]
                        } else if is_bin {
                            if sp.ccc {
                                any_ccc = true;
                                vec![(0, false), (1, false)]
                            } else {
                                vec![(1, false)]
                            }
                        } else if sp.bcc {
                            (1..inst.n_cats).map(|k| (k, true)).collect()
                        } else {
                            any_ccc = true;
                            (0..inst.n_cats).map(|k| (k, false)).collect()
                        };

                        // Deduplicate identical group-invariant curves when no explicit group requested
                        if sp.group_idx.is_none() && model.n_groups > 1 {
                            let sig: Vec<u64> = inst.alpha_slots.iter().chain(&inst.beta_slots).chain(inst.gamma_slot.iter())
                                .map(|&sl| (model.psi[sl] * 1e6).round() as i64 as u64)
                                .collect();
                            if seen_sig.contains(&sig) {
                                continue;
                            }
                            seen_sig.push(sig);
                        }

                        for (cat_k, is_boundary) in cats_to_plot {
                            let ys: Vec<f64> = thetas
                                .iter()
                                .map(|&th| {
                                    if is_boundary {
                                        eval_instance_bcc(inst, cat_k, th, &model.psi)
                                    } else {
                                        eval_instance_prob(inst, cat_k, th, &model.psi)
                                    }
                                })
                                .collect();
                            let cat_lbl = format_cat(item.categories[cat_k]);
                            let g_lbl = if model.n_groups > 1 && (sp.group_idx.is_some() || !is_group_invariant(&model, sp.item_idx)) {
                                format!(", {}", model.group_labels[g])
                            } else {
                                String::new()
                            };
                            let lbl = if is_boundary {
                                if cat_k == inst.n_cats - 1 {
                                    format!("Pr({}={cat_lbl}){g_lbl}", item.name)
                                } else {
                                    format!("Pr({}>={cat_lbl}){g_lbl}", item.name)
                                }
                            } else {
                                format!("Pr({}={cat_lbl}){g_lbl}", item.name)
                            };
                            let cidx = curves.len();
                            let col = sp.color.clone().unwrap_or_else(|| palette[cidx % palette.len()].to_string());
                            curves.push(IrtCurve {
                                label: lbl,
                                xs: thetas.clone(),
                                ys: ys.clone(),
                                color: col.clone(),
                                dash: sp.dash.clone(),
                                width: sp.width.unwrap_or(2.0),
                            });
                            data_cols.push((format!("pr{cidx}_{}", item.name), ys));

                            if sp.blocation || sp.plocation {
                                let b_val = if is_bin {
                                    model.irt_rows.iter().find(|r| r.group_idx == g && r.item_idx == Some(sp.item_idx) && r.param_kind == IrtParamKind::Diff).map(|r| r.value)
                                } else if is_boundary {
                                    model.irt_rows.iter().find(|r| r.group_idx == g && r.item_idx == Some(sp.item_idx) && r.param_kind == IrtParamKind::Diff && r.cat_idx == Some(cat_k)).map(|r| r.value)
                                } else {
                                    None
                                };
                                if let Some(bv) = b_val.filter(|v| v.is_finite()) {
                                    let pv = if is_boundary {
                                        eval_instance_bcc(inst, cat_k, bv, &model.psi)
                                    } else {
                                        eval_instance_prob(inst, cat_k, bv, &model.psi)
                                    };
                                    if sp.blocation {
                                        droplines.push(IrtDropline { x0: bv, y0: 0.0, x1: bv, y1: pv, color: col.clone() });
                                        if !r_xvals.iter().any(|&x| (x - bv).abs() < 1e-6) {
                                            r_xvals.push(bv);
                                        }
                                    }
                                    if sp.plocation {
                                        droplines.push(IrtDropline { x0: range_lo, y0: pv, x1: bv, y1: pv, color: col.clone() });
                                        if !r_yvals.iter().any(|&y| (y - pv).abs() < 1e-6) {
                                            r_yvals.push(pv);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                default_title = if any_bcc && !any_ccc {
                    "Boundary characteristic curves".to_string()
                } else if any_ccc {
                    "Category characteristic curves".to_string()
                } else if curves.len() == 1 {
                    format!("Item characteristic curve for {}", curves[0].label)
                } else {
                    "Item characteristic curves".to_string()
                };
                y_title = "Probability".to_string();
            }
            "tcc" => {
                if model.instances.iter().any(|x| x.model == IrtModelKind::Nrm) && !quiet {
                    println!("Note: nominal items are treated as ordinal when computing the TCC.");
                }
                default_title = "Test characteristic curve".to_string();
                y_title = "Expected score".to_string();
                for g in 0..model.n_groups {
                    let ys: Vec<f64> = thetas
                        .iter()
                        .map(|&th| {
                            model
                                .instances
                                .iter()
                                .filter(|x| x.group_idx == g)
                                .map(|inst| eval_instance_expected_score(inst, &model.items[inst.item_idx].categories, th, &model.psi))
                                .sum()
                        })
                        .collect();
                    let col = global_color.clone().unwrap_or_else(|| palette[g % palette.len()].to_string());
                    let lbl = if model.n_groups > 1 {
                        format!("Expected score, {}", model.group_labels[g])
                    } else {
                        "Expected score".to_string()
                    };
                    curves.push(IrtCurve {
                        label: lbl,
                        xs: thetas.clone(),
                        ys: ys.clone(),
                        color: col.clone(),
                        dash: global_dash.clone(),
                        width: global_width.unwrap_or(2.0),
                    });
                    data_cols.push((format!("score{g}"), ys));

                    for (g_opt, nums) in &thetalines {
                        if g_opt.is_some_and(|gv| (gv - model.group_values[g]).abs() > 1e-12) {
                            continue;
                        }
                        for &th_v in nums {
                            let yv: f64 = model
                                .instances
                                .iter()
                                .filter(|x| x.group_idx == g)
                                .map(|inst| eval_instance_expected_score(inst, &model.items[inst.item_idx].categories, th_v, &model.psi))
                                .sum();
                            droplines.push(IrtDropline { x0: th_v, y0: 0.0, x1: th_v, y1: yv, color: "#666666".to_string() });
                            droplines.push(IrtDropline { x0: range_lo, y0: yv, x1: th_v, y1: yv, color: "#666666".to_string() });
                            r_xvals.push(th_v);
                            r_yvals.push(yv);
                        }
                    }
                    for (g_opt, nums) in &scorelines {
                        if g_opt.is_some_and(|gv| (gv - model.group_values[g]).abs() > 1e-12) {
                            continue;
                        }
                        for &sc_v in nums {
                            if let Some(th_v) = solve_tcc_theta(&model, g, sc_v) {
                                droplines.push(IrtDropline { x0: th_v, y0: 0.0, x1: th_v, y1: sc_v, color: "#666666".to_string() });
                                droplines.push(IrtDropline { x0: range_lo, y0: sc_v, x1: th_v, y1: sc_v, color: "#666666".to_string() });
                                r_xvals.push(th_v);
                                r_yvals.push(sc_v);
                            }
                        }
                    }
                }
            }
            "iif" => {
                default_title = "Item information functions".to_string();
                y_title = "Information".to_string();
                let specs = parse_graph_item_specs(&model, main_part.trim(), false, false, false, false, &global_color, &global_dash, global_width)?;
                for sp in &specs {
                    let g_list: Vec<usize> = match sp.group_idx {
                        Some(g) => vec![g],
                        None => (0..model.n_groups).collect(),
                    };
                    for &g in &g_list {
                        let Some(&inst_idx) = model.inst_lookup.get(&(g, sp.item_idx)) else {
                            continue;
                        };
                        let inst = &model.instances[inst_idx];
                        let item = &model.items[sp.item_idx];
                        let ys: Vec<f64> = thetas.iter().map(|&th| eval_instance_info(inst, th, &model.psi)).collect();
                        let cidx = curves.len();
                        let col = sp.color.clone().unwrap_or_else(|| palette[cidx % palette.len()].to_string());
                        let lbl = if model.n_groups > 1 {
                            format!("{}, {}", item.name, model.group_labels[g])
                        } else {
                            item.name.clone()
                        };
                        curves.push(IrtCurve {
                            label: lbl,
                            xs: thetas.clone(),
                            ys: ys.clone(),
                            color: col,
                            dash: sp.dash.clone(),
                            width: sp.width.unwrap_or(2.0),
                        });
                        let mut cname = if model.n_groups > 1 {
                            format!("iif{cidx}_{}", item.name)
                        } else {
                            format!("iif_{}", item.name)
                        };
                        if data_cols.iter().any(|(n, _)| n == &cname) {
                            cname = format!("iif{cidx}_{}", item.name);
                        }
                        data_cols.push((cname, ys));
                    }
                }
            }
            "tif" => {
                default_title = "Test information function".to_string();
                y_title = "Information".to_string();
                if show_se {
                    y2_title = Some("Standard error".to_string());
                }
                for g in 0..model.n_groups {
                    let prior_prec = 1.0 / model.psi[model.group_lnvar_slots[g]].exp().max(1e-12);
                    let ys: Vec<f64> = thetas
                        .iter()
                        .map(|&th| {
                            let s: f64 = model
                                .instances
                                .iter()
                                .filter(|x| x.group_idx == g)
                                .map(|inst| eval_instance_info(inst, th, &model.psi))
                                .sum();
                            prior_prec + s
                        })
                        .collect();
                    let col = global_color.clone().unwrap_or_else(|| palette[g % palette.len()].to_string());
                    let lbl = if model.n_groups > 1 {
                        format!("Test information, {}", model.group_labels[g])
                    } else {
                        "Test information".to_string()
                    };
                    curves.push(IrtCurve {
                        label: lbl,
                        xs: thetas.clone(),
                        ys: ys.clone(),
                        color: col.clone(),
                        dash: global_dash.clone(),
                        width: global_width.unwrap_or(2.0),
                    });
                    data_cols.push((format!("tif{g}"), ys.clone()));
                    if show_se {
                        let se_ys: Vec<f64> = ys.iter().map(|&v| 1.0 / v.max(1e-12).sqrt()).collect();
                        let se_color = if model.n_groups > 1 {
                            col.clone()
                        } else {
                            "#90353b".to_string()
                        };
                        y2_curves.push(IrtCurve {
                            label: if model.n_groups > 1 { format!("Standard error, {}", model.group_labels[g]) } else { "Standard error".to_string() },
                            xs: thetas.clone(),
                            ys: se_ys.clone(),
                            color: se_color,
                            dash: Some("6,3".to_string()),
                            width: 1.8,
                        });
                        data_cols.push((format!("se{g}"), se_ys));
                    }
                }
            }
            _ => return Err(rc_err(198, format!("unknown irtgraph subcommand '{subcmd}'"))),
        }

        // Parse optional addplot(scatter y x) reading from active dataset
        if let Some(ref ap) = addplot_spec {
            if let Some(ds) = self.dataset.as_ref() {
                let (ap_kind, ap_rest) = split_word(ap);
                if ap_kind.to_ascii_lowercase().starts_with("scatter") || ap_kind.to_ascii_lowercase().starts_with("line") {
                    let (vars_s, _) = split_comma(ap_rest);
                    let vs = split_names(vars_s);
                    if vs.len() >= 2 {
                        if let (Ok(yc), Ok(xc)) = (ds.column_index(&vs[0]), ds.column_index(&vs[1])) {
                            let mut xs = Vec::new();
                            let mut ys = Vec::new();
                            for row in &ds.rows {
                                if let (Some(xv), Some(yv)) = (row[xc].as_number(), row[yc].as_number()) {
                                    xs.push(xv);
                                    ys.push(yv);
                                }
                            }
                            scatter_overlays.push((xs, ys, vs[0].clone()));
                        }
                    }
                }
            }
        }

        // Save data() `.dta` file if requested
        if let Some((ref df_path, replace)) = data_file {
            let p = self.resolve_path(df_path)?;
            if p.exists() && !replace {
                return Err(rc_err(602, format!("file {} already exists", p.display())));
            }
            let n = thetas.len();
            let mut vars = Vec::new();
            for (cname, _) in &data_cols {
                vars.push(VariableMeta {
                    name: cname.chars().take(32).collect(),
                    storage_type: VariableType::Double,
                    format: "%9.0g".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
            }
            let rows: Vec<Vec<Cell>> = (0..n)
                .map(|r| data_cols.iter().map(|(_, col)| Cell::Number(col[r])).collect())
                .collect();
            let out_ds = Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: String::new(),
                timestamp: None,
                variables: vars,
                rows,
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
            };
            out_ds.to_dta(&p)?;
        }

        // Render SVG
        let final_title = title.unwrap_or(default_title);
        let svg = render_irt_svg(
            &final_title,
            "Theta",
            &y_title,
            y2_title.as_deref(),
            &curves,
            &y2_curves,
            &droplines,
            &scatter_overlays,
            range_lo,
            range_hi,
            xticks_opt.as_deref(),
            yticks_opt.as_deref(),
            !legend_off,
        );

        if let Some((ref gn, replace)) = graph_name {
            if self.named_graphs.contains_key(gn) && !replace {
                return Err(rc_err(110, format!("graph {gn} already exists")));
            }
            self.named_graphs.insert(gn.clone(), svg.clone());
        }
        if !nodraw {
            self.last_graph_svg = Some(svg.clone());
        }
        if let Some((ref sp, replace)) = saving {
            let p = self.resolve_path(sp)?;
            if p.exists() && !replace {
                return Err(rc_err(602, format!("file {} already exists", p.display())));
            }
            fs::write(&p, &svg).map_err(|e| format!("could not write {}: {e}", p.display()))?;
        }

        // Store r(xvals) and r(yvals) for icc and tcc
        if sub == "icc" || sub == "tcc" {
            let x_str = r_xvals.iter().map(|v| fmt_g_prec(*v, 7)).collect::<Vec<_>>().join(" ");
            let y_str = r_yvals.iter().map(|v| fmt_g_prec(*v, 7)).collect::<Vec<_>>().join(" ");
            self.r_results.insert("xvals".to_string(), Cell::String(x_str));
            self.r_results.insert("yvals".to_string(), Cell::String(y_str));
        }
        Ok(())
    }

    pub(super) fn exec_graph_combine(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        if self.options.allow_gui_noop {
            if !quiet { println!("[dodo] skipping GUI/graph command: graph combine"); }
            return Ok(());
        }
        let (main, opts_str) = split_comma_outside_parens(rest);
        let names = split_names(main);
        if names.is_empty() {
            return Err(rc_err(198, "graph combine requires graph names"));
        }
        let opts = split_option_tokens(opts_str);
        let mut cols: Option<usize> = None;
        let mut rows_opt: Option<usize> = None;
        let mut title: Option<String> = None;
        let mut gname: Option<(String, bool)> = None;
        let mut saving: Option<(String, bool)> = None;
        let mut xsize = 6.0_f64;
        let mut ysize = 4.0_f64;

        for opt in &opts {
            if let Some(s) = parse_paren_option(opt, &["col", "cols", "columns"]) {
                cols = s.trim().parse::<usize>().ok().filter(|&v| v > 0);
            } else if let Some(s) = parse_paren_option(opt, &["row", "rows"]) {
                rows_opt = s.trim().parse::<usize>().ok().filter(|&v| v > 0);
            } else if let Some(s) = parse_paren_option(opt, &["title", "ti"]) {
                title = Some(strip_quotes(s.trim()).to_string());
            } else if let Some(s) = parse_paren_option(opt, &["name"]) {
                let (nm, nopts) = split_comma(&s);
                let rep = split_option_tokens(nopts).iter().any(|x| x.eq_ignore_ascii_case("replace"));
                gname = Some((strip_quotes(nm.trim()).to_string(), rep));
            } else if let Some(s) = parse_paren_option(opt, &["saving"]) {
                let (fp, fo) = split_comma(&s);
                let rep = split_option_tokens(fo).iter().any(|x| x.eq_ignore_ascii_case("replace"));
                saving = Some((strip_quotes(fp.trim()).to_string(), rep));
            } else if let Some(s) = parse_paren_option(opt, &["xsize"]) {
                xsize = s.trim().parse::<f64>().unwrap_or(6.0).max(1.0);
            } else if let Some(s) = parse_paren_option(opt, &["ysize"]) {
                ysize = s.trim().parse::<f64>().unwrap_or(4.0).max(1.0);
            }
        }

        let mut panels = Vec::new();
        for nm in &names {
            if let Some(svg) = self.named_graphs.get(nm) {
                panels.push(svg.clone());
            } else {
                let p = self.resolve_path(nm)?;
                if p.exists() {
                    let s = fs::read_to_string(&p).map_err(|e| format!("could not read {}: {e}", p.display()))?;
                    panels.push(s);
                } else if self.options.allow_gui_noop {
                    if !quiet {
                        println!("[dodo] skipping missing graph in graph combine: {nm}");
                    }
                    panels.push(Self::placeholder_svg());
                } else {
                    return Err(rc_err(111, format!("graph '{nm}' not found")));
                }
            }
        }

        let k = panels.len();
        let n_cols = cols.unwrap_or_else(|| {
            if let Some(r) = rows_opt {
                k.div_ceil(r)
            } else {
                (k as f64).sqrt().ceil() as usize
            }
        });
        let n_rows = rows_opt.unwrap_or_else(|| k.div_ceil(n_cols));
        let total_w = (xsize * 100.0).round().max(300.0);
        let total_h = (ysize * 100.0).round().max(240.0);
        let title_h = if title.is_some() { 36.0 } else { 8.0 };
        let pw = total_w / (n_cols as f64);
        let ph = (total_h - title_h) / (n_rows as f64);

        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {total_w:.0} {total_h:.0}\" width=\"{total_w:.0}\" height=\"{total_h:.0}\" font-family=\"sans-serif\">\n\
             <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n"
        );
        if let Some(ref ti) = title {
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"24\" text-anchor=\"middle\" font-size=\"16\" font-weight=\"bold\" fill=\"#111111\">{}</text>\n",
                total_w / 2.0,
                xml_esc(ti)
            ));
        }
        for (idx, p_svg) in panels.iter().enumerate() {
            let r = idx / n_cols;
            let c = idx % n_cols;
            let x = (c as f64) * pw;
            let y = title_h + (r as f64) * ph;
            let vb = extract_svg_viewbox(p_svg);
            let raw_cleaned = strip_outer_svg_tag(p_svg);
            let cleaned = super::graphics_cmd::scope_svg_ids(raw_cleaned, &format!("gc{idx}_"));
            svg.push_str(&format!(
                "<svg x=\"{x:.1}\" y=\"{y:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" viewBox=\"{vb}\" preserveAspectRatio=\"xMidYMid meet\">\n{cleaned}\n</svg>\n"
            ));
        }
        svg.push_str("</svg>\n");

        if let Some((ref gn, replace)) = gname {
            if self.named_graphs.contains_key(gn) && !replace {
                return Err(rc_err(110, format!("graph {gn} already exists")));
            }
            self.named_graphs.insert(gn.clone(), svg.clone());
        }
        self.last_graph_svg = Some(svg.clone());
        if let Some((ref sp, replace)) = saving {
            let p = self.resolve_path(sp)?;
            if p.exists() && !replace {
                return Err(rc_err(602, format!("file {} already exists", p.display())));
            }
            fs::write(&p, &svg).map_err(|e| format!("could not write {}: {e}", p.display()))?;
            if !quiet {
                println!("(file {} saved)", p.display());
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // diflogistic & difmh
    // -----------------------------------------------------------------------

    pub(super) fn exec_diflogistic(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_dif_cmd(false, rest, quiet)
    }

    pub(super) fn exec_difmh(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_dif_cmd(true, rest, quiet)
    }

    fn exec_dif_cmd(&mut self, is_mh: bool, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Replay mode: bare or `, options`
        if trimmed.is_empty() || trimmed.starts_with(',') {
            let opts_str = trimmed.strip_prefix(',').unwrap_or("");
            let opts = split_option_tokens(opts_str);
            for opt in &opts {
                let allowed = parse_paren_option(opt, &["maxp", "sformat", "sfmt", "pformat", "pfmt"]).is_some()
                    || (is_mh && parse_paren_option(opt, &["oformat", "ofmt"]).is_some());
                if !allowed {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }
            let res = self
                .last_dif
                .as_ref()
                .filter(|d| d.is_mh == is_mh)
                .ok_or_else(|| rc_err(301, "last DIF results not found"))?;
            let (maxp, sfmt, pfmt, ofmt) = parse_dif_display_opts(&opts);
            if !quiet {
                print_dif_table(res, maxp, &sfmt, &pfmt, &ofmt);
            }
            return Ok(());
        }

        let cmdname = if is_mh { "difmh" } else { "diflogistic" };
        let cmdline = format!("{cmdname} {trimmed}");
        let (main_part, opts_str) = split_comma(trimmed);
        let opts = split_option_tokens(opts_str);

        let mut groupvar: Option<String> = None;
        let mut totalvar: Option<String> = None;
        let mut items_opt: Option<String> = None;
        let mut nolistwise = false;
        let mut yates = true;
        let mut level = self.level;
        let (maxp, sfmt, pfmt, ofmt) = parse_dif_display_opts(&opts);

        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if let Some(s) = parse_paren_option(opt, &["group", "gr"]) {
                groupvar = Some(s.trim().to_string());
            } else if let Some(s) = parse_paren_option(opt, &["total", "tot"]) {
                totalvar = Some(s.trim().to_string());
            } else if let Some(s) = parse_paren_option(opt, &["items", "item"]) {
                items_opt = Some(s);
            } else if low == "nolistwise" || low == "nolistw" {
                nolistwise = true;
            } else if is_mh && (low == "noyates" || low == "noyat") {
                yates = false;
            } else if is_mh && parse_paren_option(opt, &["level", "lev"]).is_some() {
                if let Some(s) = parse_paren_option(opt, &["level", "lev"]) {
                    level = s.trim().parse::<f64>().unwrap_or(self.level);
                }
            } else if parse_paren_option(opt, &["maxp", "sformat", "sfmt", "pformat", "pfmt"]).is_some()
                || (is_mh && parse_paren_option(opt, &["oformat", "ofmt"]).is_some())
            {
                // Parsed above by parse_dif_display_opts
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let groupvar = groupvar.ok_or_else(|| rc_err(198, format!("{cmdname}: option group() required")))?;
        let (no_w, w_opt) = extract_weight_clause(main_part);
        let (vars_s, qualifiers) = split_qualifiers(&no_w)?;

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(198, "no data in memory"))?;
        let all_items = expand_irt_varlist(ds, &vars_s)?;
        if all_items.is_empty() {
            return Err(rc_err(198, format!("{cmdname}: no item variables specified")));
        }
        let target_items = if let Some(ref is) = items_opt {
            expand_irt_varlist(ds, is)?
        } else {
            all_items.clone()
        };
        for nm in &target_items {
            if !all_items.contains(nm) {
                return Err(rc_err(
                    198,
                    format!("{cmdname}: item '{nm}' in items() must be in varlist"),
                ));
            }
        }

        let g_col = ds.column_index(&groupvar)?;
        let t_col = match totalvar {
            Some(ref tn) => Some(ds.column_index(tn)?),
            None => None,
        };
        let (wtype, wexp, w_col) = if let Some((wt, we)) = w_opt {
            if wt != "fweight" {
                return Err(rc_err(
                    101,
                    format!("{cmdname}: {wt}s not allowed; only fweights are allowed"),
                ));
            }
            (wt, format!("= {we}"), Some(ds.column_index(&we)?))
        } else {
            (String::new(), String::new(), None)
        };
        let all_cols: Vec<usize> = all_items.iter().map(|nm| ds.column_index(nm)).collect::<Result<Vec<_>, _>>()?;
        let tgt_cols: Vec<usize> = target_items.iter().map(|nm| ds.column_index(nm)).collect::<Result<Vec<_>, _>>()?;

        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut grp = Vec::new();
        let mut tot = Vec::new();
        let mut weights = Vec::new();
        let mut y_cols: Vec<Vec<f64>> = vec![Vec::new(); tgt_cols.len()];
        let mut item_valid_masks: Vec<Vec<bool>> = vec![Vec::new(); tgt_cols.len()];
        let mut n_total_w = 0.0;
        let mut has_g0 = false;
        let mut has_g1 = false;

        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let Some(gv) = ds.rows[r][g_col].as_number() else {
                continue;
            };
            let wv = if let Some(wc) = w_col {
                let Some(w) = ds.rows[r][wc].as_number() else { continue; };
                if w < 0.0 || (w - w.round()).abs() > 1e-9 {
                    return Err(rc_err(401, "may not use noninteger or negative frequency weights"));
                }
                if w == 0.0 { continue; }
                w
            } else {
                1.0
            };
            let any_missing_all = all_cols.iter().any(|&c| ds.rows[r][c].as_number().is_none());
            let all_missing_all = all_cols.iter().all(|&c| ds.rows[r][c].as_number().is_none());
            if all_missing_all || (!nolistwise && any_missing_all) {
                continue;
            }
            for (nm, &c) in all_items.iter().zip(all_cols.iter()) {
                if let Some(yv) = ds.rows[r][c].as_number() {
                    if (yv - 0.0).abs() > 1e-12 && (yv - 1.0).abs() > 1e-12 {
                        return Err(rc_err(
                            198,
                            format!("{cmdname}: item variable '{nm}' must take values 0 and 1"),
                        ));
                    }
                }
            }
            for (nm, &c) in target_items.iter().zip(tgt_cols.iter()) {
                if let Some(yv) = ds.rows[r][c].as_number() {
                    if (yv - 0.0).abs() > 1e-12 && (yv - 1.0).abs() > 1e-12 {
                        return Err(rc_err(
                            198,
                            format!("{cmdname}: item variable '{nm}' must take values 0 and 1"),
                        ));
                    }
                }
            }
            if (gv - 0.0).abs() <= 1e-12 {
                has_g0 = true;
            } else if (gv - 1.0).abs() <= 1e-12 {
                has_g1 = true;
            } else {
                return Err(rc_err(
                    198,
                    format!("{cmdname}: group() variable '{groupvar}' must take values 0 and 1"),
                ));
            }
            let tv = if let Some(tc) = t_col {
                let Some(t) = ds.rows[r][tc].as_number() else { continue; };
                t
            } else {
                all_cols.iter().filter_map(|&c| ds.rows[r][c].as_number()).sum()
            };
            grp.push(gv);
            tot.push(tv);
            weights.push(wv);
            n_total_w += wv;
            for (i, &ic) in tgt_cols.iter().enumerate() {
                if let Some(yv) = ds.rows[r][ic].as_number() {
                    y_cols[i].push(yv);
                    item_valid_masks[i].push(true);
                } else {
                    y_cols[i].push(0.0);
                    item_valid_masks[i].push(false);
                }
            }
        }
        if !(has_g0 && has_g1) {
            return Err(rc_err(
                198,
                format!("{cmdname}: group() variable '{groupvar}' must contain both 0 and 1"),
            ));
        }

        let res = if is_mh {
            run_difmh(
                cmdline, groupvar, totalvar, wtype, wexp, target_items,
                &y_cols, &tot, &grp, &weights, &item_valid_masks,
                n_total_w.round() as usize, yates, level,
            )?
        } else {
            run_diflogistic(
                cmdline, groupvar, totalvar, wtype, wexp, target_items,
                &y_cols, &tot, &grp, &weights, &item_valid_masks,
                n_total_w.round() as usize,
            )?
        };

        if !quiet {
            print_dif_table(&res, maxp, &sfmt, &pfmt, &ofmt);
        }

        // Store r() results
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("cmd".to_string(), Cell::String(cmdname.to_string()));
        self.r_results.insert("cmdline".to_string(), Cell::String(res.cmdline.clone()));
        self.r_results.insert("items".to_string(), Cell::String(res.item_names.join(" ")));
        self.r_results.insert("wtype".to_string(), Cell::String(res.wtype.clone()));
        self.r_results.insert("wexp".to_string(), Cell::String(res.wexp.clone()));
        self.r_results.insert("group".to_string(), Cell::String(res.groupvar.clone()));
        if let Some(ref tv) = res.totalvar {
            self.r_results.insert("total".to_string(), Cell::String(tv.clone()));
        }

        let k = res.item_names.len();
        let cols_dif = if is_mh { 5 } else { 4 };
        let dif_data: Vec<f64> = res.rows.iter().flatten().copied().collect();
        let dif_col_names = if is_mh {
            vec!["chi2", "prob", "OR", "lb", "ub"].into_iter().map(String::from).collect()
        } else {
            vec!["nu_chi2", "nu_p", "u_chi2", "u_p"].into_iter().map(String::from).collect()
        };
        let dif_mat = StataMatrix {
            rows: k,
            cols: cols_dif,
            data: dif_data,
            row_names: res.item_names.clone(),
            col_names: dif_col_names,
            row_eqs: vec![String::new(); k],
            col_eqs: vec![String::new(); cols_dif],
        };
        let n_mat = StataMatrix {
            rows: k,
            cols: 1,
            data: res.n_per_item.iter().map(|&n| n as f64).collect(),
            row_names: res.item_names.clone(),
            col_names: vec!["N".to_string()],
            row_eqs: vec![String::new(); k],
            col_eqs: vec![String::new()],
        };
        self.r_matrices.insert("dif".to_string(), dif_mat);
        self.r_matrices.insert("_N".to_string(), n_mat);

        if is_mh {
            self.r_results.insert("N".to_string(), Cell::Number(res.n_total as f64));
            self.r_results.insert("level".to_string(), Cell::Number(res.level));
            self.r_results.insert("yates".to_string(), Cell::Number(if res.yates { 1.0 } else { 0.0 }));
            let s2_mat = StataMatrix {
                rows: k,
                cols: 1,
                data: res.sigma2.clone(),
                row_names: res.item_names.clone(),
                col_names: vec!["sigma2".to_string()],
                row_eqs: vec![String::new(); k],
                col_eqs: vec![String::new()],
            };
            self.r_matrices.insert("sigma2".to_string(), s2_mat);
        }

        self.last_dif = Some(res);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Internal helpers for irtgraph, DIF display, and parsing
// ---------------------------------------------------------------------------

pub(super) fn split_comma_outside_parens(s: &str) -> (&str, &str) {
    let mut depth = 0usize;
    let mut in_q = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_q = !in_q,
            '(' if !in_q => depth += 1,
            ')' if !in_q => depth = depth.saturating_sub(1),
            ',' if !in_q && depth == 0 => return (s[..i].trim(), s[i + 1..].trim()),
            _ => {}
        }
    }
    (s.trim(), "")
}

fn parse_outcome_target(model: &IrtFittedModel, spec: &str, is_xb: bool) -> Result<Vec<(usize, usize)>, String> {
    let t = spec.trim();
    // Format: `#.item`
    if let Some((cat_s, item_s)) = t.split_once('.') {
        let item_idx = model
            .items
            .iter()
            .position(|it| it.name == item_s.trim())
            .ok_or_else(|| rc_err(111, format!("item '{item_s}' not found")))?;
        let cv = cat_s.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid outcome({spec})")))?;
        let cat_idx = model.items[item_idx]
            .categories
            .iter()
            .position(|&u| (u - cv).abs() < 1e-12)
            .ok_or_else(|| rc_err(198, format!("outcome {cat_s} not found for {item_s}")))?;
        return Ok(vec![(item_idx, cat_idx)]);
    }
    // Format: `item [#]` or `item ##`
    let (item_s, cat_rest) = split_word(t);
    let item_idx = model
        .items
        .iter()
        .position(|it| it.name == item_s)
        .ok_or_else(|| rc_err(111, format!("item '{item_s}' not found")))?;
    let cr = cat_rest.trim();
    if cr.is_empty() {
        let is_bin = model.instances.iter().any(|x| x.item_idx == item_idx && x.model.is_binary());
        let is_grm = model.instances.iter().any(|x| x.item_idx == item_idx && x.model == IrtModelKind::Grm);
        if is_bin {
            return Ok(vec![(item_idx, 1)]);
        }
        if is_xb && is_grm {
            return Ok(vec![(item_idx, 0)]);
        }
        return Ok((0..model.items[item_idx].categories.len()).map(|k| (item_idx, k)).collect());
    }
    if let Some(hash_s) = cr.strip_prefix('#') {
        let ord = hash_s.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid outcome({spec})")))?;
        if ord >= 1 && ord <= model.items[item_idx].categories.len() {
            return Ok(vec![(item_idx, ord - 1)]);
        }
        return Err(rc_err(198, format!("outcome {cr} out of range for {item_s}")));
    }
    let cv = cr.parse::<f64>().map_err(|_| rc_err(198, format!("invalid outcome({spec})")))?;
    let cat_idx = model.items[item_idx]
        .categories
        .iter()
        .position(|&u| (u - cv).abs() < 1e-12)
        .ok_or_else(|| rc_err(198, format!("outcome {cr} not found for {item_s}")))?;
    Ok(vec![(item_idx, cat_idx)])
}

struct GraphItemSpec {
    group_idx: Option<usize>,
    item_idx: usize,
    cat_idx: Option<usize>,
    blocation: bool,
    plocation: bool,
    bcc: bool,
    ccc: bool,
    color: Option<String>,
    dash: Option<String>,
    width: Option<f64>,
}

fn is_group_invariant(model: &IrtFittedModel, item_idx: usize) -> bool {
    let insts: Vec<_> = model.instances.iter().filter(|x| x.item_idx == item_idx).collect();
    if insts.len() < model.n_groups {
        return false;
    }
    let a0: Vec<f64> = insts[0]
        .alpha_slots
        .iter()
        .chain(&insts[0].beta_slots)
        .chain(insts[0].gamma_slot.iter())
        .map(|&s| model.psi[s])
        .collect();
    for inst in &insts[1..] {
        let ai: Vec<f64> = inst
            .alpha_slots
            .iter()
            .chain(&inst.beta_slots)
            .chain(inst.gamma_slot.iter())
            .map(|&s| model.psi[s])
            .collect();
        if a0.len() != ai.len() || a0.iter().zip(&ai).any(|(x, y)| (x - y).abs() > 1e-6) {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn parse_graph_item_specs(
    model: &IrtFittedModel,
    main: &str,
    g_bloc: bool,
    g_ploc: bool,
    g_bcc: bool,
    g_ccc: bool,
    g_color: &Option<String>,
    g_dash: &Option<String>,
    g_width: Option<f64>,
) -> Result<Vec<GraphItemSpec>, String> {
    let mut out = Vec::new();
    let trimmed = main.trim();
    let groups = if trimmed.starts_with('(') {
        extract_paren_groups(trimmed)?.0
    } else {
        vec![trimmed.to_string()]
    };

    for grp in groups {
        let (list_s, opt_s) = split_comma(&grp);
        let mut bloc = g_bloc;
        let mut ploc = g_ploc;
        let mut bcc = g_bcc;
        let mut ccc = g_ccc;
        let mut color = g_color.clone();
        let mut dash = g_dash.clone();
        let mut width = g_width;

        for o in split_option_tokens(opt_s) {
            let ol = o.to_ascii_lowercase();
            if ol == "blocation" || ol == "bloc" || parse_paren_option(&o, &["blocation", "bloc"]).is_some() {
                bloc = true;
                bcc = true;
            } else if ol == "plocation" || ol == "ploc" || parse_paren_option(&o, &["plocation", "ploc"]).is_some() {
                ploc = true;
                bcc = true;
            } else if ol == "bcc" {
                bcc = true;
            } else if ol == "ccc" {
                ccc = true;
            } else if let Some(s) = parse_paren_option(&o, &["lcolor", "lc"]) {
                color = parse_stata_color(&s);
            } else if let Some(s) = parse_paren_option(&o, &["lpattern", "lp"]) {
                if let Some(d) = parse_stata_lpattern(&s) {
                    dash = d;
                }
            } else if let Some(s) = parse_paren_option(&o, &["lwidth", "lw"]) {
                width = parse_stata_lwidth(&s);
            }
        }

        let lt = list_s.trim();
        if lt.is_empty() {
            for i in 0..model.items.len() {
                out.push(GraphItemSpec {
                    group_idx: None, item_idx: i, cat_idx: None,
                    blocation: bloc, plocation: ploc, bcc, ccc,
                    color: color.clone(), dash: dash.clone(), width,
                });
            }
            continue;
        }
        for tok in lt.split_whitespace() {
            let (g_opt, rest_tok) = if let Some((l, r)) = tok.split_once(':') {
                let gv = l.trim().parse::<f64>().ok();
                let gi = gv.and_then(|v| model.group_values.iter().position(|&u| (u - v).abs() < 1e-12));
                (gi, r.trim())
            } else {
                (None, tok)
            };
            let (cat_prefix, pat) = if let Some((cp, p)) = rest_tok.split_once('.') {
                (Some(cp.trim()), p.trim())
            } else {
                (None, rest_tok)
            };
            // Handle item range `q1-q4`
            let matched_items: Vec<usize> = if let Some((a, b)) = pat.split_once('-') {
                let ia = model.items.iter().position(|it| it.name == a);
                let ib = model.items.iter().position(|it| it.name == b);
                if let (Some(i0), Some(i1)) = (ia, ib) {
                    let (lo, hi) = if i0 <= i1 { (i0, i1) } else { (i1, i0) };
                    (lo..=hi).collect()
                } else {
                    Vec::new()
                }
            } else if pat.contains('*') || pat.contains('?') {
                model.items.iter().enumerate().filter(|(_, it)| glob_match(pat, &it.name)).map(|(i, _)| i).collect()
            } else {
                model.items.iter().position(|it| it.name == pat).into_iter().collect()
            };
            for i in matched_items {
                if let Some(cp) = cat_prefix {
                    if cp.eq_ignore_ascii_case("i") {
                        for k in 0..model.items[i].categories.len() {
                            out.push(GraphItemSpec {
                                group_idx: g_opt, item_idx: i, cat_idx: Some(k),
                                blocation: bloc, plocation: ploc, bcc: false, ccc: true,
                                color: color.clone(), dash: dash.clone(), width,
                            });
                        }
                    } else if let Ok(cv) = cp.parse::<f64>() {
                        if let Some(k) = model.items[i].categories.iter().position(|&u| (u - cv).abs() < 1e-12) {
                            out.push(GraphItemSpec {
                                group_idx: g_opt, item_idx: i, cat_idx: Some(k),
                                blocation: bloc, plocation: ploc, bcc: false, ccc: true,
                                color: color.clone(), dash: dash.clone(), width,
                            });
                        }
                    }
                } else {
                    out.push(GraphItemSpec {
                        group_idx: g_opt, item_idx: i, cat_idx: None,
                        blocation: bloc, plocation: ploc, bcc, ccc,
                        color: color.clone(), dash: dash.clone(), width,
                    });
                }
            }
        }
    }
    Ok(out)
}

struct IrtCurve {
    label: String,
    xs: Vec<f64>,
    ys: Vec<f64>,
    color: String,
    dash: Option<String>,
    width: f64,
}

struct IrtDropline {
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    color: String,
}

#[allow(clippy::too_many_arguments)]
fn render_irt_svg(
    title: &str,
    x_title: &str,
    y_title: &str,
    y2_title: Option<&str>,
    curves: &[IrtCurve],
    y2_curves: &[IrtCurve],
    droplines: &[IrtDropline],
    scatters: &[(Vec<f64>, Vec<f64>, String)],
    x_lo: f64,
    x_hi: f64,
    xticks: Option<&[f64]>,
    yticks: Option<&[f64]>,
    show_legend: bool,
) -> String {
    let need_legend = show_legend && (curves.len() + y2_curves.len() > 1);
    let legend_below = need_legend && y2_title.is_some();
    let legend_items: Vec<&IrtCurve> = if legend_below {
        curves.iter().chain(y2_curves.iter()).take(12).collect()
    } else {
        Vec::new()
    };
    let n_leg_rows = if legend_below { legend_items.len().div_ceil(2) } else { 0 };
    let w = 640.0_f64;
    let extra_h = if legend_below { (n_leg_rows as f64) * 18.0 + 10.0 } else { 0.0 };
    let h = 420.0_f64 + extra_h;
    let ml = 62.0_f64;
    let mr = if y2_title.is_some() { 64.0 } else if show_legend && curves.len() > 1 { 128.0 } else { 24.0 };
    let mt = 42.0_f64;
    let mb = 52.0_f64 + extra_h;
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let mut y_lo = f64::INFINITY;
    let mut y_hi = f64::NEG_INFINITY;
    for c in curves {
        for &y in &c.ys {
            if y.is_finite() {
                y_lo = y_lo.min(y);
                y_hi = y_hi.max(y);
            }
        }
    }
    for (_, ys, _) in scatters {
        for &y in ys {
            if y.is_finite() {
                y_lo = y_lo.min(y);
                y_hi = y_hi.max(y);
            }
        }
    }
    if y_title == "Probability" || !y_lo.is_finite() || y_hi <= y_lo {
        y_lo = 0.0;
        y_hi = 1.0;
    } else {
        let pad = 0.05 * (y_hi - y_lo);
        y_lo = (y_lo - pad).max(0.0);
        y_hi += pad;
    }

    let mut y2_lo = f64::INFINITY;
    let mut y2_hi = f64::NEG_INFINITY;
    for c in y2_curves {
        for &y in &c.ys {
            if y.is_finite() {
                y2_lo = y2_lo.min(y);
                y2_hi = y2_hi.max(y);
            }
        }
    }
    if y2_lo.is_finite() && y2_hi > y2_lo {
        let pad = 0.05 * (y2_hi - y2_lo);
        y2_lo = (y2_lo - pad).max(0.0);
        y2_hi += pad;
    } else {
        y2_lo = 0.0;
        y2_hi = 1.0;
    }

    let sx = |x: f64| ml + (x - x_lo) / (x_hi - x_lo).max(1e-12) * pw;
    let sy = |y: f64| mt + ph - (y - y_lo) / (y_hi - y_lo).max(1e-12) * ph;
    let sy2 = |y: f64| mt + ph - (y - y2_lo) / (y2_hi - y2_lo).max(1e-12) * ph;

    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {w:.0} {h:.0}\" width=\"{w:.0}\" height=\"{h:.0}\" font-family=\"sans-serif\">\n\
         <rect width=\"100%\" height=\"100%\" fill=\"#eaf2f3\"/>\n\
         <rect x=\"{ml:.1}\" y=\"{mt:.1}\" width=\"{pw:.1}\" height=\"{ph:.1}\" fill=\"#ffffff\" stroke=\"#cccccc\"/>\n"
    );
    if !title.is_empty() {
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"26\" text-anchor=\"middle\" font-size=\"15\" font-weight=\"bold\" fill=\"#111111\">{}</text>\n",
            w / 2.0,
            xml_esc(title)
        ));
    }

    // Axis ticks
    let xt: Vec<f64> = xticks.map(|s| s.to_vec()).unwrap_or_else(|| {
        (0..=4).map(|i| x_lo + (x_hi - x_lo) * (i as f64) / 4.0).collect()
    });
    for &xv in &xt {
        if xv >= x_lo - 1e-9 && xv <= x_hi + 1e-9 {
            let px = sx(xv);
            svg.push_str(&format!(
                "<line x1=\"{px:.1}\" y1=\"{:.1}\" x2=\"{px:.1}\" y2=\"{:.1}\" stroke=\"#222222\"/>\n\
                 <text x=\"{px:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"10\" fill=\"#222222\">{}</text>\n",
                mt + ph, mt + ph + 4.0, mt + ph + 16.0, fmt_g_prec(xv, 3)
            ));
        }
    }
    let yt: Vec<f64> = yticks.map(|s| s.to_vec()).unwrap_or_else(|| {
        (0..=4).map(|i| y_lo + (y_hi - y_lo) * (i as f64) / 4.0).collect()
    });
    for &yv in &yt {
        if yv >= y_lo - 1e-9 && yv <= y_hi + 1e-9 {
            let py = sy(yv);
            svg.push_str(&format!(
                "<line x1=\"{ml:.1}\" y1=\"{py:.1}\" x2=\"{:.1}\" y2=\"{py:.1}\" stroke=\"#e5e5e5\"/>\n\
                 <line x1=\"{:.1}\" y1=\"{py:.1}\" x2=\"{ml:.1}\" y2=\"{py:.1}\" stroke=\"#222222\"/>\n\
                 <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" font-size=\"10\" fill=\"#222222\">{}</text>\n",
                ml + pw, ml - 4.0, ml - 7.0, py + 3.5, fmt_g_prec(yv, 3)
            ));
        }
    }
    if let Some(y2t) = y2_title {
        for i in 0..=4 {
            let yv = y2_lo + (y2_hi - y2_lo) * (i as f64) / 4.0;
            let py = sy2(yv);
            svg.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{py:.1}\" x2=\"{:.1}\" y2=\"{py:.1}\" stroke=\"#222222\"/>\n\
                 <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"start\" font-size=\"10\" fill=\"#90353b\">{}</text>\n",
                ml + pw, ml + pw + 4.0, ml + pw + 7.0, py + 3.5, fmt_g_prec(yv, 3)
            ));
        }
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" fill=\"#90353b\" transform=\"rotate(90 {:.1} {:.1})\">{}</text>\n",
            w - 16.0, mt + ph / 2.0, w - 16.0, mt + ph / 2.0, xml_esc(y2t)
        ));
    }

    // Axis titles
    svg.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" fill=\"#111111\">{}</text>\n\
         <text x=\"18\" y=\"{:.1}\" text-anchor=\"middle\" font-size=\"12\" fill=\"#111111\" transform=\"rotate(-90 18 {:.1})\">{}</text>\n",
        ml + pw / 2.0, mt + ph + 38.0, xml_esc(x_title), mt + ph / 2.0, mt + ph / 2.0, xml_esc(y_title)
    ));

    // Reference droplines
    for dl in droplines {
        svg.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"1\" stroke-dasharray=\"4,3\"/>\n",
            sx(dl.x0), sy(dl.y0), sx(dl.x1), sy(dl.y1), dl.color
        ));
    }

    // Primary curves
    for c in curves {
        let pts: Vec<String> = c.xs.iter().zip(&c.ys)
            .filter(|(_, y)| y.is_finite())
            .map(|(&x, &y)| format!("{:.1},{:.1}", sx(x), sy(y)))
            .collect();
        if !pts.is_empty() {
            let da = c.dash.as_ref().map(|d| format!(" stroke-dasharray=\"{d}\"")).unwrap_or_default();
            svg.push_str(&format!(
                "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"{:.1}\"{da} points=\"{}\"/>\n",
                c.color, c.width, pts.join(" ")
            ));
        }
    }

    // Secondary Y-axis curves (TIF SE)
    for c in y2_curves {
        let pts: Vec<String> = c.xs.iter().zip(&c.ys)
            .filter(|(_, y)| y.is_finite())
            .map(|(&x, &y)| format!("{:.1},{:.1}", sx(x), sy2(y)))
            .collect();
        if !pts.is_empty() {
            let da = c.dash.as_ref().map(|d| format!(" stroke-dasharray=\"{d}\"")).unwrap_or_default();
            svg.push_str(&format!(
                "<polyline fill=\"none\" stroke=\"{}\" stroke-width=\"{:.1}\"{da} points=\"{}\"/>\n",
                c.color, c.width, pts.join(" ")
            ));
        }
    }

    // Scatter overlays from addplot()
    for (xs, ys, _) in scatters {
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            if x >= x_lo && x <= x_hi && y.is_finite() {
                svg.push_str(&format!(
                    "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3\" fill=\"#90353b\" opacity=\"0.8\"/>\n",
                    sx(x), sy(y)
                ));
            }
        }
    }

    // Legend
    if need_legend && !legend_below {
        let lx = ml + pw + 10.0;
        let mut ly = mt + 14.0;
        for c in curves.iter().take(12) {
            let da = c.dash.as_ref().map(|d| format!(" stroke-dasharray=\"{d}\"")).unwrap_or_default();
            svg.push_str(&format!(
                "<line x1=\"{lx:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"2\"{da}/>\n\
                 <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"9.5\" fill=\"#222222\">{}</text>\n",
                ly - 3.0, lx + 16.0, ly - 3.0, c.color, lx + 20.0, ly, xml_esc(&c.label)
            ));
            ly += 15.0;
        }
    } else if legend_below {
        let ly0 = mt + ph + 58.0;
        let col_w = pw / 2.0;
        for (idx, c) in legend_items.iter().enumerate() {
            let row = idx / 2;
            let col = idx % 2;
            let lx = ml + (col as f64) * col_w;
            let ly = ly0 + (row as f64) * 18.0;
            let da = c.dash.as_ref().map(|d| format!(" stroke-dasharray=\"{d}\"")).unwrap_or_default();
            svg.push_str(&format!(
                "<line x1=\"{lx:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"2\"{da}/>\n\
                 <text x=\"{:.1}\" y=\"{:.1}\" font-size=\"9.5\" fill=\"#222222\">{}</text>\n",
                ly - 3.0, lx + 18.0, ly - 3.0, c.color, lx + 22.0, ly, xml_esc(&c.label)
            ));
        }
    }

    svg.push_str("</svg>\n");
    svg
}

fn extract_svg_attr(tag: &str, attr: &str) -> Option<String> {
    let needle = format!("{attr}=\"");
    let start = tag.find(&needle)? + needle.len();
    let end = tag[start..].find('"')?;
    Some(tag[start..start + end].to_string())
}

fn extract_svg_viewbox(s: &str) -> String {
    let Some(tag_start) = s.find("<svg") else {
        return "0 0 640 420".to_string();
    };
    let Some(rel_end) = s[tag_start..].find('>') else {
        return "0 0 640 420".to_string();
    };
    let tag = &s[tag_start..tag_start + rel_end];
    if let Some(vb) = extract_svg_attr(tag, "viewBox") {
        return vb;
    }
    if let (Some(w), Some(h)) = (extract_svg_attr(tag, "width"), extract_svg_attr(tag, "height")) {
        let wn = w.trim_end_matches("px").trim();
        let hn = h.trim_end_matches("px").trim();
        if !wn.is_empty() && !hn.is_empty() {
            return format!("0 0 {wn} {hn}");
        }
    }
    "0 0 640 420".to_string()
}

fn strip_outer_svg_tag(s: &str) -> &str {
    let start = s
        .find("<svg")
        .and_then(|svg_pos| s[svg_pos..].find('>').map(|rel| svg_pos + rel + 1))
        .unwrap_or(0);
    let end = s.rfind("</svg>").unwrap_or(s.len());
    if start < end { &s[start..end] } else { s }
}

fn parse_dif_display_opts(opts: &[String]) -> (Option<f64>, String, String, String) {
    let mut maxp = None;
    let mut sfmt = "%9.2f".to_string();
    let mut pfmt = "%9.4f".to_string();
    let mut ofmt = "%9.4f".to_string();
    for opt in opts {
        if let Some(s) = parse_paren_option(opt, &["maxp"]) {
            maxp = s.trim().parse::<f64>().ok();
        } else if let Some(s) = parse_paren_option(opt, &["sformat", "sfmt"]) {
            sfmt = s.trim().to_string();
        } else if let Some(s) = parse_paren_option(opt, &["pformat", "pfmt"]) {
            pfmt = s.trim().to_string();
        } else if let Some(s) = parse_paren_option(opt, &["oformat", "ofmt"]) {
            ofmt = s.trim().to_string();
        }
    }
    (maxp, sfmt, pfmt, ofmt)
}

fn print_dif_table(res: &DifResult, maxp: Option<f64>, sfmt: &str, pfmt: &str, ofmt: &str) {
    if res.is_mh {
        let lv = if (res.level - res.level.round()).abs() < 1e-9 {
            format!("{}", res.level.round() as i64)
        } else {
            format!("{}", res.level)
        };
        println!("Mantel-Haenszel DIF analysis");
        println!("{:-<70}", "");
        println!("{:>10}   {:>9} {:>9}   {:>10}    [{lv}% conf. interval]", "Item", "chi2", "Prob.", "Odds ratio");
        println!("{:-<70}", "");
        for (i, nm) in res.item_names.iter().enumerate() {
            let row = &res.rows[i];
            if let Some(mp) = maxp {
                if !row[1].is_finite() || row[1] > mp {
                    continue;
                }
            }
            println!(
                "{nm:>10}   {} {}   {}    {}  {}",
                fmt_with_pct_fmt(row[0], sfmt, 2, 9),
                fmt_with_pct_fmt(row[1], pfmt, 4, 9),
                fmt_with_pct_fmt(row[2], ofmt, 4, 10),
                fmt_with_pct_fmt(row[3], ofmt, 4, 9),
                fmt_with_pct_fmt(row[4], ofmt, 4, 9),
            );
        }
        println!("{:-<70}", "");
    } else {
        println!("Logistic regression DIF analysis");
        println!("{:-<56}", "");
        println!("{:>10}        Nonuniform              Uniform", "");
        println!("{:>10}   {:>9} {:>9}    {:>9} {:>9}", "Item", "chi2", "prob.", "chi2", "prob.");
        println!("{:-<56}", "");
        for (i, nm) in res.item_names.iter().enumerate() {
            let row = &res.rows[i];
            let nu_sig = row[1].is_finite() && maxp.is_some_and(|mp| row[1] <= mp);
            let u_sig = row[3].is_finite() && maxp.is_some_and(|mp| row[3] <= mp);
            if let Some(_mp) = maxp {
                if !nu_sig && !u_sig {
                    continue;
                }
                if nu_sig {
                    println!(
                        "{nm:>10}   {} {}    {:>9} {:>9}",
                        fmt_with_pct_fmt(row[0], sfmt, 2, 9),
                        fmt_with_pct_fmt(row[1], pfmt, 4, 9),
                        ".", "."
                    );
                } else {
                    println!(
                        "{nm:>10}   {:>9} {:>9}    {} {}",
                        ".", ".",
                        fmt_with_pct_fmt(row[2], sfmt, 2, 9),
                        fmt_with_pct_fmt(row[3], pfmt, 4, 9),
                    );
                }
            } else {
                println!(
                    "{nm:>10}   {} {}    {} {}",
                    fmt_with_pct_fmt(row[0], sfmt, 2, 9),
                    fmt_with_pct_fmt(row[1], pfmt, 4, 9),
                    fmt_with_pct_fmt(row[2], sfmt, 2, 9),
                    fmt_with_pct_fmt(row[3], pfmt, 4, 9),
                );
            }
        }
        println!("{:-<56}", "");
    }
    let _ = Path::new("");
}
