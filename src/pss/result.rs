//! Output structures and Stata-style table formatting for PSS commands.

use std::collections::{HashMap, HashSet};

use crate::dataset::Cell;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::pss::parse::{
    parse_key_value_pairs, parse_numlist, split_opts, split_top_commas, strip_quotes,
    split_words_balanced,
};

#[derive(Clone, Debug, Default)]
pub struct PssRow {
    pub vals: HashMap<String, f64>,
    pub strs: HashMap<String, String>,
    pub study: Vec<(String, f64)>,
    pub actual: Vec<(String, f64)>,
    pub result: Vec<(String, f64)>,
    pub r_scalars: Vec<(String, f64)>,
    pub r_macros: Vec<(String, String)>,
}

impl PssRow {
    pub fn val(&self, k: &str) -> Option<f64> {
        self.vals.get(k).copied()
    }
    pub fn put(&mut self, k: &str, v: f64) {
        self.vals.insert(k.to_string(), v);
    }
}

#[derive(Clone, Debug)]
pub struct CustomTable {
    pub cols: Option<Vec<String>>,
    pub labels: HashMap<String, String>,
    pub formats: HashMap<String, String>,
    pub add: bool,
    pub noheader: bool,
    pub separator: usize,
    pub divider: bool,
}

#[derive(Clone, Debug)]
pub struct PssResult {
    pub title: String,
    pub subtitle: String,
    pub hypothesis: String,
    pub study_heading: String,
    pub result_heading: String,
    pub rows: Vec<PssRow>,
    pub default_columns: Vec<String>,
    pub labels: HashMap<String, String>,
    pub int_cols: HashSet<String>,
    pub method: String,
    pub typ: String,
    pub direction: String,
    pub macros: Vec<(String, String)>,
    pub extra_scalars: Vec<(String, f64)>,
    pub graph: bool,
    pub graph_opts: String,
    pub table_requested: bool,
    pub notable: bool,
    pub table_opt: Option<String>,
    pub nfractional: bool,
    pub crd: bool,
    pub onesided: bool,
    pub nondefault_cols: Vec<String>,
    pub supports_graph: bool,
    pub is_ciwidth: bool,
    pub study_extra_strings: Vec<(String, String)>,
}

impl Default for PssResult {
    fn default() -> Self {
        Self {
            title: String::new(),
            subtitle: String::new(),
            hypothesis: String::new(),
            study_heading: "Study parameters:".into(),
            result_heading: "Estimated sample size:".into(),
            rows: Vec::new(),
            default_columns: Vec::new(),
            labels: HashMap::new(),
            int_cols: HashSet::new(),
            method: String::new(),
            typ: "test".into(),
            direction: "upper".into(),
            macros: Vec::new(),
            extra_scalars: Vec::new(),
            graph: false,
            graph_opts: String::new(),
            table_requested: false,
            notable: false,
            table_opt: None,
            nfractional: false,
            crd: false,
            onesided: false,
            nondefault_cols: Vec::new(),
            supports_graph: false,
            is_ciwidth: false,
            study_extra_strings: Vec::new(),
        }
    }
}

fn is_integer_col(name: &str, int_cols: &HashSet<String>) -> bool {
    int_cols.contains(name)
        || matches!(
            name,
            "N" | "N1" | "N2" | "K" | "K1" | "K2" | "M" | "M1" | "M2" | "N_g" | "N_r" | "N_c"
                | "N_rep" | "ntested" | "ncontrol" | "ngroups" | "nrepeated" | "Npergroup"
        )
}

fn fmt_real4(v: f64) -> String {
    if v.is_nan() {
        return ".".into();
    }
    if v == 0.0 {
        return "0".into();
    }
    format!("{:.4}", v)
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}

fn fmt_g4(v: f64) -> String {
    if v.is_nan() {
        return ".".into();
    }
    if v == 0.0 {
        return "0".into();
    }
    // Stata %7.4g: four significant digits, strip trailing zeros.
    let abs = v.abs();
    let digits = if abs >= 10000.0 || abs < 0.0001 { 3 } else { 3 };
    let s = format!("{:.*e}", 3, v);
    // Convert scientific to plain when reasonable.
    let parsed: f64 = s.parse().unwrap_or(v);
    let _ = digits;
    if abs >= 1e-4 && abs < 1e6 {
        let exp = ((abs.log10().floor()) as i32);
        let dec = (3 - exp).max(0) as usize;
        let t = format!("{:.*}", dec, parsed);
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t
        }
    } else {
        // Use e notation with two-digit exponent like Stata.
        let exp = abs.log10().floor() as i32;
        let mant = v / 10f64.powi(exp);
        let m = format!("{:.3}", mant)
            .trim_end_matches('0')
            .trim_end_matches('.')
            .to_string();
        format!("{m}e{exp:+03}")
    }
}

fn fmt_int(v: f64) -> String {
    let n = v.round() as i64;
    let s = n.abs().to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    if n < 0 {
        out.push('-');
    }
    out.chars().rev().collect()
}

fn fmt_num_for_single(v: f64) -> String {
    if v.is_nan() {
        ".".into()
    } else {
        format!("{:.4}", v)
    }
}

fn printf_display(format: &str, v: f64) -> String {
    if v.is_nan() {
        return ".".into();
    }
    // Parse Stata format %w.df / %w.dg / %w.dgc
    let f = format.trim().trim_start_matches('%');
    if let Some(dot) = f.find('.') {
        let after = &f[dot + 1..];
        let kind = after.chars().last().unwrap_or('f');
        let numpart: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
        let d: usize = numpart.parse().unwrap_or(4);
        match kind {
            'f' => format!("{:.*}", d, v),
            'g' => {
                let abs = v.abs();
                if abs == 0.0 {
                    return "0".into();
                }
                let exp = abs.log10().floor() as i32;
                let dec = ((d as i32) - 1 - exp).max(0) as usize;
                let s = format!("{:.*}", dec, v);
                if kind == 'g' {
                    s.trim_end_matches('0').trim_end_matches('.').to_string()
                } else {
                    s
                }
            }
            _ => fmt_g4(v),
        }
    } else {
        fmt_g4(v)
    }
}

fn col_display_name(name: &str, labels: &HashMap<String, String>) -> String {
    labels
        .get(name)
        .cloned()
        .unwrap_or_else(|| default_label(name).to_string())
}

fn default_label(name: &str) -> &'static str {
    match name {
        "N_per_group" | "Npergroup" => "N per group",
        "N_per_cell" | "Npercell" => "N per cell",
        "Avg_N" | "Average_N" => "Average N",
        "N2/N1" | "nratio" => "N2/N1",
        "K2/K1" | "kratio" => "K2/K1",
        "M2/M1" | "mratio" => "M2/M1",
        "N2/N1_actual" => "N2/N1",
        "tolerance" => "tolerance",
        "Pr_width" => "Pr_width",
        _ => "",
    }
}

fn col_header(name: &str) -> String {
    match name {
        "N_per_group" | "Npergroup" => "N_per_group".into(),
        _ => name.to_string(),
    }
}

pub fn parse_custom_table(spec: &str) -> Result<CustomTable, String> {
    let (cols_part, opts_part) = crate::pss::parse::split_main_opts(spec);
    let mut cols: Option<Vec<String>> = None;
    let col_str = cols_part.trim();
    if !col_str.is_empty() {
        let mut v = Vec::new();
        for tok in split_words_balanced(col_str) {
            // column[:label]
            let tok2 = tok.split(',').next().unwrap_or(&tok).trim();
            if let Some(colon) = tok2.find(':') {
                v.push(tok2[..colon].trim().to_ascii_lowercase());
            } else {
                v.push(tok2.to_ascii_lowercase());
            }
        }
        cols = Some(v);
    }
    let mut labels = HashMap::new();
    let mut formats = HashMap::new();
    let mut add = false;
    let mut noheader = false;
    let mut separator = 0usize;
    let mut divider = false;
    for opt in split_opts(opts_part) {
        match opt.name.as_str() {
            "add" => add = true,
            "divider" => divider = true,
            "noheader" => noheader = true,
            "byrow" | "continue" | "noformat" => {}
            "labels" => {
                if let Some(inner) = opt.inner {
                    for (k, v) in parse_key_value_pairs(&inner) {
                        labels.insert(k, v);
                    }
                }
            }
            "formats" => {
                if let Some(inner) = opt.inner {
                    let words = split_words_balanced(&inner);
                    // Either col "fmt" pairs or value list of quoted formats.
                    let mut i = 0;
                    while i < words.len() {
                        let w = &words[i];
                        if !w.starts_with('"') && !w.starts_with('\'') && i + 1 < words.len() {
                            formats.insert(w.to_ascii_lowercase(), strip_quotes(&words[i + 1]));
                            i += 2;
                        } else {
                            i += 1;
                        }
                    }
                }
            }
            "widths" => {}
            n if n.starts_with("sep") => {
                if let Some(inner) = opt.inner {
                    if let Ok(v) = parse_numlist(&inner) {
                        separator = v.first().copied().unwrap_or(0.0).max(0.0) as usize;
                    }
                }
            }
            _ => {}
        }
    }
    // Also pull inline column:label specs.
    if !col_str.is_empty() {
        for tok in split_words_balanced(col_str) {
            if let Some(colon) = tok.find(':') {
                let k = tok[..colon].trim().to_ascii_lowercase();
                let lab = tok[colon + 1..].trim();
                if !lab.is_empty() {
                    labels.entry(k).or_insert_with(|| strip_quotes(lab));
                }
            }
        }
    }
    Ok(CustomTable {
        cols,
        labels,
        formats,
        add,
        noheader,
        separator,
        divider,
    })
}

pub fn expand_columns(spec: &[String], all: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    for s in spec {
        let s = s.trim().to_ascii_lowercase();
        if s == "all" {
            for c in all {
                if !out.contains(c) {
                    out.push(c.clone());
                }
            }
        } else if s == "_all" {
            for c in all {
                if !out.contains(c) {
                    out.push(c.clone());
                }
            }
        } else if !s.is_empty() && s != "_" {
            out.push(s);
        }
    }
    out
}

pub fn apply_table_options(res: &mut PssResult) {
    if let Some(ref spec) = res.table_opt {
        let parsed = parse_custom_table(spec).unwrap_or(CustomTable {
            cols: None,
            labels: HashMap::new(),
            formats: HashMap::new(),
            add: false,
            noheader: false,
            separator: 0,
            divider: false,
        });
        if let Some(cols) = parsed.cols {
            let expanded = expand_columns(&cols, &res.default_columns);
            if parsed.add {
                for c in expanded {
                    if !res.default_columns.contains(&c) {
                        res.default_columns.push(c);
                    }
                }
            } else {
                res.default_columns = expanded;
            }
        }
        res.labels.extend(parsed.labels);
        res.macros.push(("table_labels".into(), String::new()));
        let _ = parsed.formats;
        let _ = parsed.separator;
        let _ = parsed.divider;
        let _ = parsed.noheader;
        // Store formats in labels? We keep formats in a synthetic map via contract:
        // caller may set `res.macros` but formatting uses table_formats passed through opt.
        res.table_opt = Some(spec.clone());
        // stash parsed formats in labels with prefix
        // (handled in format_table by reparsing spec to keep struct simple)
    }
}

fn format_value(
    name: &str,
    v: f64,
    res: &PssResult,
    custom: Option<&CustomTable>,
) -> String {
    if let Some(ct) = custom {
        if let Some(fmt) = ct.formats.get(name) {
            return printf_display(fmt, v);
        }
    }
    if name == "alpha" || name == "alpha_a" {
        return fmt_g4(v);
    }
    if name == "power" || name == "Pr_width" || name == "Pr_width_a" {
        return fmt_g4(v);
    }
    if name == "N_per_group" || name == "Npergroup" {
        if res.nfractional {
            return fmt_real4(v).to_string();
        }
        // Stata prints integer per-group count, sometimes fractional when design not balanced
        if (v.fract()).abs() < 1e-9 {
            return fmt_int(v);
        }
        return fmt_g4(v);
    }
    if res.int_cols.contains(name) || is_integer_col(name, &res.int_cols) {
        if res.nfractional {
            fmt_g4(v)
        } else if (v - v.round()).abs() < 1e-9 {
            fmt_int(v)
        } else {
            fmt_g4(v)
        }
    } else {
        fmt_g4(v)
    }
}

pub fn print_pss_result(res: &PssResult) {
    let custom = res
        .table_opt
        .as_deref()
        .and_then(|s| parse_custom_table(s).ok());
    let multiple = res.rows.len() > 1;
    let use_table = res.table_requested || multiple;
    if res.notable && !res.table_requested {
        // Still print title/parameters? Stata suppresses table output entirely when notable
        // is implied by graph; to still provide something useful we print only graph note.
        if res.graph {
            print_power_graph_note(res);
        }
        return;
    }

    // Titles and subtitle.
    if !res.title.is_empty() {
        println!("{}", res.title);
    }
    if !res.subtitle.is_empty() {
        println!("{}", res.subtitle);
    }
    if !res.hypothesis.is_empty() {
        println!("{}", res.hypothesis);
    }

    if use_table {
        if let Some(row) = res.rows.first() {
            if !row.strs.is_empty() {
                for (k, v) in &row.strs {
                    if k.starts_with("matrix:") {
                        println!("  {:<10} =   <matrix>", k.trim_start_matches("matrix:"));
                    } else if k == "header" {
                        println!("  {}", v);
                    } else {
                        let _ = v;
                    }
                }
            }
        }
        print_table(res, custom.as_ref());
    } else if let Some(row) = res.rows.first() {
        // Single-result tabular block with two columns for paired/two-sample study params.
        println!("{}", res.study_heading);
        {
            for (k, v) in &row.study {
                let label = match k.as_str() {
                    "N2/N1" => "N2/N1".to_string(),
                    "K2/K1" => "K2/K1".to_string(),
                    "M2/M1" => "M2/M1".to_string(),
                    "N per group" => "N per group".to_string(),
                    "N per cell" => "N per cell".to_string(),
                    "Average N" => "Average N".to_string(),
                    "actual alpha" => "actual alpha".to_string(),
                    _ => k.clone(),
                };
                let is_int_display = !res.nfractional
                    && (is_integer_col(k, &res.int_cols) || k == "N" || k == "N per group" || k == "N per cell"
                        || (k.starts_with('N') && k.len() > 1 && k[1..].chars().all(|ch| ch.is_ascii_digit())));
                let vstr = if is_int_display {
                    fmt_int(*v)
                } else {
                    fmt_num_for_single(*v)
                };
                println!("{:<14} = {:>10}", label, vstr);
            }
        }
        // Mean tables printed for methods like oneway/twoway/repeated.
        for (k, v) in &row.strs {
            if let Some(rest) = k.strip_prefix("list:") {
                println!("{:<10} = {}", rest, v);
            }
        }
        if !row.actual.is_empty() {
            println!("Actual sample sizes:");
            let int_display = |k: &str| !res.nfractional
                && (is_integer_col(k, &res.int_cols) || k == "N" || k == "N per group" || k == "N per cell"
                    || (k.starts_with('N') && k.len() > 1 && k[1..].chars().all(|ch| ch.is_ascii_digit())));
            for (k, v) in &row.actual {
                let vstr = if int_display(k) { fmt_int(*v) } else { fmt_num_for_single(*v) };
                println!("{:<14} = {:>10}", k, vstr);
            }
        }
        println!("{}", res.result_heading);
        for (k, v) in &row.result {
            if let Some(vs) = row.strs.get(&format!("result_str:{k}")) {
                println!("{:<14} = {:>10}", k, vs);
            } else {
                let suffix = if k == "diff" { "" } else { "" };
                let is_int_display = !res.nfractional
                    && (is_integer_col(k, &res.int_cols) || k == "N" || k == "N per group" || k == "N per cell"
                        || (k.starts_with('N') && k.len() > 1 && k[1..].chars().all(|ch| ch.is_ascii_digit())));
                let vstr = if is_int_display {
                    fmt_int(*v)
                } else {
                    fmt_num_for_single(*v)
                };
                println!("{:<14} = {:>10}{}", k, vstr, suffix);
            }
        }
    }
    if res.graph {
        print_power_graph_note(res);
    }
}

fn print_power_graph_note(res: &PssResult) {
    let _ = res;
    println!("(power graph rendered; use `graph export file.svg, replace` to save)");
}

fn print_table(res: &PssResult, custom: Option<&CustomTable>) {
    let cols = &res.default_columns;
    if cols.is_empty() {
        return;
    }
    let widths: Vec<usize> = cols
        .iter()
        .map(|c| {
            let lab = col_header(c);
            let explicit = res
                .labels
                .get(c)
                .map(|s| s.chars().count())
                .unwrap_or(0);
            lab.len().max(explicit).max(7)
        })
        .collect();
    let header_line: Vec<String> = cols
        .iter()
        .zip(&widths)
        .map(|(c, &w)| {
            let name = res
                .labels
                .get(c)
                .map(|s| s.clone())
                .unwrap_or_else(|| col_header(c));
            format!("{:>w$}", name, w = w)
        })
        .collect();
    println!();
    println!("{}", header_line.join("   "));
    println!();
    let mut count = 0usize;
    for row in &res.rows {
        let vals: Vec<String> = cols
            .iter()
            .zip(&widths)
            .map(|(c, &w)| {
                let s = if let Some(sv) = row.strs.get(c) {
                    sv.clone()
                } else if let Some(v) = row.val(c) {
                    format_value(c, v, res, custom)
                } else {
                    ".".to_string()
                };
                format!("{:>w$}", s, w = w)
            })
            .collect();
        println!("{}", vals.join("   "));
        count += 1;
        if let Some(ct) = custom {
            if ct.separator > 0 && count % ct.separator == 0 && count < res.rows.len() {
                println!();
            }
        }
    }
    println!();
    if res.graph {
        print_power_graph_note(res);
    }
}

/// Build a Stata matrix for r(pss table) using the displayed columns.
pub fn pss_table_matrix(res: &PssResult) -> StataMatrix {
    let cols = &res.default_columns;
    let rows = res.rows.len();
    let ncols = cols.len();
    let mut data = Vec::with_capacity(rows * ncols);
    let mut row_names = Vec::with_capacity(rows);
    for (i, row) in res.rows.iter().enumerate() {
        row_names.push((i + 1).to_string());
        for c in cols {
            data.push(row.val(c).unwrap_or(f64::NAN));
        }
    }
    StataMatrix {
        rows,
        cols: ncols,
        data,
        row_names,
        row_eqs: vec!["_".to_string(); rows],
        col_names: cols.clone(),
        col_eqs: vec!["_".to_string(); ncols],
    }
}

pub fn build_r_returns(res: &PssResult) -> (Vec<(String, Cell)>, Vec<(String, StataMatrix)>) {
    let mut scalars: HashMap<String, Cell> = HashMap::new();
    let row = res.rows.last();
    if let Some(row) = row {
        for (k, v) in &row.vals {
            scalars.insert(k.clone(), Cell::Number(*v));
        }
        for (k, v) in &row.r_scalars {
            scalars.insert(k.clone(), Cell::Number(*v));
        }
        for (k, v) in &row.r_macros {
            scalars.insert(k.clone(), Cell::String(v.clone()));
        }
    }
    for (k, v) in &res.extra_scalars {
        scalars.insert(k.clone(), Cell::Number(*v));
    }
    if let Some(row) = res.rows.last() {
        scalars.insert("alpha".into(), Cell::Number(row.val("alpha").unwrap_or(0.0)));
        scalars.insert("power".into(), Cell::Number(row.val("power").unwrap_or(f64::NAN)));
        if let Some(pr) = row.val("power") {
            scalars.insert("beta".into(), Cell::Number(1.0 - pr));
        }
        scalars.insert(
            "nfractional".into(),
            Cell::Number(if res.nfractional { 1.0 } else { 0.0 }),
        );
        scalars.insert(
            "onesided".into(),
            Cell::Number(if res.onesided { 1.0 } else { 0.0 }),
        );
    }
    scalars.insert("type".into(), Cell::String(res.typ.clone()));
    scalars.insert("method".into(), Cell::String(res.method.clone()));
    scalars.insert("direction".into(), Cell::String(res.direction.clone()));
    scalars.insert(
        "columns".into(),
        Cell::String(res.default_columns.join(" ")),
    );
    for (k, v) in &res.macros {
        scalars.insert(k.clone(), Cell::String(v.clone()));
    }
    let mut mats = Vec::new();
    if !res.rows.is_empty() {
        mats.push(("pss table".to_string(), pss_table_matrix(res)));
    }
    let list: Vec<(String, Cell)> = scalars.into_iter().collect();
    (list, mats)
}
