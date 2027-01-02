//! Output structures and Stata-style table formatting for PSS commands.

use std::collections::{HashMap, HashSet};

use crate::dataset::Cell;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::pss::parse::{
    parse_key_value_pairs, parse_numlist, split_opts, split_words_balanced, strip_quotes,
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
    pub supports_graph: bool,
    pub is_ciwidth: bool,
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
            direction: String::new(),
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
            supports_graph: false,
            is_ciwidth: false,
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
    let abs = v.abs();
    let s = format!("{:.3e}", v);
    let parsed: f64 = s.parse().unwrap_or(v);
    if (1e-4..1e6).contains(&abs) {
        let exp = abs.log10().floor() as i32;
        let dec = (3 - exp).max(0) as usize;
        let t = format!("{:.*}", dec, parsed);
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t
        }
    } else {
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
                s.trim_end_matches('0').trim_end_matches('.').to_string()
            }
            _ => fmt_g4(v),
        }
    } else {
        fmt_g4(v)
    }
}

fn col_header(name: &str) -> String {
    match name {
        "N_per_group" | "Npergroup" => "N_per_group".into(),
        _ => name.to_string(),
    }
}

fn resolve_canonical_col(name: &str, candidates: &[String]) -> String {
    if let Some(exact) = candidates.iter().find(|c| c.as_str() == name) {
        return exact.clone();
    }
    let low = name.to_ascii_lowercase();
    if let Some(found) = candidates.iter().find(|c| c.to_ascii_lowercase() == low) {
        return found.clone();
    }
    name.to_string()
}

pub fn parse_custom_table(spec: &str) -> Result<CustomTable, String> {
    let (cols_part, opts_part) = crate::pss::parse::split_main_opts(spec);
    let mut cols: Option<Vec<String>> = None;
    let col_str = cols_part.trim();
    if !col_str.is_empty() {
        let mut v = Vec::new();
        for tok in split_words_balanced(col_str) {
            let tok2 = tok.split(',').next().unwrap_or(&tok).trim();
            if let Some(colon) = tok2.find(':') {
                v.push(tok2[..colon].trim().to_string());
            } else if !tok2.is_empty() {
                v.push(tok2.to_string());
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

pub fn expand_columns(spec: &[String], all: &[String], extra_keys: &[String]) -> Vec<String> {
    let mut candidates: Vec<String> = all.to_vec();
    for k in extra_keys {
        if !candidates.contains(k) {
            candidates.push(k.clone());
        }
    }
    let mut out = Vec::new();
    for s in spec {
        let trimmed = s.trim();
        let low = trimmed.to_ascii_lowercase();
        if low == "all" || low == "_all" {
            for c in all {
                if !out.contains(c) {
                    out.push(c.clone());
                }
            }
        } else if !trimmed.is_empty() && trimmed != "_" {
            let resolved = resolve_canonical_col(trimmed, &candidates);
            out.push(resolved);
        }
    }
    out
}

pub fn apply_table_options(res: &mut PssResult) {
    let Some(spec) = res.table_opt.clone() else {
        return;
    };
    let Ok(parsed) = parse_custom_table(&spec) else {
        return;
    };
    let mut extra_keys: Vec<String> = Vec::new();
    for row in &res.rows {
        for k in row.vals.keys() {
            if !extra_keys.contains(k) {
                extra_keys.push(k.clone());
            }
        }
        for k in row.strs.keys() {
            if !extra_keys.contains(k) {
                extra_keys.push(k.clone());
            }
        }
    }
    let mut all_candidates = res.default_columns.clone();
    for k in &extra_keys {
        if !all_candidates.contains(k) {
            all_candidates.push(k.clone());
        }
    }
    if let Some(cols) = parsed.cols {
        let expanded = expand_columns(&cols, &res.default_columns, &extra_keys);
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
    for (k, v) in parsed.labels {
        let canonical = resolve_canonical_col(&k, &all_candidates);
        res.labels.insert(canonical, v);
    }
}

fn format_value(
    name: &str,
    v: f64,
    res: &PssResult,
    custom: Option<&CustomTable>,
) -> String {
    if let Some(ct) = custom {
        let low = name.to_ascii_lowercase();
        if let Some(fmt) = ct.formats.get(name).or_else(|| ct.formats.get(&low)) {
            return printf_display(fmt, v);
        }
    }
    if name == "alpha" || name == "alpha_a" || name == "power" || name == "Pr_width" || name == "Pr_width_a" {
        return fmt_g4(v);
    }
    if name == "N_per_group" || name == "Npergroup" {
        if res.nfractional {
            return fmt_real4(v);
        }
        if v.fract().abs() < 1e-9 {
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
    let suppress_table = (res.notable || res.graph) && !res.table_requested;
    if suppress_table {
        if res.graph {
            print_power_graph_note();
        }
        return;
    }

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
            for (k, v) in &row.strs {
                if k.starts_with("matrix:") {
                    println!("  {:<10} =   <matrix>", k.trim_start_matches("matrix:"));
                } else if k == "header" {
                    println!("  {}", v);
                }
            }
        }
        print_table(res, custom.as_ref());
    } else if let Some(row) = res.rows.first() {
        println!("{}", res.study_heading);
        for (k, v) in &row.study {
            let is_int_display = !res.nfractional
                && (is_integer_col(k, &res.int_cols)
                    || k == "N"
                    || k == "N per group"
                    || k == "N per cell"
                    || (k.starts_with('N')
                        && k.len() > 1
                        && k[1..].chars().all(|ch| ch.is_ascii_digit())));
            let vstr = if is_int_display {
                fmt_int(*v)
            } else {
                fmt_num_for_single(*v)
            };
            println!("{:<14} = {:>10}", k, vstr);
        }
        for (k, v) in &row.strs {
            if let Some(rest) = k.strip_prefix("list:") {
                println!("{:<10} = {}", rest, v);
            }
        }
        if !row.actual.is_empty() {
            println!("Actual sample sizes:");
            let int_display = |k: &str| {
                !res.nfractional
                    && (is_integer_col(k, &res.int_cols)
                        || k == "N"
                        || k == "N per group"
                        || k == "N per cell"
                        || (k.starts_with('N')
                            && k.len() > 1
                            && k[1..].chars().all(|ch| ch.is_ascii_digit())))
            };
            for (k, v) in &row.actual {
                let vstr = if int_display(k) {
                    fmt_int(*v)
                } else {
                    fmt_num_for_single(*v)
                };
                println!("{:<14} = {:>10}", k, vstr);
            }
        }
        println!("{}", res.result_heading);
        for (k, v) in &row.result {
            if let Some(vs) = row.strs.get(&format!("result_str:{k}")) {
                println!("{:<14} = {:>10}", k, vs);
            } else {
                let is_int_display = !res.nfractional
                    && (is_integer_col(k, &res.int_cols)
                        || k == "N"
                        || k == "N per group"
                        || k == "N per cell"
                        || (k.starts_with('N')
                            && k.len() > 1
                            && k[1..].chars().all(|ch| ch.is_ascii_digit())));
                let vstr = if is_int_display {
                    fmt_int(*v)
                } else {
                    fmt_num_for_single(*v)
                };
                println!("{:<14} = {:>10}", k, vstr);
            }
        }
    }
    if res.graph {
        print_power_graph_note();
    }
}

fn print_power_graph_note() {
    println!("(power graph rendered; use `graph export file.svg, replace` to save)");
}

fn print_table(res: &PssResult, custom: Option<&CustomTable>) {
    let cols = &res.default_columns;
    if cols.is_empty() {
        return;
    }
    let sep = if custom.map(|ct| ct.divider).unwrap_or(false) {
        " | "
    } else {
        "   "
    };
    let noheader = custom.map(|ct| ct.noheader).unwrap_or(false);
    let widths: Vec<usize> = cols
        .iter()
        .map(|c| {
            let lab = col_header(c);
            let explicit = res
                .labels
                .get(c)
                .or_else(|| res.labels.get(&c.to_ascii_lowercase()))
                .map(|s| s.chars().count())
                .unwrap_or(0);
            lab.len().max(explicit).max(7)
        })
        .collect();
    println!();
    if !noheader {
        let header_line: Vec<String> = cols
            .iter()
            .zip(&widths)
            .map(|(c, &w)| {
                let name = res
                    .labels
                    .get(c)
                    .or_else(|| res.labels.get(&c.to_ascii_lowercase()))
                    .cloned()
                    .unwrap_or_else(|| col_header(c));
                format!("{:>w$}", name, w = w)
            })
            .collect();
        println!("{}", header_line.join(sep));
        println!();
    }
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
        println!("{}", vals.join(sep));
        count += 1;
        if let Some(ct) = custom {
            if ct.separator > 0 && count.is_multiple_of(ct.separator) && count < res.rows.len() {
                println!();
            }
        }
    }
    println!();
}

/// Build a Stata matrix for r(pss_table) using the displayed columns.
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

pub type PssReturns = (Vec<(String, Cell)>, Vec<(String, StataMatrix)>);

pub fn build_r_returns(res: &PssResult) -> PssReturns {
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
        mats.push(("pss_table".to_string(), pss_table_matrix(res)));
    }
    let list: Vec<(String, Cell)> = scalars.into_iter().collect();
    (list, mats)
}
