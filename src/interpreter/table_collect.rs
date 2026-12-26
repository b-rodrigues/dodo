//! Stata 19 `table` and `collect` implementation.
//!
//! Clean-room implementation covering:
//! - One-way, two-way, and multi-way frequency/percent/proportion tabulations
//! - Summary statistics (`mean`, `sd`, `variance`, `min`, `max`, `range`,
//!   `median`/`p50`, `q1`, `q2`, `q3`, `iqr`, `p#`, `total`/`sum`, `rawtotal`,
//!   `count`/`n`, `sumw`, `semean`, `skewness`, `kurtosis`, `cv`, `geomean`,
//!   `first`, `last`, `firstnm`, `lastnm`, `fvfrequency`, `fvpercent`,
//!   `fvproportion`)
//! - `percent`/`proportion` with `across(var1 [var2 | #])`
//! - `command([explist:] cmd ...)` including `_r_b`, `_r_se`, `_r_z`, `_r_p`,
//!   `_r_lb`, `_r_ub`, named expressions (`Name=r(scalar)`), matrices (`r(table)`),
//!   and combined `command()` + `statistic()` tables (`statcmd`)
//! - Named collections with `name()`, `append`, `replace`, persisted across
//!   calls via thread-local storage
//! - `missing`, `zerocounts`, `nototals`, `totals(...)`, `nformat(...)`,
//!   `sformat(...)`, `style(...)`
//! - `collect label levels`, `collect label dim`, `collect style header`,
//!   `collect style cell`, `collect style row`, `collect layout`,
//!   `collect preview`, `collect clear`, `collect set`, `collect drop`,
//!   `collect dir`, `collect dims`

use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap};

use super::coef_table::{fmt_g, fmt_int_commas, lookup_value_label};
use super::*;

// ---------------------------------------------------------------------------
// Thread-local collection storage
// ---------------------------------------------------------------------------

thread_local! {
    static COLLECTIONS: RefCell<CollectionStore> = RefCell::new(CollectionStore::default());
}

#[derive(Debug, Clone)]
struct CollectionStore {
    collections: HashMap<String, Collection>,
    current: String,
}

impl Default for CollectionStore {
    fn default() -> Self {
        Self {
            collections: HashMap::new(),
            current: "Table".to_string(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LevelDisplayMode {
    Default,
    Label,
    Value,
    Hide,
}

#[derive(Debug, Clone)]
struct HeaderStyle {
    show_title: Option<bool>,
    level_mode: LevelDisplayMode,
}

impl Default for HeaderStyle {
    fn default() -> Self {
        Self {
            show_title: None,
            level_mode: LevelDisplayMode::Default,
        }
    }
}

#[derive(Debug, Clone)]
struct CollectionItem {
    tags: BTreeMap<String, String>,
    value: f64,
    is_zero_count: bool,
    /// Origin result name (e.g. `"frequency"`, `"percent"`, `"mean"`, `"_r_b"`, `"_r_se"`).
    result_kind: String,
}

#[derive(Debug, Clone)]
struct DimFactor {
    dim: String,
    /// Optional explicit subset of level keys (`dim[l1 l2 ...]`).
    levels: Option<Vec<String>>,
}

#[derive(Debug, Clone)]
struct LayoutTerm {
    factors: Vec<DimFactor>,
}

#[derive(Debug, Clone, Default)]
struct Collection {
    name: String,
    items: Vec<CollectionItem>,
    dim_order: HashMap<String, Vec<String>>,
    dim_labels: HashMap<String, String>,
    level_labels: HashMap<(String, String), String>,
    header_styles: HashMap<String, HeaderStyle>,
    global_nformat: Option<String>,
    dim_level_nformat: HashMap<(String, String), String>,
    global_sformat: Option<String>,
    dim_level_sformat: HashMap<(String, String), String>,
    style_name: Option<String>,
    layout_rows: Vec<LayoutTerm>,
    layout_cols: Vec<LayoutTerm>,
    layout_tabs: Vec<LayoutTerm>,
    raw_rowspec: String,
    raw_colspec: String,
    raw_tabspec: String,
    zerocounts: bool,
    nototals: bool,
    totals_dims: Option<Vec<Vec<String>>>,
    row_stack: bool,
    row_delimiter: Option<String>,
    var_labels: HashMap<String, String>,
    /// True when collection has been touched by `collect style cell`.
    has_collect_cell_style: bool,
    /// Per-item order for `result` style lookup fallback.
    is_from_append: bool,
}

impl Collection {
    fn new(name: String) -> Self {
        Self {
            name,
            ..Default::default()
        }
    }

    fn ensure_dim_level(&mut self, dim: &str, level: &str) {
        let entry = self.dim_order.entry(dim.to_string()).or_default();
        if !entry.iter().any(|l| l == level) {
            entry.push(level.to_string());
        }
    }

    fn set_level_label(&mut self, dim: &str, level: &str, label: String) {
        self.level_labels
            .insert((dim.to_string(), level.to_string()), label);
    }

    fn get_dim_label(&self, dim: &str) -> String {
        if let Some(lbl) = self.dim_labels.get(dim) {
            return lbl.clone();
        }
        if is_meta_dim(dim) {
            String::new()
        } else {
            self.var_labels
                .get(dim)
                .cloned()
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| dim.to_string())
        }
    }

    fn get_level_label(&self, dim: &str, level: &str) -> String {
        if level == ".m" {
            return "Total".to_string();
        }
        if let Some(hs) = self.header_styles.get(dim) {
            match hs.level_mode {
                LevelDisplayMode::Hide => return String::new(),
                LevelDisplayMode::Value => return level.to_string(),
                LevelDisplayMode::Label => {
                    if let Some(lbl) = self.level_labels.get(&(dim.to_string(), level.to_string()))
                    {
                        return normalize_dashes(lbl);
                    }
                    return normalize_dashes(level);
                }
                LevelDisplayMode::Default => {}
            }
        }
        if dim == "command" {
            if matches!(
                self.style_name.as_deref(),
                Some("table-reg1" | "table-reg2" | "table-reg3")
            ) {
                return level.to_string();
            }
        }
        if let Some(lbl) = self.level_labels.get(&(dim.to_string(), level.to_string())) {
            normalize_dashes(lbl)
        } else {
            normalize_dashes(level)
        }
    }

    fn show_dim_title(&self, dim: &str) -> bool {
        if let Some(hs) = self.header_styles.get(dim) {
            if let Some(show) = hs.show_title {
                return show && !self.get_dim_label(dim).is_empty();
            }
        }
        if is_meta_dim(dim) {
            return false;
        }
        !self.get_dim_label(dim).is_empty()
    }

    fn total_allowed_for_dim(&self, dim: &str) -> bool {
        if self.nototals {
            return false;
        }
        if let Some(ref allowed) = self.totals_dims {
            allowed.iter().any(|group| group.iter().any(|d| d == dim))
        } else {
            true
        }
    }

    fn total_allowed_for_set(&self, marginal_dims: &[String]) -> bool {
        if marginal_dims.is_empty() {
            return true;
        }
        if self.nototals {
            return false;
        }
        if let Some(ref allowed) = self.totals_dims {
            marginal_dims
                .iter()
                .all(|d| allowed.iter().any(|group| group.iter().any(|g| g == d)))
        } else {
            true
        }
    }

    fn upsert_item(&mut self, item: CollectionItem) {
        if let Some(existing) = self.items.iter_mut().find(|it| it.tags == item.tags) {
            *existing = item;
        } else {
            self.items.push(item);
        }
    }

    fn find_item(&self, query: &BTreeMap<String, String>) -> Option<&CollectionItem> {
        let mut best: Option<(&CollectionItem, usize, usize)> = None;
        for it in &self.items {
            if query.iter().all(|(k, v)| it.tags.get(k) == Some(v)) {
                // Prefer items with fewer extra non-marginal tags, and among ties prefer exact match.
                let extra_non_m = it
                    .tags
                    .iter()
                    .filter(|(k, v)| !query.contains_key(*k) && v.as_str() != ".m")
                    .count();
                let extra_total = it.tags.len().saturating_sub(query.len());
                // Also avoid matching a different unrelated categorical variable (e.g. diabetes vs highbp)
                // when the query doesn't constrain it — extra_non_m handles that by preferring exact match.
                match best {
                    None => best = Some((it, extra_non_m, extra_total)),
                    Some((_, bn, bt)) => {
                        if (extra_non_m, extra_total) <= (bn, bt) {
                            // Prefer later (most recently appended) on tie
                            best = Some((it, extra_non_m, extra_total));
                        }
                    }
                }
            }
        }
        best.map(|(it, _, _)| it)
    }
}

fn is_meta_dim(dim: &str) -> bool {
    matches!(
        dim.to_ascii_lowercase().as_str(),
        "result" | "var" | "colname" | "rowname" | "command" | "statcmd" | "coleq" | "roweq"
    )
}

fn normalize_dashes(s: &str) -> String {
    s.replace(['\u{2013}', '\u{2014}', '\u{2212}'], "-")
}

// ---------------------------------------------------------------------------
// Formatting helpers
// ---------------------------------------------------------------------------

fn default_result_label(stat: &str) -> String {
    match stat {
        "frequency" | "fvfrequency" => "Frequency".to_string(),
        "sumw" => "Sum of weights".to_string(),
        "proportion" | "rawproportion" | "fvproportion" => "Proportion".to_string(),
        "percent" | "rawpercent" | "fvpercent" => "Percent".to_string(),
        "mean" => "Mean".to_string(),
        "semean" => "Std. err.".to_string(),
        "variance" => "Variance".to_string(),
        "sd" => "Standard deviation".to_string(),
        "skewness" => "Skewness".to_string(),
        "kurtosis" => "Kurtosis".to_string(),
        "cv" => "CV".to_string(),
        "geomean" => "Geometric mean".to_string(),
        "count" => "Number of nonmissing values".to_string(),
        "median" => "Median".to_string(),
        "q1" => "Q1".to_string(),
        "q2" => "Q2".to_string(),
        "q3" => "Q3".to_string(),
        "iqr" => "IQR".to_string(),
        "min" => "Minimum value".to_string(),
        "max" => "Maximum value".to_string(),
        "range" => "Range".to_string(),
        "total" => "Total".to_string(),
        "rawtotal" => "Raw total".to_string(),
        "first" => "First value".to_string(),
        "last" => "Last value".to_string(),
        "firstnm" => "First nonmissing".to_string(),
        "lastnm" => "Last nonmissing".to_string(),
        "_r_b" => "Coefficient".to_string(),
        "_r_se" => "Std. error".to_string(),
        "_r_z" => "z".to_string(),
        "_r_z_abs" => "|z|".to_string(),
        "_r_p" => "p-value".to_string(),
        "_r_lb" => "Lower CI".to_string(),
        "_r_ub" => "Upper CI".to_string(),
        "_r_df" => "df".to_string(),
        other => {
            if let Some(p) = other.strip_prefix('p') {
                if p.parse::<f64>().is_ok() {
                    return format!("p{p}");
                }
            }
            other.to_string()
        }
    }
}

fn canonical_stat_name(raw: &str) -> String {
    match raw.trim().to_ascii_lowercase().as_str() {
        "freq" | "frequency" => "frequency".to_string(),
        "n" | "count" => "count".to_string(),
        "sum" | "total" => "total".to_string(),
        "var" | "variance" => "variance".to_string(),
        "p50" | "median" => "median".to_string(),
        "p25" | "q1" => "q1".to_string(),
        "p75" | "q3" => "q3".to_string(),
        "fvfreq" | "fvfrequency" => "fvfrequency".to_string(),
        "fvpercent" => "fvpercent".to_string(),
        "fvproportion" => "fvproportion".to_string(),
        "fvrawfreq" | "fvrawfrequency" => "fvrawfrequency".to_string(),
        "fvrawpercent" => "fvrawpercent".to_string(),
        "fvrawproportion" => "fvrawproportion".to_string(),
        "rawpercent" => "rawpercent".to_string(),
        "rawproportion" => "rawproportion".to_string(),
        "mean" => "mean".to_string(),
        "sd" => "sd".to_string(),
        "semean" => "semean".to_string(),
        "min" => "min".to_string(),
        "max" => "max".to_string(),
        "range" => "range".to_string(),
        "iqr" => "iqr".to_string(),
        "q2" => "q2".to_string(),
        "sumw" => "sumw".to_string(),
        "skewness" => "skewness".to_string(),
        "kurtosis" => "kurtosis".to_string(),
        "cv" => "cv".to_string(),
        "geomean" => "geomean".to_string(),
        "rawtotal" => "rawtotal".to_string(),
        "first" => "first".to_string(),
        "last" => "last".to_string(),
        "firstnm" => "firstnm".to_string(),
        "lastnm" => "lastnm".to_string(),
        "percent" => "percent".to_string(),
        "proportion" => "proportion".to_string(),
        other => other.to_string(),
    }
}

fn is_count_stat(stat: &str) -> bool {
    matches!(
        stat,
        "frequency" | "count" | "fvfrequency" | "fvrawfrequency"
    )
}

fn is_percent_stat(stat: &str) -> bool {
    matches!(stat, "percent" | "rawpercent" | "fvpercent" | "fvrawpercent")
}

fn is_proportion_stat(stat: &str) -> bool {
    matches!(
        stat,
        "proportion" | "rawproportion" | "fvproportion" | "fvrawproportion"
    )
}

fn fmt_commas_fixed_f64(x: f64, decimals: usize) -> String {
    if !x.is_finite() {
        return ".".to_string();
    }
    let neg = x < 0.0;
    let s = format!("{:.*}", decimals, x.abs());
    let (int_part, frac_part) = match s.split_once('.') {
        Some((a, b)) => (a, Some(b)),
        None => (s.as_str(), None),
    };
    let mut out = String::with_capacity(int_part.len() + int_part.len() / 3 + decimals + 2);
    if neg && s != format!("{:.*}", decimals, 0.0) {
        out.push('-');
    }
    for (idx, b) in int_part.bytes().enumerate() {
        if idx > 0 && (int_part.len() - idx) % 3 == 0 {
            out.push(',');
        }
        out.push(b as char);
    }
    if let Some(f) = frac_part {
        if decimals > 0 {
            out.push('.');
            out.push_str(f);
        }
    }
    out
}

fn apply_nformat(fmt: &str, val: f64) -> String {
    if !val.is_finite() || val >= 8.98e307 {
        return ".".to_string();
    }
    let trimmed = fmt.trim();
    let body = trimmed.strip_prefix('%').unwrap_or(trimmed);
    let body = body.strip_prefix('-').unwrap_or(body);
    let with_commas = body.ends_with('c') || body.ends_with('C');
    let body = if with_commas {
        &body[..body.len() - 1]
    } else {
        body
    };
    let conv = body
        .chars()
        .last()
        .unwrap_or('g')
        .to_ascii_lowercase();
    let spec = &body[..body.len().saturating_sub(1)];
    let zero_pad = spec.starts_with('0');
    let (w_str, d_str) = spec.split_once('.').unwrap_or((spec, ""));
    let width: usize = w_str.parse().unwrap_or(0);
    let prec: usize = d_str.parse().unwrap_or(0).min(15);

    match conv {
        'f' => {
            if with_commas {
                fmt_commas_fixed_f64(val, prec)
            } else {
                let mut s = format!("{val:.prec$}");
                if s == format!("-{:.prec$}", 0.0) {
                    s = format!("{:.prec$}", 0.0);
                }
                if zero_pad && s.len() < width {
                    let (sign, rest) = if let Some(r) = s.strip_prefix('-') {
                        ("-", r)
                    } else {
                        ("", s.as_str())
                    };
                    let pad = width - s.len();
                    format!("{sign}{}{rest}", "0".repeat(pad))
                } else {
                    s
                }
            }
        }
        'e' => format!("{val:.prec$e}"),
        _ => {
            if prec == 0 {
                if with_commas && val >= 0.0 && val.fract() == 0.0 && val < 1e15 {
                    fmt_int_commas(val.round() as usize)
                } else {
                    fmt_g(val, width.max(9))
                }
            } else {
                let s = format!("{val:.prec$}");
                if s.contains('.') {
                    s.trim_end_matches('0').trim_end_matches('.').to_string()
                } else {
                    s
                }
            }
        }
    }
}

fn apply_sformat(sfmt: &str, text: &str) -> String {
    let mut out = String::with_capacity(sfmt.len() + text.len());
    let chars: Vec<char> = sfmt.chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        if chars[i] == '\\' && chars.get(i + 1) == Some(&'\\') {
            out.push('\\');
            i += 2;
        } else if chars[i] == '%' && chars.get(i + 1) == Some(&'%') {
            out.push('%');
            i += 2;
        } else if chars[i] == '%' && chars.get(i + 1) == Some(&'s') {
            out.push_str(text);
            i += 2;
        } else {
            out.push(chars[i]);
            i += 1;
        }
    }
    out
}

fn format_collection_cell(
    coll: &Collection,
    item: &CollectionItem,
    is_collect_layout: bool,
    has_subset_filter: bool,
) -> String {
    if item.is_zero_count && !coll.zerocounts {
        return String::new();
    }
    if !item.value.is_finite() || item.value >= 8.98e307 {
        return ".".to_string();
    }

    // Look up explicit numeric format: dim/level overrides win over global nformat.
    let mut explicit_fmt: Option<&str> = None;
    for (dim, lvl) in &item.tags {
        if let Some(f) = coll.dim_level_nformat.get(&(dim.clone(), lvl.clone())) {
            explicit_fmt = Some(f.as_str());
        }
    }
    if explicit_fmt.is_none() {
        if let Some(f) = coll.dim_level_nformat.get(&("result".to_string(), item.result_kind.clone())) {
            explicit_fmt = Some(f.as_str());
        }
    }
    if explicit_fmt.is_none() {
        explicit_fmt = coll.global_nformat.as_deref();
    }

    let num_str = if let Some(fmt) = explicit_fmt {
        apply_nformat(fmt, item.value)
    } else if is_collect_layout && has_subset_filter && !coll.has_collect_cell_style && !coll.is_from_append {
        // Stata 19 `collect layout` on a subsetted factor interaction without explicit
        // `nformat`/`collect style cell` falls back to `%9.0g`.
        fmt_g(item.value, 9)
    } else if is_count_stat(&item.result_kind) {
        if item.value >= 0.0 && (item.value - item.value.round()).abs() < 1e-9 && item.value < 1e15 {
            fmt_int_commas(item.value.round() as usize)
        } else {
            fmt_g(item.value, 9)
        }
    } else if is_percent_stat(&item.result_kind) {
        format!("{:.2}", item.value)
    } else if is_proportion_stat(&item.result_kind) {
        format!("{:.4}", item.value)
    } else {
        fmt_g(item.value, 9)
    };

    // Look up explicit string format.
    let mut sfmt: Option<&str> = None;
    for (dim, lvl) in &item.tags {
        if let Some(f) = coll.dim_level_sformat.get(&(dim.clone(), lvl.clone())) {
            sfmt = Some(f.as_str());
        }
    }
    if sfmt.is_none() {
        if let Some(f) = coll.dim_level_sformat.get(&("result".to_string(), item.result_kind.clone())) {
            sfmt = Some(f.as_str());
        }
    }
    if sfmt.is_none() {
        sfmt = coll.global_sformat.as_deref();
    }
    if let Some(sf) = sfmt {
        apply_sformat(sf, &num_str)
    } else {
        num_str
    }
}

// ---------------------------------------------------------------------------
// Dataset cell key / label helpers
// ---------------------------------------------------------------------------

fn cell_key_string(cell: &Cell) -> String {
    match cell {
        Cell::Number(v) => format_stata_number(*v),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(mv) => mv.to_string(),
        Cell::String(s) => s.clone(),
    }
}

fn lookup_cell_label(dataset: &Dataset, col: usize, cell: &Cell) -> String {
    let vmeta = &dataset.variables[col];
    match cell {
        Cell::Number(v) => {
            let raw = format_stata_number(*v);
            lookup_value_label(Some(dataset), &vmeta.name, &raw)
                .map(|s| normalize_dashes(&s))
                .unwrap_or(raw)
        }
        Cell::ExtendedMissing(mv) => {
            if !vmeta.value_label.is_empty() {
                let code = 0x7FFF_FFE5_i32 + (mv.code() as i32);
                if let Some(set) = dataset.value_labels.iter().find(|s| s.name() == vmeta.value_label)
                {
                    if let Some(entry) = set.entries().iter().find(|e| e.value() == code) {
                        return normalize_dashes(entry.label());
                    }
                }
            }
            mv.to_string()
        }
        Cell::Missing => ".".to_string(),
        Cell::String(s) => s.clone(),
    }
}

fn cell_stata_filter_expr(var_name: &str, cell: &Cell) -> String {
    match cell {
        Cell::Number(v) => format!("{var_name} == {}", format_stata_number(*v)),
        Cell::Missing => format!("{var_name} == ."),
        Cell::ExtendedMissing(mv) => format!("{var_name} == {mv}"),
        Cell::String(s) => format!("{var_name} == \"{}\"", s.replace('"', "")),
    }
}

fn factor_term_label(dataset: Option<&Dataset>, pname: &str) -> String {
    if pname == "_cons" {
        return "Intercept".to_string();
    }
    if pname.contains('#') {
        let parts: Vec<String> = pname
            .split('#')
            .map(|p| single_factor_label(dataset, p))
            .collect();
        return parts.join(" # ");
    }
    single_factor_label(dataset, pname)
}

fn single_factor_label(dataset: Option<&Dataset>, part: &str) -> String {
    if let Some((lvl_raw, var)) = part.split_once('.') {
        let lvl_num = lvl_raw.trim_end_matches(['b', 'o', 'n']);
        if lvl_num.parse::<f64>().is_ok() {
            let var_lbl = dataset
                .and_then(|ds| ds.column_index(var).ok().map(|c| &ds.variables[c]))
                .map(|vm| {
                    if vm.label.is_empty() {
                        vm.name.clone()
                    } else {
                        vm.label.clone()
                    }
                })
                .unwrap_or_else(|| var.to_string());
            let val_lbl = lookup_value_label(dataset, var, lvl_num)
                .map(|s| normalize_dashes(&s))
                .unwrap_or_else(|| lvl_num.to_string());
            return format!("{var_lbl}={val_lbl}");
        }
    }
    if let Some(ds) = dataset {
        if let Ok(c) = ds.column_index(part) {
            let lbl = &ds.variables[c].label;
            if !lbl.is_empty() {
                return normalize_dashes(lbl);
            }
        }
    }
    normalize_dashes(part)
}

// ---------------------------------------------------------------------------
// Parsing `table` / `collect` specs
// ---------------------------------------------------------------------------

/// Split a spec string into whitespace-separated tokens, keeping `[...]` attached.
fn split_spec_tokens(spec: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut bracket_depth = 0usize;
    let mut in_quotes = false;
    for ch in spec.chars() {
        if ch == '"' {
            in_quotes = !in_quotes;
            cur.push(ch);
        } else if !in_quotes && ch == '[' {
            bracket_depth += 1;
            cur.push(ch);
        } else if !in_quotes && ch == ']' {
            bracket_depth = bracket_depth.saturating_sub(1);
            cur.push(ch);
        } else if !in_quotes && bracket_depth == 0 && ch.is_whitespace() {
            if !cur.is_empty() {
                out.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(ch);
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn parse_dim_factor(tok: &str) -> DimFactor {
    let t = tok.trim();
    if let Some(open) = t.find('[') {
        if t.ends_with(']') {
            let dim = t[..open].trim().to_string();
            let inner = t[open + 1..t.len() - 1].trim();
            let levels = if inner.is_empty() {
                None
            } else {
                Some(
                    split_quoted_tokens(inner)
                        .into_iter()
                        .map(|s| strip_quotes(&s).to_string())
                        .collect(),
                )
            };
            return DimFactor { dim, levels };
        }
    }
    DimFactor {
        dim: t.to_string(),
        levels: None,
    }
}

/// Parse a `collect layout` spec: `#` nests factors, space concatenates terms.
fn parse_collect_layout_spec(spec: &str) -> Vec<LayoutTerm> {
    let mut terms = Vec::new();
    for tok in split_spec_tokens(spec) {
        let mut factors = Vec::new();
        let mut cur = String::new();
        let mut bd = 0usize;
        for ch in tok.chars() {
            if ch == '[' {
                bd += 1;
                cur.push(ch);
            } else if ch == ']' {
                bd = bd.saturating_sub(1);
                cur.push(ch);
            } else if ch == '#' && bd == 0 {
                if !cur.is_empty() {
                    factors.push(parse_dim_factor(&cur));
                    cur.clear();
                }
            } else {
                cur.push(ch);
            }
        }
        if !cur.is_empty() {
            factors.push(parse_dim_factor(&cur));
        }
        if !factors.is_empty() {
            terms.push(LayoutTerm { factors });
        }
    }
    terms
}

/// Parse a `table` rowspec/colspec/tabspec: all tokens inside one `(...)` nest together.
fn parse_table_dim_spec(spec: &str) -> Vec<DimFactor> {
    let mut factors = Vec::new();
    for tok in split_spec_tokens(spec) {
        for sub in tok.split('#') {
            let s = sub.trim();
            if !s.is_empty() {
                factors.push(parse_dim_factor(s));
            }
        }
    }
    factors
}

/// Split `table`'s main clause into parenthesized groups and/or bare variable tokens.
fn parse_table_main_slots(main: &str) -> Vec<String> {
    let mut slots = Vec::new();
    let chars: Vec<char> = main.chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        if chars[i] == '(' {
            let mut depth = 1usize;
            i += 1;
            let start = i;
            while i < chars.len() && depth > 0 {
                if chars[i] == '(' {
                    depth += 1;
                } else if chars[i] == ')' {
                    depth -= 1;
                }
                if depth > 0 {
                    i += 1;
                }
            }
            let inner: String = chars[start..i].iter().collect();
            slots.push(inner.trim().to_string());
            if i < chars.len() && chars[i] == ')' {
                i += 1;
            }
        } else {
            let start = i;
            let mut bd = 0usize;
            while i < chars.len() && (bd > 0 || (!chars[i].is_whitespace() && chars[i] != '(')) {
                if chars[i] == '[' {
                    bd += 1;
                } else if chars[i] == ']' {
                    bd = bd.saturating_sub(1);
                }
                i += 1;
            }
            let tok: String = chars[start..i].iter().collect();
            let t = tok.trim();
            if !t.is_empty() {
                slots.push(t.to_string());
            }
        }
    }
    slots
}

// ---------------------------------------------------------------------------
// Parsing `statistic(...)` and `command(...)` options
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct StatSpec {
    stat: String,
    var: Option<String>,
    across: Vec<String>,
}

fn parse_statistic_option(inner: &str) -> Vec<StatSpec> {
    let (main_part, opt_part) = split_comma(inner);
    let mut across = Vec::new();
    for opt in split_option_tokens(opt_part) {
        if let Some(a_inner) = parse_paren_option(&opt, &["across"]) {
            for tok in split_spec_tokens(&a_inner) {
                for v in tok.split('#') {
                    let vn = v.trim();
                    if !vn.is_empty() {
                        across.push(vn.to_string());
                    }
                }
            }
        }
    }
    let parts = split_spec_tokens(main_part);
    let Some((raw_stat, rest_vars)) = parts.split_first() else {
        return Vec::new();
    };
    let stat = canonical_stat_name(raw_stat);
    if rest_vars.is_empty() {
        vec![StatSpec {
            stat,
            var: None,
            across,
        }]
    } else {
        rest_vars
            .iter()
            .map(|v| StatSpec {
                stat: stat.clone(),
                var: Some(v.clone()),
                across: across.clone(),
            })
            .collect()
    }
}

#[derive(Debug, Clone)]
enum CmdExp {
    EstStat(String), // "_r_b", "_r_se", etc.
    MatrixOrScalar { source: char, name: String },
    NamedExpr { name: String, expr: String },
}

#[derive(Debug, Clone)]
struct CommandSpec {
    explist: Vec<CmdExp>,
    command: String,
}

fn find_top_level_colon(s: &str) -> Option<usize> {
    let mut pd = 0usize;
    let mut in_quotes = false;
    for (idx, ch) in s.char_indices() {
        if ch == '"' {
            in_quotes = !in_quotes;
        } else if !in_quotes {
            if ch == '(' {
                pd += 1;
            } else if ch == ')' {
                pd = pd.saturating_sub(1);
            } else if ch == ':' && pd == 0 {
                return Some(idx);
            }
        }
    }
    None
}

fn parse_command_option(inner: &str) -> CommandSpec {
    let (exp_opt, cmd_str) = if let Some(pos) = find_top_level_colon(inner) {
        (Some(inner[..pos].trim()), inner[pos + 1..].trim())
    } else {
        (None, inner.trim())
    };
    let mut explist = Vec::new();
    if let Some(el) = exp_opt {
        for tok in split_spec_tokens(el) {
            if let Some(eq) = tok.find('=') {
                let name = tok[..eq].trim().to_string();
                let expr = tok[eq + 1..].trim().to_string();
                if !name.is_empty() && !expr.is_empty() {
                    explist.push(CmdExp::NamedExpr { name, expr });
                }
            } else if let Some(inner_r) = tok
                .strip_prefix("r(")
                .or_else(|| tok.strip_prefix("R("))
                .and_then(|s| s.strip_suffix(')'))
            {
                explist.push(CmdExp::MatrixOrScalar {
                    source: 'r',
                    name: inner_r.trim().to_string(),
                });
            } else if let Some(inner_e) = tok
                .strip_prefix("e(")
                .or_else(|| tok.strip_prefix("E("))
                .and_then(|s| s.strip_suffix(')'))
            {
                explist.push(CmdExp::MatrixOrScalar {
                    source: 'e',
                    name: inner_e.trim().to_string(),
                });
            } else {
                explist.push(CmdExp::EstStat(tok.trim().to_string()));
            }
        }
    }
    CommandSpec {
        explist,
        command: cmd_str.to_string(),
    }
}

fn parse_format_opt_args(inner: &str) -> (String, Vec<String>) {
    let (main, _opts) = split_comma(inner);
    let toks = split_quoted_tokens(main);
    let mut iter = toks.into_iter();
    let fmt = iter
        .next()
        .map(|s| strip_quotes(&s).to_string())
        .unwrap_or_default();
    let targets: Vec<String> = iter.map(|s| strip_quotes(&s).to_string()).collect();
    (fmt, targets)
}

fn inject_if_qualifier(cmd: &str, cond: &str) -> String {
    let (main, opts) = split_comma(cmd);
    let main_t = main.trim();
    let with_if = format!("{main_t} if ({cond})");
    if opts.trim().is_empty() {
        with_if
    } else {
        format!("{with_if}, {}", opts.trim())
    }
}

// ---------------------------------------------------------------------------
// Summary statistic computation
// ---------------------------------------------------------------------------

fn compute_summary_stat(
    dataset: &Dataset,
    stat: &str,
    var_name: Option<&str>,
    rows: &[usize],
) -> Result<(f64, bool), String> {
    match stat {
        "frequency" | "sumw" => {
            let n = rows.len() as f64;
            Ok((n, rows.is_empty()))
        }
        _ => {
            let vn = var_name
                .ok_or_else(|| rc_err(198, format!("table statistic({stat}) requires a variable")))?;
            let col = dataset.column_index(vn)?;
            let mut vals: Vec<f64> = rows
                .iter()
                .filter_map(|&r| dataset.rows[r][col].as_number())
                .collect();
            let n = vals.len();
            if stat == "count" {
                return Ok((n as f64, n == 0));
            }
            if n == 0 {
                return Ok((f64::NAN, false));
            }
            match stat {
                "first" => {
                    return Ok((
                        rows.first()
                            .and_then(|&r| dataset.rows[r][col].as_number())
                            .unwrap_or(f64::NAN),
                        false,
                    ));
                }
                "last" => {
                    return Ok((
                        rows.last()
                            .and_then(|&r| dataset.rows[r][col].as_number())
                            .unwrap_or(f64::NAN),
                        false,
                    ));
                }
                "firstnm" => return Ok((vals[0], false)),
                "lastnm" => return Ok((vals[n - 1], false)),
                _ => {}
            }
            let nf = n as f64;
            let sum: f64 = vals.iter().sum();
            let mean = sum / nf;
            vals.sort_by(f64::total_cmp);
            let out = match stat {
                "mean" => mean,
                "total" | "rawtotal" => sum,
                "min" => vals[0],
                "max" => vals[n - 1],
                "range" => vals[n - 1] - vals[0],
                "variance" => {
                    if n < 2 {
                        f64::NAN
                    } else {
                        vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)
                    }
                }
                "sd" => {
                    if n < 2 {
                        f64::NAN
                    } else {
                        (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt()
                    }
                }
                "semean" => {
                    if n < 2 {
                        f64::NAN
                    } else {
                        let sd =
                            (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0))
                                .sqrt();
                        sd / nf.sqrt()
                    }
                }
                "cv" => {
                    if n < 2 || mean == 0.0 {
                        f64::NAN
                    } else {
                        let sd =
                            (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0))
                                .sqrt();
                        sd / mean
                    }
                }
                "skewness" => {
                    let m2 = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / nf;
                    let m3 = vals.iter().map(|v| (v - mean).powi(3)).sum::<f64>() / nf;
                    if m2 > 0.0 {
                        m3 / m2.powf(1.5)
                    } else {
                        f64::NAN
                    }
                }
                "kurtosis" => {
                    let m2 = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / nf;
                    let m4 = vals.iter().map(|v| (v - mean).powi(4)).sum::<f64>() / nf;
                    if m2 > 0.0 {
                        m4 / (m2 * m2)
                    } else {
                        f64::NAN
                    }
                }
                "geomean" => {
                    if vals.iter().any(|&v| v <= 0.0) {
                        f64::NAN
                    } else {
                        (vals.iter().map(|v| v.ln()).sum::<f64>() / nf).exp()
                    }
                }
                "median" | "q2" => stata_percentile(&vals, 50.0),
                "q1" => stata_percentile(&vals, 25.0),
                "q3" => stata_percentile(&vals, 75.0),
                "iqr" => stata_percentile(&vals, 75.0) - stata_percentile(&vals, 25.0),
                other => {
                    if let Some(p_str) = other.strip_prefix('p') {
                        if let Ok(p) = p_str.parse::<f64>() {
                            if (0.0..=100.0).contains(&p) {
                                return Ok((stata_percentile(&vals, p), false));
                            }
                        }
                    }
                    return Err(rc_err(198, format!("table statistic '{stat}' is not implemented")));
                }
            };
            Ok((out, false))
        }
    }
}

/// Compute `r(table)` for `sktest` when `exec_sktest` does not populate `r_matrices["table"]`.
fn compute_sktest_r_table(dataset: &Dataset, mask: &[bool], cmd_str: &str) -> Result<StataMatrix, String> {
    let (main, options) = split_comma(cmd_str);
    let rest = split_word(main.trim()).1;
    let (varlist_str, _quals) = split_qualifiers(rest)?;
    let noadjust = split_option_tokens(options)
        .iter()
        .any(|o| o.eq_ignore_ascii_case("noadjust"));
    let cols = expand_varlist_columns(dataset, &varlist_str)?;
    let mut row_names = Vec::with_capacity(cols.len());
    let mut data = Vec::with_capacity(cols.len() * 5);

    for c in cols {
        let name = dataset.variables[c].name.clone();
        let vals: Vec<f64> = dataset
            .rows
            .iter()
            .enumerate()
            .filter(|&(r, _)| mask[r])
            .filter_map(|(_, row)| row[c].as_number())
            .collect();
        let n = vals.len();
        if n < 8 {
            return Err(format!("sktest requires at least 8 observations for {name}"));
        }
        let nf = n as f64;
        let mean = vals.iter().sum::<f64>() / nf;
        let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / nf;
        let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / nf;
        let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / nf;
        let g1 = m3 / m2.powf(1.5);
        let b2 = m4 / (m2 * m2);

        let y = g1 * (((nf + 1.0) * (nf + 3.0)) / (6.0 * (nf - 2.0))).sqrt();
        let beta2_g1 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
            / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
        let w2 = -1.0 + (2.0 * (beta2_g1 - 1.0)).sqrt();
        let delta = 1.0 / (0.5 * w2.ln()).sqrt();
        let alpha = (2.0 / (w2 - 1.0)).sqrt();
        let ya = y / alpha;
        let z1 = delta * (ya + (ya * ya + 1.0).sqrt()).ln();
        let p_skew = 2.0 * (1.0 - normal_cdf(z1.abs()));

        let e_b2 = 3.0 * (nf - 1.0) / (nf + 1.0);
        let var_b2 = (24.0 * nf * (nf - 2.0) * (nf - 3.0))
            / ((nf + 1.0).powi(2) * (nf + 3.0) * (nf + 5.0));
        let x_k = (b2 - e_b2) / var_b2.sqrt();
        let sqrt_beta1 = (6.0 * (nf * nf - 5.0 * nf + 2.0) / ((nf + 7.0) * (nf + 9.0)))
            * ((6.0 * (nf + 3.0) * (nf + 5.0)) / (nf * (nf - 2.0) * (nf - 3.0))).sqrt();
        let a_k = 6.0
            + (8.0 / sqrt_beta1)
                * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
        let inner = (1.0 - 2.0 / a_k) / (1.0 + x_k * (2.0 / (a_k - 4.0)).sqrt());
        let cbrt_inner = inner.signum() * inner.abs().powf(1.0 / 3.0);
        let z2 = ((1.0 - 2.0 / (9.0 * a_k)) - cbrt_inner) / (2.0 / (9.0 * a_k)).sqrt();
        let p_kurt = 2.0 * (1.0 - normal_cdf(z2.abs()));

        let k2_raw = z1 * z1 + z2 * z2;
        let (chi2, p_chi2) = if noadjust {
            (k2_raw, (-0.5 * k2_raw).exp())
        } else {
            let p_raw = (-0.5 * k2_raw).exp().clamp(1e-300, 1.0 - 1e-16);
            let zc = -normal_inv_cdf(p_raw);
            let lnn = nf.ln();
            let zt = 0.55 * nf.powf(0.2) - 0.21;
            let a1 = (-5.0 + 3.46 * lnn) * (-1.37 * lnn).exp();
            let b1 = 1.0 + (0.854 - 0.148 * lnn) * (-0.55 * lnn).exp();
            let denom = 1.0 - 2.37 * lnn;
            let a2 = a1 - (2.13 / denom) * zt;
            let b2_r = 2.13 / denom + b1;
            let z_adj = if zc < -1.0 {
                zc
            } else if zc < zt {
                a1 + b1 * zc
            } else {
                a2 + b2_r * zc
            };
            let p_adj = (1.0 - normal_cdf(z_adj)).clamp(1e-300, 1.0);
            (-2.0 * p_adj.ln(), p_adj)
        };

        row_names.push(name);
        data.extend_from_slice(&[nf, p_skew, p_kurt, chi2, p_chi2]);
    }
    let nrows = row_names.len();
    Ok(StataMatrix {
        rows: nrows,
        cols: 5,
        data,
        row_names,
        row_eqs: vec![String::new(); nrows],
        col_names: vec![
            "N".to_string(),
            "p_skew".to_string(),
            "p_kurt".to_string(),
            "chi2".to_string(),
            "p_chi2".to_string(),
        ],
        col_eqs: vec![String::new(); 5],
    })
}

fn resolve_r_scalar_with_alias(
    r_results: &HashMap<String, Cell>,
    name: &str,
) -> Option<f64> {
    if let Some(c) = r_results.get(name) {
        return c.as_number();
    }
    // Case-insensitive lookup
    for (k, v) in r_results {
        if k.eq_ignore_ascii_case(name) {
            return v.as_number();
        }
    }
    // Common `prtest` aliases: r(P1) -> r(P_1), r(P2) -> r(P_2), r(P_diff) -> r(P_1) - r(P_2)
    match name {
        "P1" | "p1" => r_results.get("P_1").and_then(Cell::as_number),
        "P2" | "p2" => r_results.get("P_2").and_then(Cell::as_number),
        "P_diff" | "p_diff" => {
            let p1 = r_results
                .get("P_1")
                .or_else(|| r_results.get("P1"))
                .and_then(Cell::as_number)?;
            let p2 = r_results
                .get("P_2")
                .or_else(|| r_results.get("P2"))
                .and_then(Cell::as_number)?;
            Some(p1 - p2)
        }
        _ => None,
    }
}

fn eval_cmd_expr(interp: &Interpreter, expr: &str) -> Result<f64, String> {
    let t = expr.trim();
    if let Some(inner) = t
        .strip_prefix("r(")
        .or_else(|| t.strip_prefix("R("))
        .and_then(|s| s.strip_suffix(')'))
    {
        if let Some(v) = resolve_r_scalar_with_alias(&interp.r_results, inner.trim()) {
            return Ok(v);
        }
    }
    if let Some(inner) = t
        .strip_prefix("e(")
        .or_else(|| t.strip_prefix("E("))
        .and_then(|s| s.strip_suffix(')'))
    {
        if let Some(v) = interp.e_results.get(inner.trim()).and_then(Cell::as_number) {
            return Ok(v);
        }
    }
    // General expression evaluation fallback
    let env = interp.scalar_env();
    match evaluate(t, &env)? {
        Cell::Number(v) => Ok(v),
        _ => Ok(f64::NAN),
    }
}

// ---------------------------------------------------------------------------
// Table Grid Rendering
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct RenderedRow {
    indent: usize,
    label: String,
    is_header: bool,
    tags: BTreeMap<String, String>,
}

#[derive(Debug, Clone)]
struct RenderedCol {
    /// Header text from top (outermost) to bottom (leaf).
    headers: Vec<String>,
    tags: BTreeMap<String, String>,
}

fn levels_for_factor(coll: &Collection, factor: &DimFactor, for_layout: bool) -> Vec<String> {
    if let Some(ref explicit) = factor.levels {
        return explicit
            .iter()
            .filter(|lv| {
                coll.dim_order
                    .get(&factor.dim)
                    .is_some_and(|all| all.iter().any(|a| a == *lv))
            })
            .cloned()
            .collect();
    }
    let Some(all) = coll.dim_order.get(&factor.dim) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    for lv in all {
        if lv == ".m" && !for_layout && !coll.total_allowed_for_dim(&factor.dim) {
            continue;
        }
        if lv == ".m" && for_layout && !coll.total_allowed_for_dim(&factor.dim) {
            continue;
        }
        out.push(lv.clone());
    }
    out
}

fn term_has_subset_filter(terms: &[LayoutTerm]) -> bool {
    terms
        .iter()
        .any(|t| t.factors.iter().any(|f| f.levels.is_some() && !is_meta_dim(&f.dim)))
}

fn expand_col_factors(
    coll: &Collection,
    factors: &[DimFactor],
    cur_headers: Vec<String>,
    cur_tags: BTreeMap<String, String>,
    is_layout: bool,
    out: &mut Vec<RenderedCol>,
) {
    let Some((first, rest)) = factors.split_first() else {
        out.push(RenderedCol {
            headers: cur_headers,
            tags: cur_tags,
        });
        return;
    };
    let levels = levels_for_factor(coll, first, is_layout);
    let show_title = coll.show_dim_title(&first.dim);
    let title = coll.get_dim_label(&first.dim);
    let hide_single_result = !is_layout
        && first.dim == "result"
        && levels.len() == 1
        && (!cur_headers.is_empty() || !rest.is_empty())
        && coll
            .header_styles
            .get("result")
            .is_none_or(|hs| hs.level_mode == LevelDisplayMode::Default);
    for lv in levels {
        let mut h = cur_headers.clone();
        if !hide_single_result {
            if show_title && lv != ".m" {
                h.push(title.clone());
            } else if show_title && lv == ".m" {
                h.push(String::new());
            }
            h.push(coll.get_level_label(&first.dim, &lv));
        }
        let mut t = cur_tags.clone();
        t.insert(first.dim.clone(), lv);
        expand_col_factors(coll, rest, h, t, is_layout, out);
    }
}

fn expand_row_factors(
    coll: &Collection,
    factors: &[DimFactor],
    indent: usize,
    cur_tags: BTreeMap<String, String>,
    col_specs: &[RenderedCol],
    is_layout: bool,
    out: &mut Vec<RenderedRow>,
) {
    let Some((first, rest)) = factors.split_first() else {
        return;
    };
    let levels = levels_for_factor(coll, first, is_layout);
    let show_title = coll.show_dim_title(&first.dim);
    let title = coll.get_dim_label(&first.dim);
    let is_last = rest.is_empty();

    if show_title && levels.iter().any(|l| l != ".m") {
        out.push(RenderedRow {
            indent,
            label: title,
            is_header: true,
            tags: cur_tags.clone(),
        });
    }
    let level_indent = if show_title { indent + 2 } else { indent };

    for lv in levels {
        let mut t = cur_tags.clone();
        t.insert(first.dim.clone(), lv.clone());
        let lbl = coll.get_level_label(&first.dim, &lv);

        if is_last {
            // Check whether this row has any matching item (avoid spurious statcmd/result rows).
            let has_any = if is_meta_dim(&first.dim) && first.dim == "statcmd" {
                col_specs.iter().any(|c| {
                    let mut q = t.clone();
                    for (k, v) in &c.tags {
                        q.insert(k.clone(), v.clone());
                    }
                    coll.find_item(&q).is_some()
                })
            } else {
                true
            };
            if has_any {
                out.push(RenderedRow {
                    indent: level_indent,
                    label: lbl,
                    is_header: false,
                    tags: t,
                });
            }
        } else if lv == ".m" {
            // Total row stops recursion (e.g. `sex = .m` prints a single Total leaf row)
            // when all remaining dimensions are also data dimensions.
            let rest_all_data = rest.iter().all(|f| !is_meta_dim(&f.dim));
            if rest_all_data {
                let mut total_tags = t.clone();
                for f in rest {
                    total_tags.insert(f.dim.clone(), ".m".to_string());
                }
                out.push(RenderedRow {
                    indent: level_indent,
                    label: "Total".to_string(),
                    is_header: false,
                    tags: total_tags,
                });
            } else {
                out.push(RenderedRow {
                    indent: level_indent,
                    label: lbl,
                    is_header: true,
                    tags: t.clone(),
                });
                expand_row_factors(coll, rest, level_indent + 2, t, col_specs, is_layout, out);
            }
        } else {
            // Filter child branch for `statcmd` so only relevant rows appear.
            let mut sub_rows = Vec::new();
            expand_row_factors(
                coll,
                rest,
                level_indent + 2,
                t.clone(),
                col_specs,
                is_layout,
                &mut sub_rows,
            );
            if !sub_rows.is_empty() {
                out.push(RenderedRow {
                    indent: level_indent,
                    label: lbl,
                    is_header: true,
                    tags: t,
                });
                out.extend(sub_rows);
            }
        }
    }
}

fn render_collection(
    coll: &Collection,
    is_collect_layout: bool,
    print_collect_header: bool,
) -> String {
    let has_subset =
        term_has_subset_filter(&coll.layout_rows) || term_has_subset_filter(&coll.layout_cols);
    let right_align_stub = matches!(coll.style_name.as_deref(), Some("table-right"));
    let is_reg3 = matches!(coll.style_name.as_deref(), Some("table-reg3"));

    // Expand columns
    let mut cols: Vec<RenderedCol> = Vec::new();
    if coll.layout_cols.is_empty() {
        cols.push(RenderedCol {
            headers: vec![String::new()],
            tags: BTreeMap::new(),
        });
    } else {
        for term in &coll.layout_cols {
            expand_col_factors(
                coll,
                &term.factors,
                Vec::new(),
                BTreeMap::new(),
                is_collect_layout,
                &mut cols,
            );
        }
    }
    if cols.is_empty() {
        cols.push(RenderedCol {
            headers: vec![String::new()],
            tags: BTreeMap::new(),
        });
    }

    // Expand rows
    let mut rows: Vec<RenderedRow> = Vec::new();
    if coll.layout_rows.is_empty() {
        rows.push(RenderedRow {
            indent: 0,
            label: String::new(),
            is_header: false,
            tags: BTreeMap::new(),
        });
    } else {
        for term in &coll.layout_rows {
            expand_row_factors(
                coll,
                &term.factors,
                0,
                BTreeMap::new(),
                &cols,
                is_collect_layout,
                &mut rows,
            );
        }
    }

    // Normalize column header depth
    let max_hdr_depth = cols.iter().map(|c| c.headers.len()).max().unwrap_or(1);
    for col in &mut cols {
        while col.headers.len() < max_hdr_depth {
            col.headers.insert(0, String::new());
        }
    }

    // Format cell strings
    let mut body_cells: Vec<Vec<String>> = Vec::with_capacity(rows.len());
    for row in &rows {
        if row.is_header {
            body_cells.push(vec![String::new(); cols.len()]);
            continue;
        }
        let mut line_cells = Vec::with_capacity(cols.len());
        for col in &cols {
            let mut query = BTreeMap::new();
            for (k, v) in &row.tags {
                query.insert(k.clone(), v.clone());
            }
            for (k, v) in &col.tags {
                query.insert(k.clone(), v.clone());
            }
            let text = if let Some(item) = coll.find_item(&query) {
                format_collection_cell(coll, item, is_collect_layout, has_subset)
            } else {
                String::new()
            };
            line_cells.push(text);
        }
        body_cells.push(line_cells);
    }

    // Determine row label text (for `table-reg3`, hide `_r_b`/`_r_se` subrow labels).
    let row_labels: Vec<String> = rows
        .iter()
        .map(|r| {
            if is_reg3 && !r.is_header {
                if let Some(res) = r.tags.get("result") {
                    if res == "_r_b" || res == "_r_se" {
                        return String::new();
                    }
                }
            }
            format!("{}{}", " ".repeat(r.indent), r.label)
        })
        .collect();

    let stub_width = row_labels
        .iter()
        .map(|s| s.chars().count())
        .max()
        .unwrap_or(0);

    let col_widths: Vec<usize> = (0..cols.len())
        .map(|j| {
            let leaf_hdr_w = cols[j]
                .headers
                .last()
                .map(|s| s.chars().count())
                .unwrap_or(0);
            let cell_w = body_cells
                .iter()
                .map(|r| r[j].chars().count())
                .max()
                .unwrap_or(0);
            leaf_hdr_w.max(cell_w).max(4)
        })
        .collect();

    let mut out = String::new();
    if print_collect_header {
        out.push_str(&format!("Collection: {}\n", coll.name));
        out.push_str(&format!("      Rows: {}\n", coll.raw_rowspec));
        out.push_str(&format!("   Columns: {}\n", coll.raw_colspec));
        out.push_str(&format!("   Table 1: {} x {}\n\n", rows.len(), cols.len()));
    }

    // Render column header rows (merge identical consecutive spans on upper header rows)
    let has_any_hdr = cols
        .iter()
        .any(|c| c.headers.iter().any(|h| !h.is_empty()));
    if has_any_hdr {
        for level in 0..max_hdr_depth {
            let mut line = String::new();
            line.push_str(&" ".repeat(stub_width));
            let is_leaf_level = level + 1 == max_hdr_depth;
            if is_leaf_level {
                for (j, col) in cols.iter().enumerate() {
                    let text = &col.headers[level];
                    let w = col_widths[j];
                    let pad = w.saturating_sub(text.chars().count());
                    line.push_str("   ");
                    line.push_str(&" ".repeat(pad));
                    line.push_str(text);
                }
            } else {
                let mut j = 0usize;
                while j < cols.len() {
                    let label = &cols[j].headers[level];
                    let mut end = j + 1;
                    while end < cols.len() && cols[end].headers[level] == *label && !label.is_empty()
                    {
                        end += 1;
                    }
                    let span_w: usize = (j..end).map(|k| 3 + col_widths[k]).sum();
                    if label.is_empty() {
                        line.push_str(&" ".repeat(span_w));
                    } else {
                        let l_len = label.chars().count();
                        let left_pad = span_w.saturating_sub(l_len) / 2;
                        let right_pad = span_w.saturating_sub(l_len).saturating_sub(left_pad);
                        line.push_str(&" ".repeat(left_pad));
                        line.push_str(label);
                        line.push_str(&" ".repeat(right_pad));
                    }
                    j = end;
                }
            }
            out.push_str(line.trim_end());
            out.push('\n');
        }
        out.push('\n');
    }

    // Render body rows
    for (i, row) in rows.iter().enumerate() {
        let lbl = &row_labels[i];
        let lbl_len = lbl.chars().count();
        let mut line = String::new();
        if right_align_stub && !row.is_header {
            line.push_str(&" ".repeat(stub_width.saturating_sub(lbl_len)));
            line.push_str(lbl);
        } else {
            line.push_str(lbl);
            line.push_str(&" ".repeat(stub_width.saturating_sub(lbl_len)));
        }
        if !row.is_header {
            for (j, text) in body_cells[i].iter().enumerate() {
                let w = col_widths[j];
                let pad = w.saturating_sub(text.chars().count());
                line.push_str("   ");
                line.push_str(&" ".repeat(pad));
                line.push_str(text);
            }
        }
        let trimmed = line.trim_end();
        if !trimmed.is_empty() || !row.is_header {
            out.push_str(trimmed);
            out.push('\n');
        }
    }

    out.trim_end_matches('\n').to_string()
}

// ---------------------------------------------------------------------------
// Core execution: `table` and `collect`
// ---------------------------------------------------------------------------

impl Interpreter {
    /// Stata 19 `[R] table`: flexible tables of frequencies, summaries, and command results.
    pub(super) fn exec_table_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options_raw) = split_comma(rest);
        let (main_no_wt, wt_clause) = split_weight_clause(main_raw.trim())?;
        let (specs_raw, qualifiers) = split_qualifiers(&main_no_wt)?;
        let slots = parse_table_main_slots(&specs_raw);

        let mut row_factors: Vec<DimFactor> = slots
            .first()
            .filter(|s| !s.is_empty())
            .map(|s| parse_table_dim_spec(s))
            .unwrap_or_default();
        let mut col_factors: Vec<DimFactor> = slots
            .get(1)
            .filter(|s| !s.is_empty())
            .map(|s| parse_table_dim_spec(s))
            .unwrap_or_default();
        let tab_factors: Vec<DimFactor> = slots
            .get(2)
            .filter(|s| !s.is_empty())
            .map(|s| parse_table_dim_spec(s))
            .unwrap_or_default();

        // Parse options
        let mut stat_specs: Vec<StatSpec> = Vec::new();
        let mut cmd_specs: Vec<CommandSpec> = Vec::new();
        let mut global_nformat: Option<String> = None;
        let mut dim_level_nformat: HashMap<(String, String), String> = HashMap::new();
        let mut global_sformat: Option<String> = None;
        let mut dim_level_sformat: HashMap<(String, String), String> = HashMap::new();
        let mut include_missing = false;
        let mut zerocounts = false;
        let mut nototals = false;
        let mut totals_dims: Option<Vec<Vec<String>>> = None;
        let mut coll_name = "Table".to_string();
        let mut append = false;
        let mut style_name: Option<String> = None;
        let mut title: Option<String> = None;

        for opt in split_option_tokens(options_raw) {
            if let Some(inner) = parse_paren_option(&opt, &["statistic", "stat", "stats"]) {
                stat_specs.extend(parse_statistic_option(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["command", "cmd"]) {
                cmd_specs.push(parse_command_option(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["nformat", "format"]) {
                let (fmt, targets) = parse_format_opt_args(&inner);
                if !fmt.is_empty() {
                    if targets.is_empty() {
                        global_nformat = Some(fmt);
                    } else {
                        for t in targets {
                            let canon = canonical_stat_name(&t);
                            dim_level_nformat.insert(("result".to_string(), canon.clone()), fmt.clone());
                            if canon != t {
                                dim_level_nformat.insert(("result".to_string(), t), fmt.clone());
                            }
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sformat"]) {
                let (fmt, targets) = parse_format_opt_args(&inner);
                if !fmt.is_empty() {
                    if targets.is_empty() {
                        global_sformat = Some(fmt);
                    } else {
                        for t in targets {
                            let canon = canonical_stat_name(&t);
                            dim_level_sformat.insert(("result".to_string(), canon.clone()), fmt.clone());
                            if canon != t {
                                dim_level_sformat.insert(("result".to_string(), t), fmt.clone());
                            }
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["totals", "total"]) {
                let mut groups = Vec::new();
                for tok in split_spec_tokens(&inner) {
                    let g: Vec<String> = tok
                        .split('#')
                        .map(|s| s.trim().to_string())
                        .filter(|s| !s.is_empty())
                        .collect();
                    if !g.is_empty() {
                        groups.push(g);
                    }
                }
                totals_dims = Some(groups);
            } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
                let n = strip_quotes(inner.trim()).trim();
                if !n.is_empty() {
                    coll_name = n.to_string();
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["style"]) {
                let (sname, _) = split_comma(&inner);
                let s = strip_quotes(sname.trim()).trim();
                if !s.is_empty() {
                    style_name = Some(s.to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title = Some(strip_quotes(inner.trim()).to_string());
            } else if opt.eq_ignore_ascii_case("missing") {
                include_missing = true;
            } else if opt.eq_ignore_ascii_case("zerocounts") || opt.eq_ignore_ascii_case("zerocount") {
                zerocounts = true;
            } else if opt.eq_ignore_ascii_case("nototals") || opt.eq_ignore_ascii_case("nototal") {
                nototals = true;
            } else if opt.eq_ignore_ascii_case("append") {
                append = true;
            } else if opt.eq_ignore_ascii_case("replace")
                || opt.eq_ignore_ascii_case("wrapnotes")
                || opt.eq_ignore_ascii_case("nowrapnotes")
            {
                // accepted flags
            } else if parse_paren_option(
                &opt,
                &[
                    "note",
                    "titlestyles",
                    "notestyles",
                    "export",
                    "label",
                    "markvar",
                    "stars",
                    "cidelimiter",
                    "expected",
                ],
            )
            .is_some()
            {
                // accepted formatting/metadata options
            } else {
                return Err(rc_err(198, format!("table option is not implemented: {opt}")));
            }
        }

        // Default statistic is `frequency` when neither `statistic()` nor `command()` is given.
        if stat_specs.is_empty() && cmd_specs.is_empty() {
            stat_specs.push(StatSpec {
                stat: "frequency".to_string(),
                var: None,
                across: Vec::new(),
            });
        }

        // Auto-place `result` / `var` / `statcmd` into layout if omitted.
        let has_result_in_layout = row_factors.iter().any(|f| f.dim == "result")
            || col_factors.iter().any(|f| f.dim == "result")
            || tab_factors.iter().any(|f| f.dim == "result");
        let has_var_in_layout = row_factors.iter().any(|f| f.dim == "var")
            || col_factors.iter().any(|f| f.dim == "var")
            || tab_factors.iter().any(|f| f.dim == "var");
        let has_statcmd_in_layout = row_factors.iter().any(|f| f.dim == "statcmd")
            || col_factors.iter().any(|f| f.dim == "statcmd")
            || tab_factors.iter().any(|f| f.dim == "statcmd");
        let has_colname_in_layout = row_factors.iter().any(|f| f.dim == "colname")
            || col_factors.iter().any(|f| f.dim == "colname")
            || tab_factors.iter().any(|f| f.dim == "colname");

        let has_both_cmd_and_stat = !cmd_specs.is_empty() && !stat_specs.is_empty();
        if has_both_cmd_and_stat && has_colname_in_layout && !has_statcmd_in_layout {
            row_factors.push(DimFactor {
                dim: "statcmd".to_string(),
                levels: None,
            });
        }
        let has_stat_vars = stat_specs.iter().any(|s| s.var.is_some());
        if !has_var_in_layout && has_stat_vars && cmd_specs.is_empty() && !has_result_in_layout {
            let distinct_vars: Vec<String> = {
                let mut seen = Vec::new();
                for s in &stat_specs {
                    if let Some(ref v) = s.var {
                        if !seen.contains(v) {
                            seen.push(v.clone());
                        }
                    }
                }
                seen
            };
            if distinct_vars.len() > 1 {
                if row_factors.is_empty() {
                    row_factors.push(DimFactor {
                        dim: "var".to_string(),
                        levels: None,
                    });
                } else if col_factors.is_empty() {
                    col_factors.push(DimFactor {
                        dim: "var".to_string(),
                        levels: None,
                    });
                } else {
                    col_factors.push(DimFactor {
                        dim: "var".to_string(),
                        levels: None,
                    });
                }
            }
        }
        let distinct_stats: Vec<String> = {
            let mut seen = Vec::new();
            for s in &stat_specs {
                if !seen.contains(&s.stat) {
                    seen.push(s.stat.clone());
                }
            }
            seen
        };
        if !has_result_in_layout && distinct_stats.len() > 1 && cmd_specs.is_empty() {
            if row_factors.is_empty() || !col_factors.is_empty() {
                row_factors.push(DimFactor {
                    dim: "result".to_string(),
                    levels: None,
                });
            } else {
                col_factors.push(DimFactor {
                    dim: "result".to_string(),
                    levels: None,
                });
            }
        }

        // Collect dataset metadata & active mask
        let (var_labels, mask, data_dim_names, dim_cols, dim_levels, active_rows) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;

            let mut var_labels = HashMap::new();
            for v in &dataset.variables {
                if !v.label.is_empty() {
                    var_labels.insert(v.name.clone(), normalize_dashes(&v.label));
                }
            }

            // Data (categorical) dimensions are any non-meta dimensions in row/col/tab.
            let mut data_dim_names: Vec<String> = Vec::new();
            for f in row_factors
                .iter()
                .chain(col_factors.iter())
                .chain(tab_factors.iter())
            {
                if !is_meta_dim(&f.dim) && !data_dim_names.contains(&f.dim) {
                    data_dim_names.push(f.dim.clone());
                }
            }
            let dim_cols: Vec<usize> = data_dim_names
                .iter()
                .map(|n| dataset.column_index(n))
                .collect::<Result<Vec<_>, _>>()?;

            // Optional frequency-weight column `[fw=var]`.
            let fw_col = match &wt_clause {
                Some((WeightKind::FWeight, wvar)) => Some(dataset.column_index(wvar.trim())?),
                Some(_) => {
                    return Err(rc_err(101, "only frequency weights are supported in table"));
                }
                None => None,
            };

            // Filter rows: respect `if`/`in` and exclude missing in any data dim unless `missing`.
            let mut active_rows: Vec<usize> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if !include_missing && dim_cols.iter().any(|&c| dataset.rows[r][c].is_missing()) {
                    continue;
                }
                if let Some(wc) = fw_col {
                    match dataset.rows[r][wc].as_number() {
                        Some(w) if w.is_finite() && w >= 0.0 && (w - w.round()).abs() < 1e-9 => {
                            let cnt = w.round() as usize;
                            active_rows.extend(std::iter::repeat_n(r, cnt));
                        }
                        Some(_) => {
                            return Err(rc_err(401, "may not use noninteger or negative frequency weights"));
                        }
                        None => continue,
                    }
                } else {
                    active_rows.push(r);
                }
            }

            // Sorted unique levels per categorical dimension
            let mut dim_levels: Vec<Vec<Cell>> = Vec::with_capacity(dim_cols.len());
            for &c in &dim_cols {
                let mut uniq: Vec<Cell> = Vec::new();
                for &r in &active_rows {
                    let cell = &dataset.rows[r][c];
                    if !uniq.iter().any(|u| compare_cells(u, cell).is_eq()) {
                        uniq.push(cell.clone());
                    }
                }
                uniq.sort_by(compare_cells);
                dim_levels.push(uniq);
            }

            (var_labels, mask, data_dim_names, dim_cols, dim_levels, active_rows)
        };

        let n_obs_total = active_rows.len();

        // Build or fetch collection
        let mut coll = if append {
            COLLECTIONS.with(|store| {
                let st = store.borrow();
                st.collections
                    .get(&coll_name)
                    .cloned()
                    .unwrap_or_else(|| Collection::new(coll_name.clone()))
            })
        } else {
            Collection::new(coll_name.clone())
        };
        coll.is_from_append = append || coll.is_from_append;
        for (k, v) in var_labels {
            coll.var_labels.insert(k, v);
        }
        coll.zerocounts = zerocounts;
        coll.nototals = nototals;
        coll.totals_dims = totals_dims;
        if let Some(sn) = style_name {
            coll.style_name = Some(sn);
        }
        if let Some(nf) = global_nformat {
            coll.global_nformat = Some(nf);
        }
        for (k, v) in dim_level_nformat {
            coll.dim_level_nformat.insert(k, v);
        }
        if let Some(sf) = global_sformat {
            coll.global_sformat = Some(sf);
        }
        for (k, v) in dim_level_sformat {
            coll.dim_level_sformat.insert(k, v);
        }
        coll.layout_rows = if row_factors.is_empty() {
            Vec::new()
        } else {
            vec![LayoutTerm {
                factors: row_factors.clone(),
            }]
        };
        coll.layout_cols = if col_factors.is_empty() {
            Vec::new()
        } else {
            vec![LayoutTerm {
                factors: col_factors.clone(),
            }]
        };
        coll.layout_tabs = if tab_factors.is_empty() {
            Vec::new()
        } else {
            vec![LayoutTerm {
                factors: tab_factors.clone(),
            }]
        };
        coll.raw_rowspec = slots.first().cloned().unwrap_or_default();
        coll.raw_colspec = slots.get(1).cloned().unwrap_or_default();
        coll.raw_tabspec = slots.get(2).cloned().unwrap_or_default();

        // Populate dimension level orders & labels for categorical dimensions
        {
            let dataset = self.dataset.as_ref().unwrap();
            for (d_idx, dname) in data_dim_names.iter().enumerate() {
                let col = dim_cols[d_idx];
                let dlabel = dataset.variables[col].label.clone();
                if !dlabel.is_empty() {
                    coll.dim_labels
                        .insert(dname.clone(), normalize_dashes(&dlabel));
                }
                for lv_cell in &dim_levels[d_idx] {
                    let key = cell_key_string(lv_cell);
                    let lbl = lookup_cell_label(dataset, col, lv_cell);
                    coll.ensure_dim_level(dname, &key);
                    coll.set_level_label(dname, &key, lbl);
                }
                if !coll.nototals && coll.total_allowed_for_dim(dname) {
                    coll.ensure_dim_level(dname, ".m");
                    coll.set_level_label(dname, ".m", "Total".to_string());
                }
            }
        }

        // Helper: generate all level assignments (including `.m` totals where allowed)
        let mut combos: Vec<Vec<Option<Cell>>> = vec![Vec::new()];
        for (d_idx, _dname) in data_dim_names.iter().enumerate() {
            let mut next = Vec::new();
            for base in &combos {
                for lv in &dim_levels[d_idx] {
                    let mut c = base.clone();
                    c.push(Some(lv.clone()));
                    next.push(c);
                }
                if !coll.nototals {
                    let mut c = base.clone();
                    c.push(None); // `.m` total
                    next.push(c);
                }
            }
            combos = next;
        }

        // Compute `statistic(...)` items
        if !stat_specs.is_empty() {
            let dataset = self.dataset.as_ref().unwrap();
            let subset_for = |combo: &[Option<Cell>]| -> Vec<usize> {
                active_rows
                    .iter()
                    .copied()
                    .filter(|&r| {
                        combo.iter().enumerate().all(|(d_idx, lv_opt)| match lv_opt {
                            None => true,
                            Some(target) => compare_cells(&dataset.rows[r][dim_cols[d_idx]], target).is_eq(),
                        })
                    })
                    .collect()
            };

            let all_has_var_dim = has_var_in_layout
                || col_factors.iter().any(|f| f.dim == "var")
                || row_factors.iter().any(|f| f.dim == "var");
            let all_has_statcmd_dim = col_factors.iter().any(|f| f.dim == "statcmd")
                || row_factors.iter().any(|f| f.dim == "statcmd");

            // Pre-collect factor levels for any `fv*` statistic.
            let mut fv_levels_map: HashMap<String, (usize, Vec<Cell>)> = HashMap::new();
            for sp in &stat_specs {
                if sp.stat.starts_with("fv") {
                    if let Some(ref vn) = sp.var {
                        if !fv_levels_map.contains_key(vn) {
                            let c = dataset.column_index(vn)?;
                            let mut uniq = Vec::new();
                            for &r in &active_rows {
                                let cell = &dataset.rows[r][c];
                                if (include_missing || !cell.is_missing())
                                    && !uniq.iter().any(|u| compare_cells(u, cell).is_eq())
                                {
                                    uniq.push(cell.clone());
                                }
                            }
                            uniq.sort_by(compare_cells);
                            fv_levels_map.insert(vn.clone(), (c, uniq));
                        }
                    }
                }
            }

            for sp in &stat_specs {
                coll.ensure_dim_level("result", &sp.stat);
                coll.set_level_label("result", &sp.stat, default_result_label(&sp.stat));
                if all_has_statcmd_dim {
                    let sc_key = format!("stat_{}", sp.stat);
                    coll.ensure_dim_level("statcmd", &sc_key);
                    coll.set_level_label("statcmd", &sc_key, default_result_label(&sp.stat));
                }

                for combo in &combos {
                    let marginal_dims: Vec<String> = combo
                        .iter()
                        .enumerate()
                        .filter_map(|(i, lv)| {
                            if lv.is_none() {
                                Some(data_dim_names[i].clone())
                            } else {
                                None
                            }
                        })
                        .collect();
                    if !coll.total_allowed_for_set(&marginal_dims) {
                        continue;
                    }

                    let mut base_tags = BTreeMap::new();
                    for (d_idx, dname) in data_dim_names.iter().enumerate() {
                        let key = match &combo[d_idx] {
                            Some(c) => cell_key_string(c),
                            None => ".m".to_string(),
                        };
                        base_tags.insert(dname.clone(), key);
                    }
                    base_tags.insert("result".to_string(), sp.stat.clone());

                    let rows = subset_for(combo);

                    if sp.stat == "percent"
                        || sp.stat == "rawpercent"
                        || sp.stat == "proportion"
                        || sp.stat == "rawproportion"
                    {
                        let denom_combo: Vec<Option<Cell>> = combo
                            .iter()
                            .enumerate()
                            .map(|(i, lv)| {
                                if sp.across.is_empty()
                                    || sp.across.iter().any(|a| a == &data_dim_names[i])
                                {
                                    None
                                } else {
                                    lv.clone()
                                }
                            })
                            .collect();
                        let num = rows.len() as f64;
                        let denom = subset_for(&denom_combo).len() as f64;
                        let is_zero = num == 0.0;
                        let val = if denom > 0.0 {
                            if is_percent_stat(&sp.stat) {
                                100.0 * num / denom
                            } else {
                                num / denom
                            }
                        } else {
                            f64::NAN
                        };
                        coll.upsert_item(CollectionItem {
                            tags: base_tags,
                            value: val,
                            is_zero_count: is_zero,
                            result_kind: sp.stat.clone(),
                        });
                    } else if sp.stat.starts_with("fv") {
                        let vn = sp.var.as_deref().ok_or_else(|| {
                            rc_err(198, format!("table statistic({}) requires a variable", sp.stat))
                        })?;
                        let (vcol, flevels) = &fv_levels_map[vn];
                        let denom = rows
                            .iter()
                            .filter(|&&r| include_missing || !dataset.rows[r][*vcol].is_missing())
                            .count() as f64;
                        for flv in flevels {
                            let fkey = format!("{}.{vn}", cell_key_string(flv));
                            let flbl = format!(
                                "{} {}",
                                coll.var_labels.get(vn).map(String::as_str).unwrap_or(vn),
                                lookup_cell_label(dataset, *vcol, flv)
                            );
                            if all_has_var_dim {
                                coll.ensure_dim_level("var", &fkey);
                                coll.set_level_label("var", &fkey, flbl);
                            }
                            let cnt = rows
                                .iter()
                                .filter(|&&r| compare_cells(&dataset.rows[r][*vcol], flv).is_eq())
                                .count() as f64;
                            let val = if sp.stat.contains("percent") {
                                if denom > 0.0 {
                                    100.0 * cnt / denom
                                } else {
                                    f64::NAN
                                }
                            } else if sp.stat.contains("proportion") {
                                if denom > 0.0 {
                                    cnt / denom
                                } else {
                                    f64::NAN
                                }
                            } else {
                                cnt
                            };
                            let mut tags = base_tags.clone();
                            if all_has_var_dim {
                                tags.insert("var".to_string(), fkey);
                            }
                            coll.upsert_item(CollectionItem {
                                tags,
                                value: val,
                                is_zero_count: cnt == 0.0,
                                result_kind: sp.stat.clone(),
                            });
                        }
                    } else {
                        let (val, is_zero) =
                            compute_summary_stat(dataset, &sp.stat, sp.var.as_deref(), &rows)?;
                        let mut tags = base_tags.clone();
                        if let Some(ref vn) = sp.var {
                            if all_has_var_dim {
                                let vlbl = coll
                                    .var_labels
                                    .get(vn)
                                    .cloned()
                                    .unwrap_or_else(|| vn.clone());
                                coll.ensure_dim_level("var", vn);
                                coll.set_level_label("var", vn, vlbl);
                                tags.insert("var".to_string(), vn.clone());
                            }
                            if all_has_statcmd_dim {
                                let sc_key = format!("stat_{}", sp.stat);
                                tags.insert("statcmd".to_string(), sc_key);
                                tags.insert("colname".to_string(), vn.clone());
                                let vlbl = coll
                                    .var_labels
                                    .get(vn)
                                    .cloned()
                                    .unwrap_or_else(|| vn.clone());
                                coll.ensure_dim_level("colname", vn);
                                coll.set_level_label("colname", vn, vlbl);
                            }
                        }
                        coll.upsert_item(CollectionItem {
                            tags,
                            value: val,
                            is_zero_count: is_zero,
                            result_kind: sp.stat.clone(),
                        });
                    }
                }
            }
        }

        // Compute `command(...)` items
        if !cmd_specs.is_empty() {
            let all_has_statcmd_dim = col_factors.iter().any(|f| f.dim == "statcmd")
                || row_factors.iter().any(|f| f.dim == "statcmd");

            for (cmd_i, cspec) in cmd_specs.iter().enumerate() {
                let cmd_idx = (cmd_i + 1).to_string();
                coll.ensure_dim_level("command", &cmd_idx);
                if !coll.level_labels.contains_key(&("command".to_string(), cmd_idx.clone())) {
                    coll.set_level_label("command", &cmd_idx, cspec.command.clone());
                }
                if all_has_statcmd_dim {
                    let sc_key = format!("cmd{cmd_idx}");
                    coll.ensure_dim_level("statcmd", &sc_key);
                    coll.set_level_label("statcmd", &sc_key, cspec.command.clone());
                }

                for combo in &combos {
                    let marginal_dims: Vec<String> = combo
                        .iter()
                        .enumerate()
                        .filter_map(|(i, lv)| {
                            if lv.is_none() {
                                Some(data_dim_names[i].clone())
                            } else {
                                None
                            }
                        })
                        .collect();
                    if !coll.total_allowed_for_set(&marginal_dims) {
                        continue;
                    }

                    // Build combined `if` condition for this subgroup + table's `if` qualifier.
                    let mut cond_parts: Vec<String> = Vec::new();
                    if let Some(ref c) = qualifiers.condition {
                        cond_parts.push(format!("({c})"));
                    }
                    for (d_idx, dname) in data_dim_names.iter().enumerate() {
                        if let Some(ref lv_cell) = combo[d_idx] {
                            cond_parts.push(cell_stata_filter_expr(dname, lv_cell));
                        }
                    }
                    let eff_cmd = if cond_parts.is_empty() {
                        cspec.command.clone()
                    } else {
                        inject_if_qualifier(&cspec.command, &cond_parts.join(" & "))
                    };

                    // Clear previous r() so we read fresh results from this command.
                    self.r_results.clear();
                    self.r_matrices.clear();
                    self.exec_command(&eff_cmd, true)?;

                    let mut base_tags = BTreeMap::new();
                    for (d_idx, dname) in data_dim_names.iter().enumerate() {
                        let key = match &combo[d_idx] {
                            Some(c) => cell_key_string(c),
                            None => ".m".to_string(),
                        };
                        base_tags.insert(dname.clone(), key);
                    }
                    base_tags.insert("command".to_string(), cmd_idx.clone());
                    if all_has_statcmd_dim {
                        base_tags.insert("statcmd".to_string(), format!("cmd{cmd_idx}"));
                    }

                    let cmd_word = split_word(cspec.command.trim()).0.to_ascii_lowercase();

                    if cspec.explist.is_empty() {
                        // Default: `_r_b` if `r(table)` exists (estimation command), else all r() scalars.
                        if let Some(rtab) = self.r_matrices.get("table").cloned() {
                            coll.ensure_dim_level("result", "_r_b");
                            coll.set_level_label("result", "_r_b", default_result_label("_r_b"));
                            for j in 0..rtab.cols {
                                let pname = rtab.col_names.get(j).cloned().unwrap_or_default();
                                let plbl = factor_term_label(self.dataset.as_ref(), &pname);
                                coll.ensure_dim_level("colname", &pname);
                                coll.set_level_label("colname", &pname, plbl);
                                let mut tags = base_tags.clone();
                                tags.insert("colname".to_string(), pname);
                                tags.insert("result".to_string(), "_r_b".to_string());
                                let val = rtab.get(0, j);
                                coll.upsert_item(CollectionItem {
                                    tags,
                                    value: val,
                                    is_zero_count: false,
                                    result_kind: "_r_b".to_string(),
                                });
                            }
                        } else {
                            let mut keys: Vec<String> = self.r_results.keys().cloned().collect();
                            keys.sort();
                            for k in keys {
                                if let Some(val) = self.r_results.get(&k).and_then(Cell::as_number) {
                                    coll.ensure_dim_level("result", &k);
                                    if !coll.level_labels.contains_key(&("result".to_string(), k.clone())) {
                                        coll.set_level_label("result", &k, k.clone());
                                    }
                                    let mut tags = base_tags.clone();
                                    tags.insert("result".to_string(), k.clone());
                                    coll.upsert_item(CollectionItem {
                                        tags,
                                        value: val,
                                        is_zero_count: false,
                                        result_kind: k,
                                    });
                                }
                            }
                        }
                    } else {
                        for exp_item in &cspec.explist {
                            match exp_item {
                                CmdExp::EstStat(stat_tok) => {
                                    let row_idx = match stat_tok.as_str() {
                                        "_r_b" => Some(0usize),
                                        "_r_se" => Some(1),
                                        "_r_z" | "_r_t" => Some(2),
                                        "_r_p" => Some(3),
                                        "_r_lb" => Some(4),
                                        "_r_ub" => Some(5),
                                        _ => None,
                                    };
                                    if let (Some(ri), Some(rtab)) = (row_idx, self.r_matrices.get("table").cloned()) {
                                        if ri < rtab.rows {
                                            coll.ensure_dim_level("result", stat_tok);
                                            coll.set_level_label(
                                                "result",
                                                stat_tok,
                                                default_result_label(stat_tok),
                                            );
                                            for j in 0..rtab.cols {
                                                let pname = rtab.col_names.get(j).cloned().unwrap_or_default();
                                                let plbl = factor_term_label(self.dataset.as_ref(), &pname);
                                                coll.ensure_dim_level("colname", &pname);
                                                coll.set_level_label("colname", &pname, plbl);
                                                let mut tags = base_tags.clone();
                                                tags.insert("colname".to_string(), pname);
                                                tags.insert("result".to_string(), stat_tok.clone());
                                                let val = rtab.get(ri, j);
                                                coll.upsert_item(CollectionItem {
                                                    tags,
                                                    value: val,
                                                    is_zero_count: false,
                                                    result_kind: stat_tok.clone(),
                                                });
                                            }
                                        }
                                    }
                                }
                                CmdExp::MatrixOrScalar { source, name } => {
                                    let mat_opt = if *source == 'r' {
                                        self.r_matrices.get(name).cloned().or_else(|| {
                                            if name.eq_ignore_ascii_case("table") && cmd_word == "sktest" {
                                                self.dataset.as_ref().and_then(|ds| {
                                                    compute_sktest_r_table(ds, &mask, &cspec.command).ok()
                                                })
                                            } else {
                                                None
                                            }
                                        })
                                    } else {
                                        self.e_matrices.get(name).cloned()
                                    };

                                    if let Some(mat) = mat_opt {
                                        for r in 0..mat.rows {
                                            let rname = mat
                                                .row_names
                                                .get(r)
                                                .cloned()
                                                .unwrap_or_else(|| format!("r{}", r + 1));
                                            let rlbl = factor_term_label(self.dataset.as_ref(), &rname);
                                            coll.ensure_dim_level("rowname", &rname);
                                            if !coll.level_labels.contains_key(&("rowname".to_string(), rname.clone())) {
                                                coll.set_level_label("rowname", &rname, rlbl);
                                            }
                                            for c in 0..mat.cols {
                                                let cname = mat
                                                    .col_names
                                                    .get(c)
                                                    .cloned()
                                                    .unwrap_or_else(|| format!("c{}", c + 1));
                                                coll.ensure_dim_level("colname", &cname);
                                                if !coll.level_labels.contains_key(&("colname".to_string(), cname.clone())) {
                                                    coll.set_level_label("colname", &cname, cname.clone());
                                                }
                                                let mut tags = base_tags.clone();
                                                tags.insert("rowname".to_string(), rname.clone());
                                                tags.insert("colname".to_string(), cname.clone());
                                                let val = mat.get(r, c);
                                                coll.upsert_item(CollectionItem {
                                                    tags,
                                                    value: val,
                                                    is_zero_count: false,
                                                    result_kind: cname,
                                                });
                                            }
                                        }
                                    } else {
                                        let val = if *source == 'r' {
                                            resolve_r_scalar_with_alias(&self.r_results, name)
                                                .unwrap_or(f64::NAN)
                                        } else {
                                            self.e_results
                                                .get(name)
                                                .and_then(Cell::as_number)
                                                .unwrap_or(f64::NAN)
                                        };
                                        coll.ensure_dim_level("result", name);
                                        if !coll.level_labels.contains_key(&("result".to_string(), name.clone())) {
                                            coll.set_level_label("result", name, name.clone());
                                        }
                                        let mut tags = base_tags.clone();
                                        tags.insert("result".to_string(), name.clone());
                                        coll.upsert_item(CollectionItem {
                                            tags,
                                            value: val,
                                            is_zero_count: false,
                                            result_kind: name.clone(),
                                        });
                                    }
                                }
                                CmdExp::NamedExpr { name, expr } => {
                                    let val = eval_cmd_expr(self, expr)?;
                                    coll.ensure_dim_level("result", name);
                                    if !coll.level_labels.contains_key(&("result".to_string(), name.clone())) {
                                        coll.set_level_label("result", name, name.clone());
                                    }
                                    let mut tags = base_tags.clone();
                                    tags.insert("result".to_string(), name.clone());
                                    coll.upsert_item(CollectionItem {
                                        tags,
                                        value: val,
                                        is_zero_count: false,
                                        result_kind: name.clone(),
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }

        // Persist collection and make it current
        let rendered = render_collection(&coll, false, false);
        COLLECTIONS.with(|store| {
            let mut st = store.borrow_mut();
            st.current = coll_name.clone();
            st.collections.insert(coll_name, coll);
        });

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n_obs_total as f64));

        if !quiet {
            if let Some(t) = title {
                println!("{t}");
                println!();
            }
            println!("{rendered}");
        }
        Ok(())
    }

    /// Stata 19 `[TABLES] collect` suite (`label`, `style`, `layout`, `preview`, etc.).
    pub(super) fn exec_collect(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd_raw, after_sub) = split_word(rest.trim());
        let subcmd = subcmd_raw.to_ascii_lowercase();
        if subcmd.is_empty() {
            return Err(rc_err(198, "collect requires a subcommand"));
        }

        match subcmd.as_str() {
            "preview" => {
                let (_, opts) = split_comma(after_sub);
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                let rendered = COLLECTIONS.with(|store| {
                    let st = store.borrow();
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    st.collections
                        .get(target)
                        .map(|c| render_collection(c, false, false))
                });
                let Some(text) = rendered else {
                    return Err(rc_err(111, "collection not found"));
                };
                if !quiet {
                    println!("{text}");
                }
                Ok(())
            }
            "layout" => {
                let (main, opts) = split_comma(after_sub);
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                let slots = parse_table_main_slots(main);
                let rendered = COLLECTIONS.with(|store| {
                    let mut st = store.borrow_mut();
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    if let Some(r) = slots.first() {
                        coll.raw_rowspec = r.clone();
                        coll.layout_rows = parse_collect_layout_spec(r);
                    }
                    if let Some(c) = slots.get(1) {
                        coll.raw_colspec = c.clone();
                        coll.layout_cols = parse_collect_layout_spec(c);
                    }
                    if let Some(t) = slots.get(2) {
                        coll.raw_tabspec = t.clone();
                        coll.layout_tabs = parse_collect_layout_spec(t);
                    }
                    Ok(render_collection(coll, true, true))
                })?;
                if !quiet {
                    println!("{rendered}");
                }
                Ok(())
            }
            "label" => {
                let (kind_raw, after_kind) = split_word(after_sub.trim());
                let kind = kind_raw.to_ascii_lowercase();
                let (main, opts) = split_comma(after_kind);
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                COLLECTIONS.with(|store| {
                    let mut st = store.borrow_mut();
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    match kind.as_str() {
                        "levels" => {
                            let toks = split_quoted_tokens(main);
                            if toks.len() < 3 {
                                return Ok(());
                            }
                            let dim = strip_quotes(&toks[0]).to_string();
                            let mut idx = 1usize;
                            while idx + 1 < toks.len() {
                                let lvl = strip_quotes(&toks[idx]).to_string();
                                let lbl = strip_quotes(&toks[idx + 1]).to_string();
                                let canon = if dim == "result" {
                                    canonical_stat_name(&lvl)
                                } else {
                                    lvl.clone()
                                };
                                coll.set_level_label(&dim, &canon, lbl.clone());
                                if canon != lvl {
                                    coll.set_level_label(&dim, &lvl, lbl);
                                }
                                idx += 2;
                            }
                            Ok(())
                        }
                        "dim" | "dimension" => {
                            let toks = split_quoted_tokens(main);
                            if toks.len() >= 2 {
                                let dim = strip_quotes(&toks[0]).to_string();
                                let lbl = strip_quotes(&toks[1]).to_string();
                                coll.dim_labels.insert(dim, lbl);
                            }
                            Ok(())
                        }
                        _ => Ok(()),
                    }
                })
            }
            "style" => {
                let (kind_raw, after_kind) = split_word(after_sub.trim());
                let kind = kind_raw.to_ascii_lowercase();
                let (main, opts) = split_comma(after_kind);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override = None;
                for opt in &opt_tokens {
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                COLLECTIONS.with(|store| {
                    let mut st = store.borrow_mut();
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    match kind.as_str() {
                        "header" => {
                            let dims = split_spec_tokens(main);
                            let mut level_mode = None;
                            let mut show_title = None;
                            for opt in &opt_tokens {
                                if let Some(inner) = parse_paren_option(opt, &["level"]) {
                                    level_mode = Some(match inner.trim().to_ascii_lowercase().as_str() {
                                        "label" => LevelDisplayMode::Label,
                                        "value" => LevelDisplayMode::Value,
                                        "hide" => LevelDisplayMode::Hide,
                                        _ => LevelDisplayMode::Default,
                                    });
                                } else if let Some(inner) = parse_paren_option(opt, &["title"]) {
                                    show_title = Some(!inner.trim().eq_ignore_ascii_case("hide"));
                                }
                            }
                            for d in dims {
                                let hs = coll.header_styles.entry(d).or_default();
                                if let Some(lm) = level_mode {
                                    hs.level_mode = lm;
                                }
                                if let Some(st_flag) = show_title {
                                    hs.show_title = Some(st_flag);
                                }
                            }
                            Ok(())
                        }
                        "cell" => {
                            let mut nfmt = None;
                            let mut sfmt = None;
                            for opt in &opt_tokens {
                                if let Some(inner) = parse_paren_option(opt, &["nformat"]) {
                                    let f = strip_quotes(inner.trim()).to_string();
                                    if !f.is_empty() {
                                        nfmt = Some(f);
                                    }
                                } else if let Some(inner) = parse_paren_option(opt, &["sformat"]) {
                                    let f = strip_quotes(inner.trim()).to_string();
                                    if !f.is_empty() {
                                        sfmt = Some(f);
                                    }
                                }
                            }
                            let tags = parse_collect_layout_spec(main);
                            if tags.is_empty() {
                                if let Some(f) = nfmt {
                                    coll.global_nformat = Some(f);
                                    coll.has_collect_cell_style = true;
                                }
                                if let Some(f) = sfmt {
                                    coll.global_sformat = Some(f);
                                }
                            } else {
                                for term in tags {
                                    for factor in term.factors {
                                        if let Some(levels) = factor.levels {
                                            for lv in levels {
                                                if let Some(ref f) = nfmt {
                                                    coll.dim_level_nformat
                                                        .insert((factor.dim.clone(), lv.clone()), f.clone());
                                                    coll.has_collect_cell_style = true;
                                                }
                                                if let Some(ref f) = sfmt {
                                                    coll.dim_level_sformat
                                                        .insert((factor.dim.clone(), lv), f.clone());
                                                }
                                            }
                                        } else {
                                            if let Some(ref f) = nfmt {
                                                coll.global_nformat = Some(f.clone());
                                                coll.has_collect_cell_style = true;
                                            }
                                            if let Some(ref f) = sfmt {
                                                coll.global_sformat = Some(f.clone());
                                            }
                                        }
                                    }
                                }
                            }
                            Ok(())
                        }
                        "row" => {
                            let mode = main.trim().to_ascii_lowercase();
                            if mode == "stack" {
                                coll.row_stack = true;
                            } else if mode == "split" {
                                coll.row_stack = false;
                            }
                            for opt in &opt_tokens {
                                if let Some(inner) = parse_paren_option(opt, &["delimiter"]) {
                                    coll.row_delimiter =
                                        Some(strip_quotes(inner.trim()).to_string());
                                }
                            }
                            Ok(())
                        }
                        _ => Ok(()),
                    }
                })
            }
            "clear" => {
                COLLECTIONS.with(|store| {
                    let mut st = store.borrow_mut();
                    let cur = st.current.clone();
                    st.collections.remove(&cur);
                });
                Ok(())
            }
            "set" => {
                let name = strip_quotes(split_word(after_sub.trim()).0).trim();
                if !name.is_empty() {
                    COLLECTIONS.with(|store| {
                        store.borrow_mut().current = name.to_string();
                    });
                }
                Ok(())
            }
            "drop" => {
                let name = strip_quotes(split_word(after_sub.trim()).0).trim();
                if !name.is_empty() {
                    COLLECTIONS.with(|store| {
                        store.borrow_mut().collections.remove(name);
                    });
                }
                Ok(())
            }
            "dir" => {
                if !quiet {
                    COLLECTIONS.with(|store| {
                        let st = store.borrow();
                        let mut names: Vec<&String> = st.collections.keys().collect();
                        names.sort();
                        for n in names {
                            println!("{n}");
                        }
                    });
                }
                Ok(())
            }
            "dims" => {
                if !quiet {
                    COLLECTIONS.with(|store| {
                        let st = store.borrow();
                        if let Some(coll) = st.collections.get(&st.current) {
                            let mut dims: Vec<&String> = coll.dim_order.keys().collect();
                            dims.sort();
                            for d in dims {
                                println!("{d}");
                            }
                        }
                    });
                }
                Ok(())
            }
            "get" | "use" | "save" | "query" | "levelsof" | "export" => Ok(()),
            _ => Ok(()),
        }
    }
}
