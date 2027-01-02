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

use std::collections::{BTreeMap, HashMap};

use super::coef_table::{fmt_g, fmt_int_commas, lookup_value_label};
use super::*;
use crate::output::println;

// ---------------------------------------------------------------------------
// Interpreter-scoped collection storage
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct CollectSettings {
    collect_double: String,
    collect_warn: String,
    collect_label: String,
    collect_style: String,
    dtable_style: String,
    etable_style: String,
    table_style: String,
    tabulate_style: String,
    tabulate_comps: String,
    svy_tab_comps: String,
}

impl Default for CollectSettings {
    fn default() -> Self {
        Self {
            collect_double: "on".to_string(),
            collect_warn: "on".to_string(),
            collect_label: "default".to_string(),
            collect_style: "default".to_string(),
            dtable_style: "dtable".to_string(),
            etable_style: "etable".to_string(),
            table_style: "table".to_string(),
            tabulate_style: "tabulate".to_string(),
            tabulate_comps: "tabulate composites".to_string(),
            svy_tab_comps: "svy tabulate composites".to_string(),
        }
    }
}

impl CollectSettings {
    pub fn get(&self, key: &str) -> Option<&str> {
        match key {
            "collect_double" => Some(&self.collect_double),
            "collect_warn" => Some(&self.collect_warn),
            "collect_label" => Some(&self.collect_label),
            "collect_style" => Some(&self.collect_style),
            "dtable_style" => Some(&self.dtable_style),
            "etable_style" => Some(&self.etable_style),
            "table_style" => Some(&self.table_style),
            "tabulate_style" => Some(&self.tabulate_style),
            "tabulate_comps" => Some(&self.tabulate_comps),
            "svy_tab_comps" => Some(&self.svy_tab_comps),
            _ => None,
        }
    }

    pub(super) fn set(&mut self, key: &str, val: &str) -> Result<(), String> {
        let trimmed = val.trim();
        match key {
            "collect_double" => {
                let low = trimmed.to_ascii_lowercase();
                if low != "on" && low != "off" {
                    return Err(rc_err(198, format!("invalid collect_double value '{trimmed}'")));
                }
                self.collect_double = low;
            }
            "collect_warn" => {
                let low = trimmed.to_ascii_lowercase();
                if low != "on" && low != "off" {
                    return Err(rc_err(198, format!("invalid collect_warn value '{trimmed}'")));
                }
                self.collect_warn = low;
            }
            "collect_label" => self.collect_label = trimmed.to_string(),
            "collect_style" => self.collect_style = trimmed.to_string(),
            "dtable_style" => self.dtable_style = trimmed.to_string(),
            "etable_style" => self.etable_style = trimmed.to_string(),
            "table_style" => self.table_style = trimmed.to_string(),
            "tabulate_style" => self.tabulate_style = trimmed.to_string(),
            "tabulate_comps" => self.tabulate_comps = trimmed.to_string(),
            "svy_tab_comps" => self.svy_tab_comps = trimmed.to_string(),
            _ => return Err(rc_err(198, format!("unknown collect setting '{key}'"))),
        }
        Ok(())
    }
}

fn split_subcmd(text: &str) -> (&str, &str) {
    let t = text.trim_start();
    if let Some(pos) = t.find(|c: char| c.is_whitespace() || c == ',') {
        (&t[..pos], &t[pos..])
    } else {
        (t, "")
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct CollectionStore {
    pub(super) collections: HashMap<String, Collection>,
    current: String,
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BaseKind {
    Factor,
    Interaction,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
enum ShowBaseMode {
    #[default]
    All,
    Factor,
    Off,
}

#[derive(Debug, Clone)]
pub(super) struct CompositeDef {
    elements: Vec<String>,
    delimiter: String,
    trim: bool,
    override_style: bool,
}

#[derive(Debug, Clone, PartialEq)]
struct CellStyleRule {
    factors: Vec<(String, Vec<String>)>,
    nformat: Option<String>,
    sformat: Option<String>,
    cidelimiter: Option<String>,
    minimum: Option<f64>,
    maximum: Option<(f64, String)>,
}

fn rule_matches_item(rule: &CellStyleRule, tags: &BTreeMap<String, String>) -> bool {
    rule.factors.iter().all(|(dim, allowed)| {
        let Some(actual) = tags.get(dim) else {
            return false;
        };
        if allowed.is_empty() {
            return true;
        }
        allowed.iter().any(|a| {
            if a == actual {
                return true;
            }
            if let Some(vname) = a.strip_prefix("i.") {
                return actual == vname || actual.ends_with(&format!(".{vname}"));
            }
            false
        })
    })
}

#[derive(Debug, Clone)]
pub(super) struct StarsSpec {
    p_results: Vec<String>,
    thresholds: Vec<(f64, String)>,
    attach: Vec<String>,
    dimension: bool,
    shownote: bool,
}

#[derive(Debug, Clone)]
struct NoteEntry {
    text: String,
    fortags: Option<Vec<(String, Vec<String>)>>,
}

#[derive(Debug, Clone)]
pub(super) struct CollectionItem {
    pub(super) tags: BTreeMap<String, String>,
    pub(super) value: f64,
    str_value: Option<String>,
    is_zero_count: bool,
    /// Origin result name (e.g. `"frequency"`, `"percent"`, `"mean"`, `"_r_b"`, `"_r_se"`).
    result_kind: String,
}

impl CollectionItem {
    fn num(tags: BTreeMap<String, String>, value: f64, is_zero_count: bool, result_kind: String) -> Self {
        Self {
            tags,
            value,
            str_value: None,
            is_zero_count,
            result_kind,
        }
    }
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
pub(super) struct Collection {
    name: String,
    pub(super) items: Vec<CollectionItem>,
    dim_order: HashMap<String, Vec<String>>,
    dim_labels: HashMap<String, String>,
    level_labels: HashMap<(String, String), String>,
    header_styles: HashMap<String, HeaderStyle>,
    global_nformat: Option<String>,
    pub(super) dim_level_nformat: HashMap<(String, String), String>,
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
    /// Optional secondary table rows (e.g. measures of association from `tabulate, collect`).
    extra_table_rows: Vec<String>,
    /// Incrementing counter for `cmdset` dimension tag on collected commands.
    cmdset_counter: usize,
    /// Per-dimension autolevels (used when a layout omits explicit `[levels]`).
    autolevels: HashMap<String, Vec<String>>,
    /// Collection notes (managed by `collect notes`).
    notes: Vec<NoteEntry>,
    /// Collection title (managed by `collect title`).
    title: Option<String>,
    /// Base level metadata for `colname` entries (`Factor` vs `Interaction`).
    base_colnames: HashMap<String, BaseKind>,
    /// `collect style showbase` mode (`all`, `factor`, `off`).
    showbase: ShowBaseMode,
    /// Composite results defined via `collect composite define`.
    pub(super) composites: HashMap<String, CompositeDef>,
    /// Confidence level used for CI labels (`__LEVEL__`), defaulting to 95.
    pub(super) ci_level: f64,
    /// Star rule defined via `collect stars`.
    pub(super) stars_spec: Option<StarsSpec>,
    /// CI delimiter overrides (`global` and `(dim, level)`).
    global_cidelimiter: Option<String>,
    dim_level_cidelimiter: HashMap<(String, String), String>,
    /// Minimum display threshold overrides (`global` and `(dim, level)`).
    global_minimum: Option<f64>,
    dim_level_minimum: HashMap<(String, String), f64>,
    /// Horizontal alignment overrides (`(dim, level)`).
    dim_level_halign: HashMap<(String, String), String>,
    /// Empty interaction cells (`collect style showempty`).
    empty_colnames: std::collections::HashSet<String>,
    /// Omitted collinear covariates (`collect style showomit`).
    omit_colnames: std::collections::HashSet<String>,
    showempty: bool,
    showomit: bool,
    cons_first: bool,
    col_dups: String,
    col_delimiter: Option<String>,
    col_binder: Option<String>,
    col_extraspace: usize,
    html_useth: bool,
    html_bcollapse: bool,
    tex_centering: bool,
    tex_begintable: bool,
    smcl_wrapnotes: bool,
    txt_wrapnotes: bool,
    putdocx_width: String,
    putdocx_halign: String,
    putdocx_layout: String,
    putpdf_width: String,
    putpdf_halign: String,
    notes_bold: bool,
    notes_latex: Option<String>,
    title_bold: bool,
    title_latex: Option<String>,
    /// Default header style when `collect style header, ...` omits a dimension.
    dim_level_header_hide: std::collections::HashSet<(String, String)>,
    dim_level_header_show: std::collections::HashSet<(String, String)>,
    table_dimdelimiter: String,
    row_binder: Option<String>,
    row_nobinder: bool,
    row_split: bool,
    row_titles_stack: bool,
    fvlevels_hide: bool,
    header_title_mode: HashMap<String, String>,
    cell_rules: Vec<CellStyleRule>,
    is_from_collect: bool,
}

impl Collection {
    fn is_empty_collection(&self) -> bool {
        self.items.is_empty()
            && self.notes.is_empty()
            && self.title.is_none()
            && !self.has_collect_cell_style
            && self.composites.is_empty()
            && self.stars_spec.is_none()
    }

    fn new(name: String) -> Self {
        Self {
            name,
            showempty: true,
            showomit: true,
            col_dups: "default".to_string(),
            html_bcollapse: true,
            tex_centering: true,
            tex_begintable: true,
            smcl_wrapnotes: true,
            txt_wrapnotes: true,
            putdocx_width: "100%".to_string(),
            putdocx_halign: "left".to_string(),
            putdocx_layout: "autofitcontents".to_string(),
            putpdf_width: "100%".to_string(),
            putpdf_halign: "left".to_string(),
            table_dimdelimiter: ", ".to_string(),
            ci_level: 95.0,
            ..Default::default()
        }
    }

    fn ensure_dim_level(&mut self, dim: &str, level: &str) {
        let entry = self.dim_order.entry(dim.to_string()).or_default();
        if !entry.iter().any(|l| l == level) {
            entry.push(level.to_string());
        }
    }

    fn ensure_colname_level(&mut self, pname: &str, plbl: String) {
        let entry = self.dim_order.entry("colname".to_string()).or_default();
        if !entry.iter().any(|l| l == pname) {
            if pname != "_cons" {
                if let Some(pos) = entry.iter().position(|l| l == "_cons") {
                    entry.insert(pos, pname.to_string());
                } else {
                    entry.push(pname.to_string());
                }
            } else {
                entry.push(pname.to_string());
            }
        }
        self.set_level_label("colname", pname, plbl);
    }

    fn set_level_label(&mut self, dim: &str, level: &str, label: String) {
        self.level_labels
            .insert((dim.to_string(), level.to_string()), label);
    }

    fn get_dim_label(&self, dim: &str) -> String {
        if let Some(lbl) = self.dim_labels.get(dim) {
            return lbl.clone();
        }
        match dim {
            "colname" => return "Covariate names and column names".to_string(),
            "cmdset" => return "Command results index".to_string(),
            _ => {}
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

    pub(super) fn get_level_label(&self, dim: &str, level: &str) -> String {
        if level == ".m" {
            return "Total".to_string();
        }
        if level == "_hide" {
            return String::new();
        }
        if dim == "colname" && self.fvlevels_hide && level != "_cons" {
            if level.contains('#') {
                let parts: Vec<String> = level
                    .split('#')
                    .map(|p| {
                        if let Some((_, v)) = p.split_once('.') {
                            v.to_string()
                        } else {
                            p.to_string()
                        }
                    })
                    .collect();
                let delim = self.row_delimiter.as_deref().unwrap_or(" # ");
                return parts.join(delim);
            } else if is_factor_level_token(level) {
                if let Some((_, v)) = level.split_once('.') {
                    return v.to_string();
                }
            }
        }
        let level_forced_show = self
            .dim_level_header_show
            .contains(&(dim.to_string(), level.to_string()));
        if !level_forced_show {
            if let Some(hs) = self.header_styles.get(dim) {
                match hs.level_mode {
                    LevelDisplayMode::Hide => return String::new(),
                    LevelDisplayMode::Value => return level.to_string(),
                    LevelDisplayMode::Label => {
                        if let Some(lbl) =
                            self.level_labels.get(&(dim.to_string(), level.to_string()))
                        {
                            return normalize_dashes(lbl);
                        }
                        return normalize_dashes(level);
                    }
                    LevelDisplayMode::Default => {}
                }
            }
        }
        if dim == "command"
            && matches!(
                self.style_name.as_deref(),
                Some("table-reg1" | "table-reg2" | "table-reg3" | "table-reg1-fv1" | "table-reg2-fv1")
            ) {
                return level.to_string();
            }
        let base_lbl = if let Some(lbl) = self.level_labels.get(&(dim.to_string(), level.to_string())) {
            normalize_dashes(lbl)
        } else {
            normalize_dashes(level)
        };
        let lvl_str = {
            let lv = if self.ci_level > 0.0 { self.ci_level } else { 95.0 };
            format_stata_number(lv)
        };
        let base_lbl = base_lbl.replace("__LEVEL__", &lvl_str);
        if dim == "colname" {
            let is_fv1 = is_fv1_style(self.style_name.as_deref());
            let strip_var_eq = is_fv1
                || (self.is_from_collect && self.row_binder.is_none())
                || self.row_nobinder;
            let delim = self.row_delimiter.as_deref().unwrap_or(" # ");
            if level.contains('#') && base_lbl.contains(" # ") {
                let raw_parts: Vec<&str> = level.split('#').collect();
                let lbl_parts: Vec<&str> = base_lbl.split(" # ").collect();
                if raw_parts.len() == lbl_parts.len() {
                    let mapped: Vec<String> = raw_parts
                        .iter()
                        .zip(lbl_parts.iter())
                        .map(|(rp, lp)| {
                            if is_factor_level_token(rp) {
                                if let Some((vl, val)) = lp.split_once('=') {
                                    if let Some(ref b) = self.row_binder {
                                        format!("{vl}{b}{val}")
                                    } else if strip_var_eq {
                                        val.to_string()
                                    } else {
                                        (*lp).to_string()
                                    }
                                } else {
                                    (*lp).to_string()
                                }
                            } else {
                                (*lp).to_string()
                            }
                        })
                        .collect();
                    return mapped.join(delim);
                }
            } else if is_factor_level_token(level) {
                if let Some((vl, val)) = base_lbl.split_once('=') {
                    if let Some(ref b) = self.row_binder {
                        return format!("{vl}{b}{val}");
                    } else if strip_var_eq {
                        return val.to_string();
                    }
                }
            } else if let Some(ref d) = self.row_delimiter {
                if level.contains('#') && base_lbl.contains(" # ") {
                    return base_lbl.replace(" # ", d);
                }
            }
        }
        base_lbl
    }

    fn show_dim_title(&self, dim: &str) -> bool {
        if let Some(hs) = self.header_styles.get(dim) {
            if let Some(show) = hs.show_title {
                return show && !self.get_dim_label(dim).is_empty();
            }
        }
        if dim == "cmdset" || is_meta_dim(dim) {
            return false;
        }
        !self.get_dim_label(dim).is_empty()
    }

    fn total_allowed_for_dim(&self, dim: &str) -> bool {
        if self.nototals {
            return false;
        }
        if let Some(ref allowed) = self.totals_dims {
            // In Stata, each term in `totals(...)` lists the fixed (non-marginal)
            // dimensions for a subtotal cell; a dimension may take `.m` iff at least
            // one requested total sums over (omits) it.
            allowed.iter().any(|group| !group.iter().any(|d| d == dim))
        } else {
            true
        }
    }

    fn total_allowed_for_combo(&self, data_dims: &[String], marginal_dims: &[String]) -> bool {
        if marginal_dims.is_empty() {
            return true;
        }
        if self.nototals {
            return false;
        }
        if let Some(ref allowed) = self.totals_dims {
            let mut fixed: Vec<&str> = data_dims
                .iter()
                .filter(|d| !marginal_dims.iter().any(|m| m == *d))
                .map(String::as_str)
                .collect();
            fixed.sort_unstable();
            allowed.iter().any(|group| {
                let mut g: Vec<&str> = group.iter().map(String::as_str).collect();
                g.sort_unstable();
                g == fixed
            })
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

pub(super) fn normalize_dashes(s: &str) -> String {
    s.replace(['\u{2013}', '\u{2014}', '\u{2212}'], "-")
}

fn is_fv1_style(style_name: Option<&str>) -> bool {
    matches!(style_name, Some("table-reg1-fv1" | "table-reg2-fv1"))
}

fn is_factor_level_token(part: &str) -> bool {
    let t = part.trim();
    if let Some((lvl_raw, _var)) = t.split_once('.') {
        let low = lvl_raw.to_ascii_lowercase();
        if matches!(low.as_str(), "c" | "l" | "f" | "d" | "s") {
            return false;
        }
        let lvl_num = lvl_raw.trim_end_matches(['b', 'o', 'n']);
        !lvl_num.is_empty() && lvl_num.parse::<f64>().is_ok()
    } else {
        false
    }
}

fn is_base_factor_interaction(cname: &str) -> bool {
    if !cname.contains('#') {
        return false;
    }
    cname.split('#').any(|part| {
        part.split_once('.').is_some_and(|(lvl_raw, _)| {
            let trimmed = lvl_raw.trim();
            !trimmed.eq_ignore_ascii_case("c")
                && (trimmed.ends_with('b') || trimmed.ends_with('o') || trimmed.ends_with('n'))
                && trimmed
                    .trim_end_matches(['b', 'o', 'n'])
                    .parse::<f64>()
                    .is_ok()
        })
    })
}

fn infer_command_factor_bases(
    dataset: Option<&Dataset>,
    command: &str,
    col_names: &[String],
) -> HashMap<String, String> {
    let mut bases = HashMap::new();
    let Some(ds) = dataset else {
        return bases;
    };
    // Parse explicit base levels from command tokens such as `ib3.agegrp` or `b2.sex`.
    for tok in command.split(|c: char| c.is_whitespace() || c == '#') {
        let t = tok.trim();
        if let Some((prefix, var)) = t.split_once('.') {
            let p_low = prefix.to_ascii_lowercase();
            let num_part = p_low
                .strip_prefix("ib")
                .or_else(|| p_low.strip_prefix('b'));
            if let Some(ns) = num_part {
                if !ns.is_empty() && ns.parse::<f64>().is_ok() {
                    bases.insert(var.to_string(), ns.to_string());
                }
            }
        }
    }
    let mut existing_levels: HashMap<String, Vec<String>> = HashMap::new();
    for cname in col_names {
        if cname.contains('#') {
            continue;
        }
        if let Some((lvl_raw, var)) = cname.split_once('.') {
            if is_factor_level_token(cname) {
                existing_levels
                    .entry(var.to_string())
                    .or_default()
                    .push(lvl_raw.trim_end_matches(['b', 'o', 'n']).to_string());
            }
        }
    }
    for (var, lvls) in &existing_levels {
        let has_base_marker = col_names.iter().any(|cn| {
            !cn.contains('#')
                && cn
                    .split_once('.')
                    .is_some_and(|(lr, v)| v == var && lr.ends_with('b'))
        });
        if has_base_marker {
            continue;
        }
        let base_str = if let Some(b) = bases.get(var) {
            b.clone()
        } else if let Ok(col) = ds.column_index(var) {
            let min_val = ds
                .rows
                .iter()
                .filter_map(|row| row[col].as_number())
                .fold(None::<f64>, |acc, v| Some(acc.map_or(v, |a| a.min(v))));
            match min_val {
                Some(mv) => {
                    if mv.fract() == 0.0 {
                        format!("{mv:.0}")
                    } else {
                        format!("{mv}")
                    }
                }
                None => continue,
            }
        } else {
            continue;
        };
        if !lvls.iter().any(|l| l == &base_str) {
            bases.insert(var.clone(), base_str);
        } else {
            bases.remove(var);
        }
    }
    bases
}

// ---------------------------------------------------------------------------
// Formatting helpers
// ---------------------------------------------------------------------------

fn default_result_label(stat: &str) -> String {
    match stat {
        "frequency" => "Frequency".to_string(),
        "fvfrequency" => "Factor-variable frequency".to_string(),
        "sumw" => "Sum of weights".to_string(),
        "proportion" | "rawproportion" | "fvproportion" => "Proportion".to_string(),
        "percent" | "rawpercent" => "Percent".to_string(),
        "fvpercent" => "Factor-variable percent".to_string(),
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
        "_r_ci" => "__LEVEL__% CI".to_string(),
        "_r_df" => "df".to_string(),
        "N" => "Number of observations".to_string(),
        "N_1" => "Sample size n1".to_string(),
        "N_2" => "Sample size n2".to_string(),
        "mu_1" => "x1 mean for population 1".to_string(),
        "mu_2" => "x2 mean for population 2".to_string(),
        "N_strata" => "Number of strata".to_string(),
        "N_psu" => "Number of sampled PSU".to_string(),
        "sum_w" => "Sum wts.".to_string(),
        "Var" => "Variance".to_string(),
        "sum" => "Sum".to_string(),
        "r2" => "R-squared".to_string(),
        "r2_a" => "Adj R-squared".to_string(),
        "rmse" => "RMSE".to_string(),
        "F" => "F statistic".to_string(),
        "p" => "p-value".to_string(),
        "df_m" => "Model DF".to_string(),
        "df_r" => "Residual DF".to_string(),
        "ll" => "Log likelihood".to_string(),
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

fn validate_stata_nformat(fmt: &str) -> Result<(), String> {
    let t = fmt.trim();
    if t.is_empty() {
        return Ok(());
    }
    let body = t
        .strip_prefix('%')
        .ok_or_else(|| rc_err(120, format!("invalid %format: {fmt}")))?;
    if !body.is_ascii() {
        return Err(rc_err(120, format!("invalid %format: {fmt}")));
    }
    let body = body.strip_prefix('-').unwrap_or(body);
    let body_low = body.to_ascii_lowercase();
    if body_low.starts_with('t') || body_low.ends_with('s') {
        return Ok(());
    }
    let body_no_c = body_low.strip_suffix('c').unwrap_or(&body_low);
    let (spec, conv) = match body_no_c.chars().next_back() {
        Some(ch) => (&body_no_c[..body_no_c.len() - ch.len_utf8()], ch),
        None => return Err(rc_err(120, format!("invalid %format: {fmt}"))),
    };
    if !matches!(conv, 'f' | 'g' | 'e') {
        return Err(rc_err(120, format!("invalid %format: {fmt}")));
    }
    let (w_str, d_str) = match spec.split_once('.') {
        Some((w, d)) => (w, Some(d)),
        None => (spec, None),
    };
    if w_str.is_empty() || !w_str.bytes().all(|b| b.is_ascii_digit()) {
        return Err(rc_err(120, format!("invalid %format: {fmt}")));
    }
    if let Some(d) = d_str {
        if d.is_empty() || !d.bytes().all(|b| b.is_ascii_digit()) {
            return Err(rc_err(120, format!("invalid %format: {fmt}")));
        }
    }
    Ok(())
}

pub(super) fn apply_nformat(fmt: &str, val: f64) -> String {
    if !val.is_finite() || val >= 8.98e307 {
        return ".".to_string();
    }
    let trimmed = fmt.trim();
    let body = trimmed.strip_prefix('%').unwrap_or(trimmed);
    let body = body.strip_prefix('-').unwrap_or(body);
    let (body, with_commas) = match body.chars().next_back() {
        Some('c' | 'C') => (&body[..body.len() - 1], true),
        _ => (body, false),
    };
    let (spec, conv) = match body.chars().next_back() {
        Some(ch) => (&body[..body.len() - ch.len_utf8()], ch.to_ascii_lowercase()),
        None => ("", 'g'),
    };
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
        'e' => {
            let v = if val == 0.0 { 0.0 } else { val };
            let raw = format!("{v:.prec$e}");
            if let Some((m, e)) = raw.split_once('e') {
                let exp: i32 = e.parse().unwrap_or(0);
                format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
            } else {
                raw
            }
        }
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

    // Check compound `#` cell style rules (last matching rule wins).
    let mut rule_nfmt: Option<&str> = None;
    let mut rule_sfmt: Option<&str> = None;
    let mut rule_min: Option<f64> = None;
    let mut rule_max: Option<&(f64, String)> = None;
    for rule in &coll.cell_rules {
        if rule_matches_item(rule, &item.tags) {
            if let Some(ref f) = rule.nformat {
                rule_nfmt = Some(f.as_str());
            }
            if let Some(ref f) = rule.sformat {
                rule_sfmt = Some(f.as_str());
            }
            if let Some(m) = rule.minimum {
                rule_min = Some(m);
            }
            if let Some(ref mx) = rule.maximum {
                rule_max = Some(mx);
            }
        }
    }

    // Look up explicit string format early so string items can also use sformat.
    let mut sfmt: Option<&str> = rule_sfmt;
    if sfmt.is_none() {
        for (dim, lvl) in &item.tags {
            if let Some(f) = coll.dim_level_sformat.get(&(dim.clone(), lvl.clone())) {
                sfmt = Some(f.as_str());
            }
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

    if let Some(ref s) = item.str_value {
        return if let Some(sf) = sfmt {
            apply_sformat(sf, s)
        } else {
            s.clone()
        };
    }

    if !item.value.is_finite() || item.value >= 8.98e307 {
        return ".".to_string();
    }

    if let Some(&(max_val, ref max_lbl)) = rule_max {
        if item.value > max_val {
            return max_lbl.clone();
        }
    }

    // Look up explicit numeric format: compound rule > dim/level > global nformat.
    let mut explicit_fmt: Option<&str> = rule_nfmt;
    if explicit_fmt.is_none() {
        for (dim, lvl) in &item.tags {
            if let Some(f) = coll.dim_level_nformat.get(&(dim.clone(), lvl.clone())) {
                explicit_fmt = Some(f.as_str());
            }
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

    // Look up minimum threshold (e.g. `minimum(0.001)` -> `<0.001`).
    let mut min_thr: Option<f64> = rule_min;
    if min_thr.is_none() {
        for (dim, lvl) in &item.tags {
            if let Some(&m) = coll.dim_level_minimum.get(&(dim.clone(), lvl.clone())) {
                min_thr = Some(m);
            }
        }
    }
    if min_thr.is_none() {
        if let Some(&m) = coll.dim_level_minimum.get(&("result".to_string(), item.result_kind.clone())) {
            min_thr = Some(m);
        }
    }
    if min_thr.is_none() {
        min_thr = coll.global_minimum;
    }

    let num_str = if let Some(m) = min_thr {
        if item.value < m {
            let formatted_m = if let Some(fmt) = explicit_fmt {
                apply_nformat(fmt, m)
            } else {
                fmt_g(m, 9)
            };
            format!("<{}", formatted_m.trim())
        } else if let Some(fmt) = explicit_fmt {
            apply_nformat(fmt, item.value)
        } else {
            fmt_g(item.value, 9)
        }
    } else if let Some(fmt) = explicit_fmt {
        apply_nformat(fmt, item.value)
    } else if item.result_kind == "_r_p" {
        format!("{:.3}", item.value)
    } else if item.result_kind == "_r_z"
        || (item.tags.get("cmd").map(String::as_str) == Some("summarize")
            && (item.result_kind == "mean"
                || item.result_kind == "sd"
                || item
                    .result_kind
                    .strip_prefix('p')
                    .is_some_and(|s| !s.is_empty() && s.chars().all(|c| c.is_ascii_digit()))))
    {
        format!("{:.2}", item.value)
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

    if let Some(sf) = sfmt {
        apply_sformat(sf, &num_str)
    } else {
        num_str
    }
}

// ---------------------------------------------------------------------------
// Dataset cell key / label helpers
// ---------------------------------------------------------------------------

pub(super) fn cell_key_string(cell: &Cell) -> String {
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
        let bare = part
            .strip_prefix("c.")
            .or_else(|| part.strip_prefix("C."))
            .unwrap_or(part);
        if let Ok(c) = ds.column_index(bare) {
            let lbl = &ds.variables[c].label;
            if !lbl.is_empty() {
                return normalize_dashes(lbl);
            }
            return normalize_dashes(bare);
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
    NamedMatrixExpr { alias: String, expr: String },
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
                    if let Some(inner_m) = expr.strip_prefix('(').and_then(|s| s.strip_suffix(')')) {
                        explist.push(CmdExp::NamedMatrixExpr {
                            alias: name,
                            expr: inner_m.trim().to_string(),
                        });
                    } else {
                        explist.push(CmdExp::NamedExpr { name, expr });
                    }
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
    let (cmd_word, rest) = split_word(main_t);
    let with_if = if let Ok((body, quals)) = split_qualifiers(rest) {
        let mut out = cmd_word.to_string();
        if !body.trim().is_empty() {
            out.push(' ');
            out.push_str(body.trim());
        }
        if let Some(old_cond) = quals.condition {
            out.push_str(&format!(" if ({old_cond}) & ({cond})"));
        } else {
            out.push_str(&format!(" if ({cond})"));
        }
        if let Some(in_r) = quals.in_range {
            out.push_str(&format!(" in {in_r}"));
        }
        out
    } else {
        format!("{main_t} if ({cond})")
    };
    if opts.trim().is_empty() {
        with_if
    } else {
        format!("{with_if}, {}", opts.trim())
    }
}

fn matrices_map_eq(
    a: &HashMap<String, crate::matrix::StataMatrix>,
    b: &HashMap<String, crate::matrix::StataMatrix>,
) -> bool {
    if a.len() != b.len() {
        return false;
    }
    for (k, ma) in a {
        let Some(mb) = b.get(k) else {
            return false;
        };
        if ma.rows != mb.rows
            || ma.cols != mb.cols
            || ma.row_names != mb.row_names
            || ma.col_names != mb.col_names
            || ma.row_eqs != mb.row_eqs
            || ma.col_eqs != mb.col_eqs
            || ma.data.len() != mb.data.len()
            || ma
                .data
                .iter()
                .zip(mb.data.iter())
                .any(|(x, y)| x.to_bits() != y.to_bits())
        {
            return false;
        }
    }
    true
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
        let Some(all) = coll.dim_order.get(&factor.dim) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        for lv in explicit {
            if factor.dim == "colname" {
                if let Some(var) = lv.strip_prefix("i.").or_else(|| lv.strip_prefix("I.")) {
                    let suffix = format!(".{var}");
                    for a in all {
                        if !a.contains('#')
                            && a.ends_with(&suffix)
                            && is_factor_level_token(a)
                            && !out.contains(a)
                        {
                            out.push(a.clone());
                        }
                    }
                    continue;
                }
                if (lv.starts_with("i(") || lv.starts_with("I(")) && lv.contains(").") {
                    if let Some((num_part, var)) = lv[2..].split_once(").") {
                        let wanted: Vec<&str> = num_part.split_whitespace().collect();
                        let suffix = format!(".{var}");
                        for a in all {
                            if !a.contains('#') && a.ends_with(&suffix) {
                                if let Some((pref, _)) = a.split_once('.') {
                                    let num = pref.trim_end_matches(['b', 'o', 'n']);
                                    if wanted.contains(&num) && !out.contains(a) {
                                        out.push(a.clone());
                                    }
                                }
                            }
                        }
                        continue;
                    }
                }
            }
            if all.iter().any(|a| a == lv) && !out.contains(lv) {
                out.push(lv.clone());
            }
        }
        return out;
    }
    let Some(all) = coll.dim_order.get(&factor.dim) else {
        return Vec::new();
    };
    if let Some(auto) = coll.autolevels.get(&factor.dim) {
        if !auto.is_empty() {
            let mut out = Vec::new();
            for lv in auto {
                if all.iter().any(|a| a == lv) {
                    if lv == ".m" && !coll.total_allowed_for_dim(&factor.dim) {
                        continue;
                    }
                    out.push(lv.clone());
                }
            }
            if !out.is_empty() {
                let _ = for_layout;
                return out;
            }
        }
    }
    let mut out = Vec::new();
    for lv in all {
        if lv == ".m" && !coll.total_allowed_for_dim(&factor.dim) {
            continue;
        }
        if factor.dim == "colname" {
            match (coll.showbase, coll.base_colnames.get(lv)) {
                (ShowBaseMode::Factor, Some(BaseKind::Interaction)) => continue,
                (ShowBaseMode::Off, Some(_)) => continue,
                _ => {}
            }
            if !coll.showempty && coll.empty_colnames.contains(lv) {
                continue;
            }
            if !coll.showomit && coll.omit_colnames.contains(lv) {
                continue;
            }
        }
        out.push(lv.clone());
    }
    if factor.dim == "colname" {
        if let Some(pos) = out.iter().position(|x| x == "_cons") {
            let cons = out.remove(pos);
            if coll.cons_first {
                out.insert(0, cons);
            } else {
                out.push(cons);
            }
        }
    }
    let _ = for_layout;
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
        let lvl_hidden = coll
            .dim_level_header_hide
            .contains(&(first.dim.clone(), lv.clone()));
        if !hide_single_result {
            if first.dim == "colname" && coll.col_dups == "center" && coll.col_binder.is_none() {
                let raw_lbl = if lvl_hidden {
                    String::new()
                } else {
                    coll.get_level_label(&first.dim, &lv)
                };
                if !lv.contains('#') && is_factor_level_token(&lv) {
                    let var_name = lv.split_once('.').map(|(_, v)| v).unwrap_or("");
                    let var_title = coll
                        .dim_labels
                        .get(var_name)
                        .cloned()
                        .unwrap_or_else(|| var_name.to_string());
                    let val_part = raw_lbl
                        .split_once('=')
                        .map(|(_, v)| v.to_string())
                        .unwrap_or(raw_lbl);
                    h.push(var_title);
                    h.push(val_part);
                } else {
                    h.push(raw_lbl);
                    h.push(String::new());
                }
            } else {
                if show_title && lv != ".m" {
                    h.push(title.clone());
                } else if show_title && lv == ".m" {
                    h.push(String::new());
                }
                let mut lbl = if lvl_hidden {
                    String::new()
                } else {
                    coll.get_level_label(&first.dim, &lv)
                };
                if first.dim == "colname" {
                    if let Some(ref delim) = coll.col_delimiter {
                        if lv.contains('#') {
                            lbl = lbl.replace(" # ", delim);
                        }
                    } else if let Some(ref binder) = coll.col_binder {
                        if !lv.contains('#') && is_factor_level_token(&lv) {
                            let var_name = lv.split_once('.').map(|(_, v)| v).unwrap_or("");
                            let var_title = coll
                                .dim_labels
                                .get(var_name)
                                .cloned()
                                .unwrap_or_else(|| var_name.to_string());
                            let val_part = lbl
                                .split_once('=')
                                .map(|(_, v)| v.to_string())
                                .unwrap_or(lbl);
                            lbl = format!("{var_title}{binder}{val_part}");
                        }
                    }
                }
                h.push(lbl);
            }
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

    let mut prev_factor_var: Option<String> = None;
    let mut prev_inter_vars: Option<(String, String)> = None;
    for lv in levels {
        let mut t = cur_tags.clone();
        t.insert(first.dim.clone(), lv.clone());
        let mut lbl = coll.get_level_label(&first.dim, &lv);
        let mut row_indent = level_indent;
        if first.dim == "colname" && lv.contains('#') && coll.row_titles_stack {
            let parts: Vec<&str> = lv.split('#').collect();
            if parts.len() == 2 && is_factor_level_token(parts[0]) && is_factor_level_token(parts[1]) {
                let v1 = parts[0].split_once('.').map(|(_, v)| v.to_string()).unwrap_or_default();
                let v2 = parts[1].split_once('.').map(|(_, v)| v.to_string()).unwrap_or_default();
                let pair = (v1.clone(), v2.clone());
                if prev_inter_vars.as_ref() != Some(&pair) {
                    let t1 = coll.dim_labels.get(&v1).cloned().unwrap_or(v1);
                    let t2 = coll.dim_labels.get(&v2).cloned().unwrap_or(v2);
                    out.push(RenderedRow {
                        indent: level_indent,
                        label: format!("{t1}   {t2}"),
                        is_header: true,
                        tags: cur_tags.clone(),
                    });
                    prev_inter_vars = Some(pair);
                }
            } else {
                prev_inter_vars = None;
            }
        } else {
            prev_inter_vars = None;
        }
        if first.dim == "colname" && !lv.contains('#') && is_factor_level_token(&lv) && !coll.fvlevels_hide {
            let vname = lv.split_once('.').map(|(_, v)| v.to_string()).unwrap_or_default();
            if prev_factor_var.as_deref() != Some(vname.as_str()) {
                let var_title = if coll.header_title_mode.get(&vname).map(String::as_str) == Some("name") {
                    vname.clone()
                } else {
                    coll.dim_labels
                        .get(&vname)
                        .cloned()
                        .unwrap_or_else(|| vname.clone())
                };
                if coll.row_nobinder {
                    out.push(RenderedRow {
                        indent: level_indent,
                        label: var_title,
                        is_header: true,
                        tags: cur_tags.clone(),
                    });
                    row_indent = level_indent + 2;
                } else if coll.row_split {
                    lbl = format!("{var_title}  {lbl}");
                }
                prev_factor_var = Some(vname);
            } else if coll.row_nobinder {
                row_indent = level_indent + 2;
            }
        } else {
            prev_factor_var = None;
        }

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
                    indent: row_indent,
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

fn expand_tab_factors(
    coll: &Collection,
    factors: &[DimFactor],
    cur_title: Vec<String>,
    cur_tags: BTreeMap<String, String>,
    is_layout: bool,
    out: &mut Vec<(String, BTreeMap<String, String>)>,
) {
    let Some((first, rest)) = factors.split_first() else {
        out.push((cur_title.join(&coll.table_dimdelimiter), cur_tags));
        return;
    };
    let levels = levels_for_factor(coll, first, is_layout);
    let show_title = coll.show_dim_title(&first.dim);
    let dim_lbl = coll.get_dim_label(&first.dim);
    for lv in levels {
        let lv_lbl = coll.get_level_label(&first.dim, &lv);
        let mut tp = cur_title.clone();
        if show_title && !dim_lbl.is_empty() {
            tp.push(format!("{dim_lbl} = {lv_lbl}"));
        } else {
            tp.push(lv_lbl);
        }
        let mut t = cur_tags.clone();
        t.insert(first.dim.clone(), lv);
        expand_tab_factors(coll, rest, tp, t, is_layout, out);
    }
}

type PanelGrid = (Vec<RenderedCol>, Vec<RenderedRow>, Vec<Vec<String>>, Vec<String>, usize, Vec<usize>);

fn build_panel_grid(
    coll: &Collection,
    is_collect_layout: bool,
    tab_tags: &BTreeMap<String, String>,
    has_subset: bool,
) -> PanelGrid {
    let is_tab2 = matches!(coll.style_name.as_deref(), Some("table-tab2"));
    let is_fv1 = is_fv1_style(coll.style_name.as_deref());
    let is_reg3 = matches!(coll.style_name.as_deref(), Some("table-reg3"));
    let right_align_stub = matches!(
        coll.style_name.as_deref(),
        Some("table-right" | "table-tab2" | "table-reg2-fv1")
    );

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

    // For `-fv1` styles, omit base-category interaction rows.
    if is_fv1 {
        rows.retain(|r| {
            r.tags
                .get("colname")
                .is_none_or(|cn| !is_base_factor_interaction(cn))
        });
    }

    let is_result_hidden = |rlv: &str| -> bool {
        if coll
            .dim_level_header_hide
            .contains(&("result".to_string(), rlv.to_string()))
        {
            return true;
        }
        if coll
            .dim_level_header_show
            .contains(&("result".to_string(), rlv.to_string()))
        {
            return false;
        }
        coll.header_styles
            .get("result")
            .is_some_and(|h| h.level_mode == LevelDisplayMode::Hide)
    };
    let has_hidden_result_row = rows
        .iter()
        .any(|r| !r.is_header && r.tags.get("result").is_some_and(|rv| is_result_hidden(rv)));
    let has_hidden_colname_row = rows.iter().any(|r| {
        !r.is_header
            && r.tags
                .get("colname")
                .is_some_and(|cv| coll.dim_level_header_hide.contains(&("colname".to_string(), cv.clone())))
    });

    // For `style(table-tab2)` or stacked rows with hidden `result` / `colname` level headers,
    // collapse parent headers onto their first leaf child row.
    if is_tab2 || has_hidden_result_row || has_hidden_colname_row {
        let mut collapsed: Vec<RenderedRow> = Vec::with_capacity(rows.len());
        let mut i = 0usize;
        let mut saw_group = false;
        while i < rows.len() {
            let row = &rows[i];
            let is_parent_for_res = row.is_header
                && !row.tags.is_empty()
                && !row.tags.contains_key("result");
            let is_parent_for_col = row.is_header
                && !row.tags.is_empty()
                && row.tags.contains_key("result")
                && !row.tags.contains_key("colname");
            if is_parent_for_res {
                if let Some(next) = rows.get(i + 1) {
                    let next_hidden = is_tab2
                        || next
                            .tags
                            .get("result")
                            .is_some_and(|rv| is_result_hidden(rv));
                    if !next.is_header && next.tags.contains_key("result") && next_hidden {
                        if is_tab2 && saw_group {
                            collapsed.push(RenderedRow {
                                indent: 0,
                                label: String::new(),
                                is_header: true,
                                tags: BTreeMap::new(),
                            });
                        }
                        saw_group = true;
                        collapsed.push(RenderedRow {
                            indent: row.indent,
                            label: row.label.clone(),
                            is_header: false,
                            tags: next.tags.clone(),
                        });
                        let mut j = i + 2;
                        while j < rows.len()
                            && !rows[j].is_header
                            && rows[j].tags.contains_key("result")
                            && row.tags.iter().all(|(k, v)| rows[j].tags.get(k) == Some(v))
                        {
                            let r_lbl = if rows[j]
                                .tags
                                .get("result")
                                .is_some_and(|rv| is_result_hidden(rv))
                                || is_tab2
                            {
                                String::new()
                            } else {
                                rows[j].label.clone()
                            };
                            collapsed.push(RenderedRow {
                                indent: if r_lbl.is_empty() { 0 } else { rows[j].indent },
                                label: r_lbl,
                                is_header: false,
                                tags: rows[j].tags.clone(),
                            });
                            j += 1;
                        }
                        i = j;
                        continue;
                    }
                }
            } else if is_parent_for_col && has_hidden_colname_row {
                let mut k = i + 1;
                while k < rows.len()
                    && !rows[k].is_header
                    && !rows[k].tags.get("colname").is_some_and(|cv| {
                        coll.dim_level_header_hide
                            .contains(&("colname".to_string(), cv.clone()))
                    })
                {
                    let mut q = tab_tags.clone();
                    for (tk, tv) in &rows[k].tags {
                        q.insert(tk.clone(), tv.clone());
                    }
                    let any_val = cols.iter().any(|col| {
                        let mut cq = q.clone();
                        for (tk, tv) in &col.tags {
                            cq.insert(tk.clone(), tv.clone());
                        }
                        !format_composite_or_item(coll, &cq, is_collect_layout, has_subset, 0).is_empty()
                    });
                    if any_val {
                        break;
                    }
                    k += 1;
                }
                if let Some(next) = rows.get(k) {
                    let next_col_hidden = next.tags.get("colname").is_some_and(|cv| {
                        coll.dim_level_header_hide
                            .contains(&("colname".to_string(), cv.clone()))
                    });
                    if !next.is_header && next_col_hidden {
                        collapsed.push(RenderedRow {
                            indent: row.indent,
                            label: row.label.clone(),
                            is_header: false,
                            tags: next.tags.clone(),
                        });
                        i = k + 1;
                        continue;
                    }
                }
            }
            collapsed.push(row.clone());
            i += 1;
        }
        rows = collapsed;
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
            for (k, v) in tab_tags {
                query.insert(k.clone(), v.clone());
            }
            for (k, v) in &row.tags {
                query.insert(k.clone(), v.clone());
            }
            for (k, v) in &col.tags {
                query.insert(k.clone(), v.clone());
            }
            let text = format_composite_or_item(coll, &query, is_collect_layout, has_subset, 0);
            line_cells.push(text);
        }
        body_cells.push(line_cells);
    }

    // Prune completely empty leaf rows and orphaned headers when layout mixes compound rows.
    let has_compound_rows = coll.layout_rows.iter().any(|t| t.factors.len() > 1)
        || coll.layout_rows.len() > 1;
    let has_nonempty_row = rows
        .iter()
        .enumerate()
        .any(|(i, r)| !r.is_header && body_cells[i].iter().any(|c| !c.is_empty()));
    if has_compound_rows && has_nonempty_row && !coll.zerocounts {
        let mut keep = vec![true; rows.len()];
        for (i, r) in rows.iter().enumerate() {
            if !r.is_header && body_cells[i].iter().all(|c| c.is_empty()) {
                keep[i] = false;
            }
        }
        let mut filtered_rows = Vec::with_capacity(rows.len());
        let mut filtered_cells = Vec::with_capacity(body_cells.len());
        for (i, r) in rows.into_iter().enumerate() {
            if keep[i] {
                filtered_rows.push(r);
                filtered_cells.push(std::mem::take(&mut body_cells[i]));
            }
        }
        // Drop any parent header row that now has zero leaf children below it.
        let mut keep_hdr = vec![true; filtered_rows.len()];
        for i in 0..filtered_rows.len() {
            if filtered_rows[i].is_header
                && !(filtered_rows[i].label.is_empty() && filtered_rows[i].tags.is_empty())
            {
                let mut has_child = false;
                for j in (i + 1)..filtered_rows.len() {
                    if filtered_rows[j].is_header
                        && filtered_rows[j].indent <= filtered_rows[i].indent
                        && !(filtered_rows[j].label.is_empty() && filtered_rows[j].tags.is_empty())
                    {
                        break;
                    }
                    if !filtered_rows[j].is_header {
                        has_child = true;
                        break;
                    }
                }
                if !has_child {
                    keep_hdr[i] = false;
                }
            }
        }
        rows = Vec::with_capacity(filtered_rows.len());
        body_cells = Vec::with_capacity(filtered_cells.len());
        for (i, r) in filtered_rows.into_iter().enumerate() {
            if keep_hdr[i] {
                rows.push(r);
                body_cells.push(std::mem::take(&mut filtered_cells[i]));
            }
        }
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
            if right_align_stub && !r.is_header {
                r.label.clone()
            } else {
                format!("{}{}", " ".repeat(r.indent), r.label)
            }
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

    (cols, rows, body_cells, row_labels, stub_width, col_widths)
}

fn render_single_panel(
    coll: &Collection,
    is_collect_layout: bool,
    tab_tags: &BTreeMap<String, String>,
    has_subset: bool,
) -> (String, usize, usize) {
    let right_align_stub = matches!(
        coll.style_name.as_deref(),
        Some("table-right" | "table-tab2" | "table-reg2-fv1")
    );
    let (cols, rows, body_cells, row_labels, stub_width, col_widths) =
        build_panel_grid(coll, is_collect_layout, tab_tags, has_subset);
    let max_hdr_depth = cols.iter().map(|c| c.headers.len()).max().unwrap_or(1);

    let mut out = String::new();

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
                let merge_dups = !coll.is_from_collect
                    || coll.col_dups == "center"
                    || coll.col_dups == "first";
                let mut j = 0usize;
                while j < cols.len() {
                    let label = &cols[j].headers[level];
                    let mut end = j + 1;
                    while merge_dups
                        && end < cols.len()
                        && cols[end].headers[level] == *label
                        && !label.is_empty()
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
        if row.is_header && row.label.is_empty() && row.tags.is_empty() {
            out.push('\n');
            continue;
        }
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

    let n_rows = rows
        .iter()
        .filter(|r| !(r.is_header && r.label.is_empty() && r.tags.is_empty()))
        .count();
    (out.trim_end_matches('\n').to_string(), n_rows, cols.len())
}

fn format_composite_or_item(
    coll: &Collection,
    query: &BTreeMap<String, String>,
    is_collect_layout: bool,
    has_subset: bool,
    depth: usize,
) -> String {
    if depth > 6 {
        return String::new();
    }
    let res_name = query.get("result").map(String::as_str);

    // Special built-in composite `_r_ci` = `_r_lb` + delimiter + `_r_ub`.
    if res_name == Some("_r_ci") {
        let mut q_lb = query.clone();
        q_lb.insert("result".to_string(), "_r_lb".to_string());
        let mut q_ub = query.clone();
        q_ub.insert("result".to_string(), "_r_ub".to_string());
        let (Some(lb_it), Some(ub_it)) = (coll.find_item(&q_lb), coll.find_item(&q_ub)) else {
            return String::new();
        };
        if !lb_it.value.is_finite()
            || !ub_it.value.is_finite()
            || lb_it.value >= 8.98e307
            || ub_it.value >= 8.98e307
        {
            return String::new();
        }
        let mut nfmt: Option<&str> = None;
        for rule in &coll.cell_rules {
            if rule_matches_item(rule, query) {
                if let Some(ref f) = rule.nformat {
                    nfmt = Some(f.as_str());
                }
            }
        }
        if nfmt.is_none() {
            for (dim, lvl) in query {
                if let Some(f) = coll.dim_level_nformat.get(&(dim.clone(), lvl.clone())) {
                    nfmt = Some(f.as_str());
                }
            }
        }
        if nfmt.is_none() {
            nfmt = coll
                .dim_level_nformat
                .get(&("result".to_string(), "_r_ci".to_string()))
                .or(coll.global_nformat.as_ref())
                .map(String::as_str);
        }
        let fmt_bound = |v: f64| -> String {
            if let Some(f) = nfmt {
                apply_nformat(f, v).trim().to_string()
            } else {
                fmt_g(v, 9)
            }
        };
        let delim = coll
            .dim_level_cidelimiter
            .get(&("result".to_string(), "_r_ci".to_string()))
            .or(coll.global_cidelimiter.as_ref())
            .map(String::as_str)
            .unwrap_or("   ");
        let joined = format!("{}{delim}{}", fmt_bound(lb_it.value), fmt_bound(ub_it.value));
        let sfmt = coll
            .dim_level_sformat
            .get(&("result".to_string(), "_r_ci".to_string()))
            .or(coll.global_sformat.as_ref())
            .map(String::as_str);
        return if let Some(sf) = sfmt {
            apply_sformat(sf, &joined)
        } else {
            joined
        };
    }

    // User-defined composite result (`collect composite define`).
    if let Some(rn) = res_name {
        if let Some(comp) = coll.composites.get(rn) {
            let comp_nfmt = coll
                .dim_level_nformat
                .get(&("result".to_string(), rn.to_string()))
                .map(String::as_str);
            let mut parts = Vec::new();
            for el in &comp.elements {
                let mut sub_q = query.clone();
                sub_q.insert("result".to_string(), el.clone());
                let raw = if let Some(nf) = comp_nfmt {
                    if let Some(it) = coll.find_item(&sub_q) {
                        if it.str_value.is_some() || !it.value.is_finite() || it.value >= 8.98e307 {
                            format_composite_or_item(coll, &sub_q, is_collect_layout, has_subset, depth + 1)
                        } else {
                            let s = apply_nformat(nf, it.value);
                            if let Some(sf) = coll.dim_level_sformat.get(&("result".to_string(), el.clone())) {
                                apply_sformat(sf, s.trim())
                            } else {
                                s
                            }
                        }
                    } else {
                        format_composite_or_item(coll, &sub_q, is_collect_layout, has_subset, depth + 1)
                    }
                } else {
                    format_composite_or_item(coll, &sub_q, is_collect_layout, has_subset, depth + 1)
                };
                let piece = if comp.trim { raw.trim().to_string() } else { raw };
                if !piece.is_empty() {
                    parts.push(piece);
                }
            }
            if parts.is_empty() {
                return String::new();
            }
            let joined = parts.join(&comp.delimiter);
            let sfmt = coll
                .dim_level_sformat
                .get(&("result".to_string(), rn.to_string()))
                .map(String::as_str);
            return if let Some(sf) = sfmt {
                apply_sformat(sf, &joined)
            } else {
                joined
            };
        }
    }

    let Some(item) = coll.find_item(query) else {
        return String::new();
    };
    let mut text = format_collection_cell(coll, item, is_collect_layout, has_subset);

    // Append attached stars in non-dimension mode.
    if depth == 0 && !text.is_empty() {
        if let (Some(spec), Some(rn)) = (coll.stars_spec.as_ref(), res_name) {
            if !spec.dimension {
                if let Some(ai) = spec.attach.iter().position(|a| a == rn) {
                    let paired = spec.p_results.len() > 1 && spec.attach.len() == spec.p_results.len();
                    if paired {
                        let mut pq = query.clone();
                        pq.insert("result".to_string(), spec.p_results[ai].clone());
                        if let Some(p_it) = coll.find_item(&pq) {
                            if p_it.value.is_finite() {
                                for &(thr, ref lbl) in &spec.thresholds {
                                    if (thr < 1.0 && p_it.value < thr)
                                        || (thr >= 1.0 && p_it.value <= thr)
                                    {
                                        text.push_str(lbl);
                                        break;
                                    }
                                }
                            }
                        }
                    } else {
                        let mut sq = query.clone();
                        sq.insert("result".to_string(), "stars".to_string());
                        if let Some(star_it) = coll.find_item(&sq) {
                            if let Some(ref s) = star_it.str_value {
                                text.push_str(s);
                            }
                        }
                    }
                }
            }
        }
    }
    text
}

fn note_matches_tags(note: &NoteEntry, tab_tags: &BTreeMap<String, String>) -> bool {
    let Some(ref req) = note.fortags else {
        return true;
    };
    for (dim, allowed) in req {
        if let Some(cur) = tab_tags.get(dim) {
            if !allowed.iter().any(|a| a == cur) {
                return false;
            }
        }
    }
    true
}

fn render_collection(
    coll: &Collection,
    is_collect_layout: bool,
    print_collect_header: bool,
) -> String {
    render_collection_with_count(coll, is_collect_layout, print_collect_header).0
}

fn render_collection_with_count(
    coll: &Collection,
    is_collect_layout: bool,
    print_collect_header: bool,
) -> (String, usize) {
    let has_subset =
        term_has_subset_filter(&coll.layout_rows) || term_has_subset_filter(&coll.layout_cols);

    let mut panel_specs: Vec<(String, BTreeMap<String, String>)> = Vec::new();
    if coll.layout_tabs.is_empty() {
        panel_specs.push((String::new(), BTreeMap::new()));
    } else {
        for term in &coll.layout_tabs {
            expand_tab_factors(
                coll,
                &term.factors,
                Vec::new(),
                BTreeMap::new(),
                is_collect_layout,
                &mut panel_specs,
            );
        }
    }
    if panel_specs.is_empty() {
        panel_specs.push((String::new(), BTreeMap::new()));
    }

    type RenderedPanel = (String, String, usize, usize, BTreeMap<String, String>);
    let mut rendered_panels: Vec<RenderedPanel> = Vec::with_capacity(panel_specs.len());
    for (title, tab_tags) in panel_specs {
        let (body, nr, nc) = render_single_panel(coll, is_collect_layout, &tab_tags, has_subset);
        rendered_panels.push((title, body, nr, nc, tab_tags));
    }
    let n_tables = rendered_panels.len();

    let mut out = String::new();
    if print_collect_header {
        out.push_str(&format!("Collection: {}\n", coll.name));
        out.push_str(&format!("      Rows: {}\n", coll.raw_rowspec));
        out.push_str(&format!("   Columns: {}\n", coll.raw_colspec));
        if !coll.raw_tabspec.is_empty() {
            out.push_str(&format!("    Tables: {}\n", coll.raw_tabspec));
        }
        for (idx, (_, _, nr, nc, _)) in rendered_panels.iter().enumerate() {
            out.push_str(&format!("   Table {}: {} x {}\n", idx + 1, nr, nc));
        }
        if !coll.extra_table_rows.is_empty() {
            out.push_str(&format!(
                "   Table {}: {} x 1\n",
                rendered_panels.len() + 1,
                coll.extra_table_rows.len()
            ));
        }
        out.push('\n');
    }

    if let Some(ref t) = coll.title {
        if !t.is_empty() {
            out.push_str(t);
            out.push_str("\n\n");
        }
    }

    for (idx, (title, body, _, _, tab_tags)) in rendered_panels.iter().enumerate() {
        if idx > 0 {
            out.push_str("\n\n");
        }
        if !title.is_empty() {
            out.push_str(title);
            out.push_str("\n\n");
        }
        out.push_str(body);
        if n_tables > 1 {
            let matching_notes: Vec<&str> = coll
                .notes
                .iter()
                .filter(|n| n.fortags.is_some() && note_matches_tags(n, tab_tags))
                .map(|n| n.text.as_str())
                .collect();
            for nt in matching_notes {
                out.push('\n');
                out.push_str(nt);
            }
        }
    }

    if !coll.extra_table_rows.is_empty() {
        out.push_str("\n\n");
        for (idx, line) in coll.extra_table_rows.iter().enumerate() {
            if idx > 0 {
                out.push('\n');
            }
            out.push_str(line);
        }
    }

    let bottom_notes: Vec<&str> = coll
        .notes
        .iter()
        .filter(|n| n_tables == 1 || n.fortags.is_none())
        .map(|n| n.text.as_str())
        .collect();
    if !bottom_notes.is_empty() {
        out.push('\n');
        for nt in bottom_notes {
            out.push_str(nt);
            out.push('\n');
        }
    }

    (out.trim_end_matches('\n').to_string(), n_tables)
}

fn escape_html(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            other => out.push(other),
        }
    }
    out
}

fn render_collection_html(coll: &Collection, tableonly: bool) -> String {
    let has_subset =
        term_has_subset_filter(&coll.layout_rows) || term_has_subset_filter(&coll.layout_cols);
    let mut panel_specs: Vec<(String, BTreeMap<String, String>)> = Vec::new();
    if coll.layout_tabs.is_empty() {
        panel_specs.push((String::new(), BTreeMap::new()));
    } else {
        for term in &coll.layout_tabs {
            expand_tab_factors(
                coll,
                &term.factors,
                Vec::new(),
                BTreeMap::new(),
                false,
                &mut panel_specs,
            );
        }
    }
    if panel_specs.is_empty() {
        panel_specs.push((String::new(), BTreeMap::new()));
    }

    let mut html = String::new();
    if !tableonly {
        html.push_str("<!DOCTYPE html>\n<html>\n<head>\n<meta charset=\"utf-8\">\n");
        html.push_str(&format!("<title>{}</title>\n", escape_html(&coll.name)));
        html.push_str("</head>\n<body>\n");
    }
    for (title, tab_tags) in &panel_specs {
        if !title.is_empty() {
            html.push_str(&format!("<h3>{}</h3>\n", escape_html(title)));
        }
        let (cols, rows, body_cells, row_labels, _, _) =
            build_panel_grid(coll, false, tab_tags, has_subset);
        let max_hdr_depth = cols.iter().map(|c| c.headers.len()).max().unwrap_or(1);
        let hdr_tag = if coll.html_useth { "th" } else { "td" };
        if let Some(ref t) = coll.title {
            if !t.is_empty() {
                if coll.title_bold {
                    html.push_str(&format!("<p style=\"font-weight:bold\">{}</p>\n", escape_html(t)));
                } else {
                    html.push_str(&format!("<p>{}</p>\n", escape_html(t)));
                }
            }
        }
        if coll.html_useth {
            html.push_str("<table>\n<thead>\n");
            for level in 0..max_hdr_depth {
                html.push_str(&format!("<tr><{hdr_tag}></{hdr_tag}>"));
                for col in &cols {
                    html.push_str(&format!(
                        "<{hdr_tag}>{}</{hdr_tag}>",
                        escape_html(&col.headers[level])
                    ));
                }
                html.push_str("</tr>\n");
            }
            html.push_str("</thead>\n<tbody>\n");
        } else {
            html.push_str("<table>\n<tbody>\n");
            for level in 0..max_hdr_depth {
                html.push_str(&format!("<tr><{hdr_tag}></{hdr_tag}>"));
                for col in &cols {
                    html.push_str(&format!(
                        "<{hdr_tag}>{}</{hdr_tag}>",
                        escape_html(&col.headers[level])
                    ));
                }
                html.push_str("</tr>\n");
            }
        }
        for (i, row) in rows.iter().enumerate() {
            if row.is_header && row.label.is_empty() && row.tags.is_empty() {
                continue;
            }
            html.push_str("<tr>");
            html.push_str(&format!("<{hdr_tag}>{}</{hdr_tag}>", escape_html(&row_labels[i])));
            if row.is_header {
                for _ in &cols {
                    html.push_str("<td></td>");
                }
            } else {
                for cell in &body_cells[i] {
                    html.push_str(&format!("<td>{}</td>", escape_html(cell)));
                }
            }
            html.push_str("</tr>\n");
        }
        html.push_str("</tbody>\n</table>\n");
        for n in &coll.notes {
            if !note_matches_tags(n, tab_tags) {
                continue;
            }
            if coll.notes_bold {
                html.push_str(&format!("<p style=\"font-weight:bold\">{}</p>\n", escape_html(&n.text)));
            } else {
                html.push_str(&format!("<p>{}</p>\n", escape_html(&n.text)));
            }
        }
    }
    if !coll.extra_table_rows.is_empty() {
        html.push_str("<table>\n<tbody>\n");
        for line in &coll.extra_table_rows {
            html.push_str(&format!("<tr><td>{}</td></tr>\n", escape_html(line)));
        }
        html.push_str("</tbody>\n</table>\n");
    }
    if !tableonly {
        html.push_str("</body>\n</html>\n");
    }
    html
}

fn latex_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '\\' => out.push_str("\\textbackslash{}"),
            '&' => out.push_str("\\&"),
            '%' => out.push_str("\\%"),
            '$' => out.push_str("\\$"),
            '#' => out.push_str("\\#"),
            '_' => out.push_str("\\_"),
            '{' => out.push_str("\\{"),
            '}' => out.push_str("\\}"),
            '~' => out.push_str("\\textasciitilde{}"),
            '^' => out.push_str("\\textasciicircum{}"),
            other => out.push(other),
        }
    }
    out
}

fn render_collection_tex(coll: &Collection, tableonly: bool) -> String {
    let has_subset =
        term_has_subset_filter(&coll.layout_rows) || term_has_subset_filter(&coll.layout_cols);
    let mut out = String::new();
    if !tableonly {
        out.push_str("\\documentclass{article}\n\\begin{document}\n");
    }
    let mut panel_specs: Vec<(String, BTreeMap<String, String>)> = Vec::new();
    for term in &coll.layout_tabs {
        expand_tab_factors(
            coll,
            &term.factors,
            Vec::new(),
            BTreeMap::new(),
            false,
            &mut panel_specs,
        );
    }
    if panel_specs.is_empty() {
        panel_specs.push((String::new(), BTreeMap::new()));
    }

    for (panel_title, tab_tags) in &panel_specs {
        if coll.tex_begintable {
            out.push_str("\\begin{table}[!h]\n");
        }
        if coll.tex_centering {
            out.push_str("\\centering\n");
        }
        if let Some(ref t) = coll.title {
            if !t.is_empty() {
                let esc = latex_escape(t);
                if let Some(ref mac) = coll.title_latex {
                    out.push_str(&format!("\\{mac}{{{esc}}}\\\\\n"));
                } else if coll.title_bold {
                    out.push_str(&format!("\\textbf{{{esc}}}\\\\\n"));
                } else {
                    out.push_str(&format!("{esc}\\\\\n"));
                }
            }
        }
        if !panel_title.is_empty() {
            out.push_str(&format!("{}\\\\\n", latex_escape(panel_title)));
        }
        let (cols, rows, body_cells, row_labels, _, _) =
            build_panel_grid(coll, false, tab_tags, has_subset);
        let col_spec = format!("l{}", "r".repeat(cols.len()));
        out.push_str(&format!("\\begin{{tabular}}{{{col_spec}}}\n\\hline\n"));
        let max_hdr_depth = cols.iter().map(|c| c.headers.len()).max().unwrap_or(1);
        for level in 0..max_hdr_depth {
            let mut line = String::new();
            for col in &cols {
                line.push_str(" & ");
                line.push_str(&latex_escape(&col.headers[level]));
            }
            line.push_str(" \\\\\n");
            out.push_str(&line);
        }
        out.push_str("\\hline\n");
        for (i, row) in rows.iter().enumerate() {
            if row.is_header && row.label.is_empty() && row.tags.is_empty() {
                continue;
            }
            let mut line = latex_escape(&row_labels[i]);
            if row.is_header {
                for _ in &cols {
                    line.push_str(" & ");
                }
            } else {
                for cell in &body_cells[i] {
                    line.push_str(" & ");
                    line.push_str(&latex_escape(cell));
                }
            }
            line.push_str(" \\\\\n");
            out.push_str(&line);
        }
        out.push_str("\\hline\n\\end{tabular}\n");
        for n in &coll.notes {
            if !note_matches_tags(n, tab_tags) {
                continue;
            }
            let esc = latex_escape(&n.text);
            if let Some(ref mac) = coll.notes_latex {
                out.push_str(&format!("\\{mac}{{{esc}}}\\\\\n"));
            } else if coll.notes_bold {
                out.push_str(&format!("\\textbf{{{esc}}}\\\\\n"));
            } else {
                out.push_str(&format!("{esc}\\\\\n"));
            }
        }
        if coll.tex_begintable {
            out.push_str("\\end{table}\n");
        }
    }
    if !tableonly {
        out.push_str("\\end{document}\n");
    }
    out
}

fn pdf_escape_winansi(line: &str) -> String {
    let mut out = String::with_capacity(line.len());
    for ch in line.chars() {
        match ch {
            '\\' => out.push_str("\\\\"),
            '(' => out.push_str("\\("),
            ')' => out.push_str("\\)"),
            ' '..='~' => out.push(ch),
            '€' => out.push_str("\\200"),
            '‚' => out.push_str("\\202"),
            'ƒ' => out.push_str("\\203"),
            '„' => out.push_str("\\204"),
            '…' => out.push_str("\\205"),
            '†' => out.push_str("\\206"),
            '‡' => out.push_str("\\207"),
            'ˆ' => out.push_str("\\210"),
            '‰' => out.push_str("\\211"),
            'Š' => out.push_str("\\212"),
            '‹' => out.push_str("\\213"),
            'Œ' => out.push_str("\\214"),
            'Ž' => out.push_str("\\216"),
            '‘' => out.push_str("\\221"),
            '’' => out.push_str("\\222"),
            '“' => out.push_str("\\223"),
            '”' => out.push_str("\\224"),
            '•' => out.push_str("\\225"),
            '–' => out.push_str("\\226"),
            '—' => out.push_str("\\227"),
            '˜' => out.push_str("\\230"),
            '™' => out.push_str("\\231"),
            'š' => out.push_str("\\232"),
            '›' => out.push_str("\\233"),
            'œ' => out.push_str("\\234"),
            'ž' => out.push_str("\\236"),
            'Ÿ' => out.push_str("\\237"),
            '\u{00A0}'..='\u{00FF}' => out.push_str(&format!("\\{:03o}", ch as u32)),
            'χ' => out.push_str("chi"),
            'γ' => out.push_str("gamma"),
            'τ' => out.push_str("tau"),
            _ => out.push('?'),
        }
    }
    out
}

pub(super) fn render_collection_pdf(text: &str) -> Vec<u8> {
    const LINES_PER_PAGE: usize = 60;
    let all_lines: Vec<&str> = text.lines().collect();
    let chunks: Vec<&[&str]> = if all_lines.is_empty() {
        vec![&[]]
    } else {
        all_lines.chunks(LINES_PER_PAGE).collect()
    };
    let n_pages = chunks.len();

    // Object numbering:
    //   1 = Catalog, 2 = Pages, 3 = Font (/Courier /WinAnsiEncoding),
    //   then for each page i in 0..n_pages:
    //     page_obj = 4 + 2*i
    //     content_obj = 5 + 2*i
    let kids: String = (0..n_pages)
        .map(|i| format!("{} 0 R", 4 + 2 * i))
        .collect::<Vec<_>>()
        .join(" ");
    let mut objs: Vec<Vec<u8>> = vec![
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n".to_vec(),
        format!("2 0 obj\n<< /Type /Pages /Kids [{kids}] /Count {n_pages} >>\nendobj\n")
            .into_bytes(),
        b"3 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>\nendobj\n".to_vec(),
    ];
    for (i, chunk) in chunks.iter().enumerate() {
        let mut stream = String::from("BT\n/F1 10 Tf\n36 756 Td\n12 TL\n");
        for line in *chunk {
            let esc = pdf_escape_winansi(line);
            stream.push_str(&format!("({esc}) Tj T*\n"));
        }
        stream.push_str("ET\n");
        let sb = stream.as_bytes();
        let page_id = 4 + 2 * i;
        let content_id = 5 + 2 * i;
        objs.push(
            format!(
                "{page_id} 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Contents {content_id} 0 R /Resources << /Font << /F1 3 0 R >> >> >>\nendobj\n"
            )
            .into_bytes(),
        );
        let mut content_obj =
            format!("{content_id} 0 obj\n<< /Length {} >>\nstream\n", sb.len()).into_bytes();
        content_obj.extend_from_slice(sb);
        content_obj.extend_from_slice(b"\nendstream\nendobj\n");
        objs.push(content_obj);
    }

    let mut pdf = Vec::new();
    pdf.extend_from_slice(b"%PDF-1.4\n");
    let mut offsets = Vec::with_capacity(objs.len());
    for o in &objs {
        offsets.push(pdf.len());
        pdf.extend_from_slice(o);
    }
    let xref_pos = pdf.len();
    pdf.extend_from_slice(format!("xref\n0 {}\n0000000000 65535 f \n", objs.len() + 1).as_bytes());
    for off in offsets {
        pdf.extend_from_slice(format!("{off:010} 00000 n \n").as_bytes());
    }
    pdf.extend_from_slice(
        format!(
            "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n",
            objs.len() + 1
        )
        .as_bytes(),
    );
    pdf
}

/// Populate a collection from a one-way or two-way `svy: tabulate ..., collect` execution.
pub(super) fn populate_svy_tab_collection(
    store: &mut CollectionStore,
    dataset: &Dataset,
    st: &crate::svy::tabulate::SvyTabState,
    opts: &crate::svy::tabulate::SvyTabDisplayOpts,
    coll_name: &str,
) {
    let mut coll = Collection::new(coll_name.to_string());
    coll.zerocounts = true;
    coll.nototals = false;
    coll.totals_dims = None;

    let row_var = &st.row_var;
    if let Some(rc) = dataset.variable_index(row_var) {
        let lbl = normalize_dashes(&dataset.variables[rc].label);
        if !lbl.is_empty() {
            coll.var_labels.insert(row_var.clone(), lbl.clone());
            coll.dim_labels.insert(row_var.clone(), lbl);
        }
    }
    for (ri, rcell) in st.row_vals.iter().enumerate() {
        let k = crate::regression::cell_key_string(rcell);
        let lbl = st.row_labels.get(ri).cloned().unwrap_or_else(|| k.clone());
        coll.ensure_dim_level(row_var, &k);
        coll.set_level_label(row_var, &k, normalize_dashes(&lbl));
    }
    coll.ensure_dim_level(row_var, ".m");
    coll.set_level_label(row_var, ".m", "Total".to_string());

    if let Some(ref col_var) = st.col_var {
        if let Some(cc) = dataset.variable_index(col_var) {
            let lbl = normalize_dashes(&dataset.variables[cc].label);
            if !lbl.is_empty() {
                coll.var_labels.insert(col_var.clone(), lbl.clone());
                coll.dim_labels.insert(col_var.clone(), lbl);
            }
        }
        for (ci, ccell) in st.col_vals.iter().enumerate() {
            let k = crate::regression::cell_key_string(ccell);
            let lbl = st.col_labels.get(ci).cloned().unwrap_or_else(|| k.clone());
            coll.ensure_dim_level(col_var, &k);
            coll.set_level_label(col_var, &k, normalize_dashes(&lbl));
        }
        coll.ensure_dim_level(col_var, ".m");
        coll.set_level_label(col_var, ".m", "Total".to_string());
    }

    let mult = if opts.percent { 100.0 } else { 1.0 };
    let res_key = if opts.percent {
        "percent"
    } else if opts.count {
        "count"
    } else if opts.row {
        "row"
    } else if opts.column {
        "col"
    } else {
        "proportion"
    };
    coll.ensure_dim_level("result", res_key);
    coll.set_level_label("result", res_key, res_key.to_string());
    if opts.se {
        coll.ensure_dim_level("result", "se");
        coll.set_level_label("result", "se", "SE".to_string());
    }
    if opts.obs {
        coll.ensure_dim_level("result", "obs");
        coll.set_level_label("result", "obs", "Obs".to_string());
    }

    for (ri, rcell) in st.row_vals.iter().enumerate() {
        let rk = crate::regression::cell_key_string(rcell);
        for ci in 0..st.c {
            let mut tags = BTreeMap::new();
            tags.insert(row_var.clone(), rk.clone());
            if let Some(ref col_var) = st.col_var {
                let ck = crate::regression::cell_key_string(&st.col_vals[ci]);
                tags.insert(col_var.clone(), ck);
            }
            let idx = ri * st.c + ci;
            let val = if opts.count {
                st.count_mat[idx]
            } else if opts.row {
                st.row_prop_mat[idx] * mult
            } else if opts.column {
                st.col_prop_mat[idx] * mult
            } else {
                st.prop_mat[idx] * mult
            };
            let mut t1 = tags.clone();
            t1.insert("result".to_string(), res_key.to_string());
            coll.upsert_item(CollectionItem {
                tags: t1,
                value: val,
                str_value: None,
                is_zero_count: false,
                result_kind: res_key.to_string(),
            });
            if opts.se {
                let mut t2 = tags.clone();
                t2.insert("result".to_string(), "se".to_string());
                coll.upsert_item(CollectionItem {
                    tags: t2,
                    value: st.se_mat[idx] * if opts.count { 1.0 } else { mult },
                    str_value: None,
                    is_zero_count: false,
                    result_kind: "se".to_string(),
                });
            }
            if opts.obs {
                let mut t3 = tags;
                t3.insert("result".to_string(), "obs".to_string());
                coll.upsert_item(CollectionItem {
                    tags: t3,
                    value: st.obs_mat[idx],
                    str_value: None,
                    is_zero_count: false,
                    result_kind: "obs".to_string(),
                });
            }
        }
    }
    store.collections.insert(coll_name.to_string(), coll);
    store.current = coll_name.to_string();
}

/// Populate a collection from a two-way `tabulate ..., collect` execution.
#[allow(clippy::too_many_arguments)]
pub(super) fn populate_tabulate_twoway_collection(
    store: &mut CollectionStore,
    dataset: &Dataset,
    row_var: &str,
    col_var: &str,
    r_col: usize,
    c_col: usize,
    rkeys: &[String],
    ckeys: &[String],
    rlabels: &[String],
    clabels: &[String],
    table: &[Vec<usize>],
    r_map: &HashMap<String, Cell>,
    coll_name: &str,
    append: bool,
) {
    let mut coll = if append {
        {
            store
                .collections
                .get(coll_name)
                .cloned()
                .unwrap_or_else(|| Collection::new(coll_name.to_string()))
        }
    } else {
        Collection::new(coll_name.to_string())
    };
    coll.is_from_append = append || coll.is_from_append;
    coll.zerocounts = true;
    coll.nototals = false;
    coll.totals_dims = None;

    let r_var_lbl = normalize_dashes(&dataset.variables[r_col].label);
    let c_var_lbl = normalize_dashes(&dataset.variables[c_col].label);
    if !r_var_lbl.is_empty() {
        coll.var_labels.insert(row_var.to_string(), r_var_lbl.clone());
        coll.dim_labels.insert(row_var.to_string(), r_var_lbl);
    }
    if !c_var_lbl.is_empty() {
        coll.var_labels.insert(col_var.to_string(), c_var_lbl.clone());
        coll.dim_labels.insert(col_var.to_string(), c_var_lbl);
    }

    for (k, lbl) in rkeys.iter().zip(rlabels.iter()) {
        coll.ensure_dim_level(row_var, k);
        coll.set_level_label(row_var, k, normalize_dashes(lbl));
    }
    coll.ensure_dim_level(row_var, ".m");
    coll.set_level_label(row_var, ".m", "Total".to_string());

    for (k, lbl) in ckeys.iter().zip(clabels.iter()) {
        coll.ensure_dim_level(col_var, k);
        coll.set_level_label(col_var, k, normalize_dashes(lbl));
    }
    coll.ensure_dim_level(col_var, ".m");
    coll.set_level_label(col_var, ".m", "Total".to_string());

    coll.ensure_dim_level("result", "frequency");
    coll.set_level_label("result", "frequency", "Frequency".to_string());

    let nr = rkeys.len();
    let nc = ckeys.len();
    let row_totals: Vec<usize> = table.iter().map(|row| row.iter().sum()).collect();
    let col_totals: Vec<usize> = (0..nc)
        .map(|ci| table.iter().map(|row| row[ci]).sum())
        .collect();
    let grand_total: usize = row_totals.iter().sum();

    for (ri, rk) in rkeys.iter().enumerate() {
        for (ci, ck) in ckeys.iter().enumerate() {
            let mut tags = BTreeMap::new();
            tags.insert(row_var.to_string(), rk.clone());
            tags.insert(col_var.to_string(), ck.clone());
            tags.insert("result".to_string(), "frequency".to_string());
            coll.upsert_item(CollectionItem {
                tags,
                value: table[ri][ci] as f64,
                str_value: None,
                is_zero_count: false,
                result_kind: "frequency".to_string(),
            });
        }
        let mut rtot_tags = BTreeMap::new();
        rtot_tags.insert(row_var.to_string(), rk.clone());
        rtot_tags.insert(col_var.to_string(), ".m".to_string());
        rtot_tags.insert("result".to_string(), "frequency".to_string());
        coll.upsert_item(CollectionItem {
            tags: rtot_tags,
            value: row_totals[ri] as f64,
            str_value: None,
            is_zero_count: false,
            result_kind: "frequency".to_string(),
        });
    }
    for (ci, ck) in ckeys.iter().enumerate() {
        let mut ctot_tags = BTreeMap::new();
        ctot_tags.insert(row_var.to_string(), ".m".to_string());
        ctot_tags.insert(col_var.to_string(), ck.clone());
        ctot_tags.insert("result".to_string(), "frequency".to_string());
        coll.upsert_item(CollectionItem {
            tags: ctot_tags,
            value: col_totals[ci] as f64,
            str_value: None,
            is_zero_count: false,
            result_kind: "frequency".to_string(),
        });
    }
    let mut gtot_tags = BTreeMap::new();
    gtot_tags.insert(row_var.to_string(), ".m".to_string());
    gtot_tags.insert(col_var.to_string(), ".m".to_string());
    gtot_tags.insert("result".to_string(), "frequency".to_string());
    coll.upsert_item(CollectionItem {
        tags: gtot_tags,
        value: grand_total as f64,
        str_value: None,
        is_zero_count: false,
        result_kind: "frequency".to_string(),
    });

    // Store measures of association items and formatted Table 2 composite lines.
    let df = nr.saturating_sub(1) * nc.saturating_sub(1);
    let mut assoc_rows: Vec<String> = Vec::new();
    let mut push_stat = |name: &str, val: f64| {
        coll.ensure_dim_level("result", name);
        let mut tags = BTreeMap::new();
        tags.insert("result".to_string(), name.to_string());
        tags.insert("item_type".to_string(), "ma".to_string());
        coll.upsert_item(CollectionItem {
            tags,
            value: val,
            str_value: None,
            is_zero_count: false,
            result_kind: name.to_string(),
        });
    };

    if let Some(chi2) = r_map.get("chi2").and_then(Cell::as_number) {
        push_stat("chi2", chi2);
        push_stat("df_chi2", df as f64);
        if let Some(p) = r_map.get("p").and_then(Cell::as_number) {
            push_stat("p", p);
            assoc_rows.push(format!("Pearson \u{03c7}\u{00b2}({df}) = {chi2:.4}  Pr = {p:.4}"));
        } else {
            assoc_rows.push(format!("Pearson \u{03c7}\u{00b2}({df}) = {chi2:.4}"));
        }
    }
    if let Some(lr) = r_map.get("chi2_lr").and_then(Cell::as_number) {
        push_stat("chi2_lr", lr);
        push_stat("df_lr", df as f64);
        if let Some(plr) = r_map.get("p_lr").and_then(Cell::as_number) {
            push_stat("p_lr", plr);
            assoc_rows.push(format!("LR \u{03c7}\u{00b2}({df}) = {lr:.4}  Pr = {plr:.4}"));
        } else {
            assoc_rows.push(format!("LR \u{03c7}\u{00b2}({df}) = {lr:.4}"));
        }
    }
    if let Some(v) = r_map.get("CramersV").and_then(Cell::as_number) {
        push_stat("CramersV", v);
        assoc_rows.push(format!("Cram\u{00e9}r's V = {v:.4}"));
    }
    if let Some(g) = r_map.get("gamma").and_then(Cell::as_number) {
        push_stat("gamma", g);
        if let Some(ase) = r_map.get("ase_gam").and_then(Cell::as_number) {
            push_stat("ase_gam", ase);
            assoc_rows.push(format!(
                "Goodman and Kruskal's \u{03b3} = {g:.4}  ASE = {ase:.4}"
            ));
        } else {
            assoc_rows.push(format!("Goodman and Kruskal's \u{03b3} = {g:.4}"));
        }
    }
    if let Some(tb) = r_map.get("taub").and_then(Cell::as_number) {
        push_stat("taub", tb);
        if let Some(ase) = r_map.get("ase_taub").and_then(Cell::as_number) {
            push_stat("ase_taub", ase);
            assoc_rows.push(format!("Kendall's \u{03c4}_b = {tb:.4}  ASE = {ase:.4}"));
        } else {
            assoc_rows.push(format!("Kendall's \u{03c4}_b = {tb:.4}"));
        }
    }
    if let Some(pe) = r_map.get("p_exact").and_then(Cell::as_number) {
        push_stat("p_exact", pe);
        assoc_rows.push(format!("Fisher's exact = {pe:.4}"));
    }
    if let Some(p1e) = r_map.get("p1_exact").and_then(Cell::as_number) {
        push_stat("p1_exact", p1e);
        assoc_rows.push(format!("1-sided Fisher's exact = {p1e:.4}"));
    }

    if !append {
        coll.extra_table_rows = assoc_rows;
        coll.layout_rows = vec![LayoutTerm {
            factors: vec![DimFactor {
                dim: row_var.to_string(),
                levels: None,
            }],
        }];
        coll.layout_cols = vec![LayoutTerm {
            factors: vec![DimFactor {
                dim: col_var.to_string(),
                levels: None,
            }],
        }];
        coll.layout_tabs = Vec::new();
        coll.raw_rowspec = format!("{row_var}#result result");
        coll.raw_colspec = format!("{col_var} _overall");
        coll.raw_tabspec = "cmdset#item_type".to_string();
    } else {
        coll.extra_table_rows.extend(assoc_rows);
    }

    let cname = coll_name.to_string();
    {
        let st = &mut *store;
        st.current = cname.clone();
        st.collections.insert(cname, coll);
    };
}

pub(super) fn populate_lcstats_collection(
    store: &mut CollectionStore,
    cname: &str,
    model_names: &[String],
    stat_names: &[&str],
    rows_mat: &[Vec<f64>],
    note: String,
) {
    let mut coll = Collection::new(cname.to_string());
    coll.title = Some("Latent class statistics".to_string());
    for mn in model_names {
        coll.ensure_dim_level("model", mn);
    }
    for &sn in stat_names {
        coll.ensure_dim_level("stat", sn);
    }
    for (ri, mn) in model_names.iter().enumerate() {
        for (ci, &sn) in stat_names.iter().enumerate() {
            if let Some(&val) = rows_mat.get(ri).and_then(|r| r.get(ci)) {
                if val.is_finite() {
                    let mut tags = BTreeMap::new();
                    tags.insert("model".to_string(), mn.clone());
                    tags.insert("stat".to_string(), sn.to_string());
                    coll.upsert_item(CollectionItem {
                        tags,
                        value: val,
                        str_value: None,
                        is_zero_count: false,
                        result_kind: sn.to_string(),
                    });
                }
            }
        }
    }
    coll.layout_rows = vec![LayoutTerm {
        factors: vec![DimFactor {
            dim: "model".to_string(),
            levels: None,
        }],
    }];
    coll.layout_cols = vec![LayoutTerm {
        factors: vec![DimFactor {
            dim: "stat".to_string(),
            levels: None,
        }],
    }];
    coll.raw_rowspec = "model".to_string();
    coll.raw_colspec = "stat".to_string();
    coll.notes.push(NoteEntry {
        text: note,
        fortags: None,
    });
    let key = cname.to_string();
    store.current = key.clone();
    store.collections.insert(key, coll);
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
                    validate_stata_nformat(&fmt)?;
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
        if row_factors.is_empty() && col_factors.is_empty() && tab_factors.is_empty() && !cmd_specs.is_empty() && stat_specs.is_empty() {
            row_factors.push(DimFactor {
                dim: "colname".to_string(),
                levels: None,
            });
            col_factors.push(DimFactor {
                dim: "command".to_string(),
                levels: None,
            });
            col_factors.push(DimFactor {
                dim: "result".to_string(),
                levels: None,
            });
        }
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
            {
                let st = &self.collections;
                st.collections
                    .get(&coll_name)
                    .cloned()
                    .unwrap_or_else(|| Collection::new(coll_name.clone()))
            }
        } else {
            Collection::new(coll_name.clone())
        };
        coll.is_from_append = append || coll.is_from_append;
        coll.ci_level = self.default_level;
        for (k, v) in var_labels {
            coll.var_labels.insert(k, v);
        }
        coll.zerocounts = zerocounts;
        coll.nototals = nototals;
        coll.totals_dims = totals_dims;
        if let Some(ref sn) = style_name {
            let is_builtin = matches!(
                sn.as_str(),
                "table-1"
                    | "table-2"
                    | "table-right"
                    | "table-tab2"
                    | "table-reg1"
                    | "table-reg2"
                    | "table-reg3"
                    | "table-reg1-fv1"
                    | "table-reg2-fv1"
                    | "style-table"
                    | "dtable"
                    | "etable"
                    | "anova"
            );
            if !is_builtin {
                let mut fname = sn.clone();
                if !fname.to_ascii_lowercase().ends_with(".stjson") {
                    fname.push_str(".stjson");
                }
                if let Some(path) = self.resolve_path(&fname).ok().filter(|p| p.is_file()) {
                    if let Ok(content) = std::fs::read_to_string(&path) {
                        if let Ok(loaded) = deserialize_collection_json(&content) {
                            apply_loaded_style(&mut coll, &loaded, false, false);
                        }
                    }
                }
            }
            coll.style_name = Some(sn.clone());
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
            let all_has_statcmd_dim_pre = col_factors.iter().any(|f| f.dim == "statcmd")
                || row_factors.iter().any(|f| f.dim == "statcmd");
            if all_has_statcmd_dim_pre && !cmd_specs.is_empty() {
                for (ci, cspec) in cmd_specs.iter().enumerate() {
                    let ck = (ci + 1).to_string();
                    coll.ensure_dim_level("statcmd", &ck);
                    if !coll.level_labels.contains_key(&("statcmd".to_string(), ck.clone())) {
                        coll.set_level_label("statcmd", &ck, cspec.command.clone());
                    }
                }
            }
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
                    let sc_key = (cmd_specs.len() + 1).to_string();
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
                    if !coll.total_allowed_for_combo(&data_dim_names, &marginal_dims) {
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
                            str_value: None,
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
                                "{}={}",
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
                                str_value: None,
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
                                let sc_key = (cmd_specs.len() + 1).to_string();
                                tags.insert("statcmd".to_string(), sc_key);
                                tags.insert("colname".to_string(), vn.clone());
                                tags.insert("var".to_string(), vn.clone());
                                let vlbl = coll
                                    .var_labels
                                    .get(vn)
                                    .cloned()
                                    .unwrap_or_else(|| vn.clone());
                                coll.ensure_dim_level("colname", vn);
                                coll.set_level_label("colname", vn, vlbl.clone());
                                coll.ensure_dim_level("var", vn);
                                coll.set_level_label("var", vn, vlbl);
                            }
                        }
                        coll.upsert_item(CollectionItem {
                            tags,
                            value: val,
                            str_value: None,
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
                    let sc_key = cmd_idx.clone();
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
                    if !coll.total_allowed_for_combo(&data_dim_names, &marginal_dims) {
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
                        base_tags.insert("statcmd".to_string(), cmd_idx.clone());
                    }

                    let cmd_word = split_word(cspec.command.trim()).0.to_ascii_lowercase();

                    if cspec.explist.is_empty() {
                        // Default: `_r_b` if `r(table)` exists (estimation command), else all r() scalars.
                        if let Some(rtab) = self.r_matrices.get("table").cloned() {
                            let inferred_bases = infer_command_factor_bases(
                                self.dataset.as_ref(),
                                &cspec.command,
                                &rtab.col_names,
                            );
                            let row_stats = [
                                (0usize, "_r_b"),
                                (1, "_r_se"),
                                (2, "_r_z"),
                                (3, "_r_p"),
                                (4, "_r_lb"),
                                (5, "_r_ub"),
                            ];
                            for &(ri, stat_name) in &row_stats {
                                if ri >= rtab.rows {
                                    continue;
                                }
                                coll.ensure_dim_level("result", stat_name);
                                if !coll
                                    .level_labels
                                    .contains_key(&("result".to_string(), stat_name.to_string()))
                                {
                                    coll.set_level_label(
                                        "result",
                                        stat_name,
                                        default_result_label(stat_name),
                                    );
                                }
                                let base_val = if stat_name == "_r_b" || stat_name == "_r_se" {
                                    0.0
                                } else {
                                    f64::NAN
                                };
                                let mut inserted_bases: std::collections::HashSet<String> =
                                    std::collections::HashSet::new();
                                for j in 0..rtab.cols {
                                    let pname = rtab.col_names.get(j).cloned().unwrap_or_default();
                                    if !pname.contains('#') && is_factor_level_token(&pname) {
                                        if let Some((_, var)) = pname.split_once('.') {
                                            if let Some(base_lvl) = inferred_bases.get(var) {
                                                if inserted_bases.insert(var.to_string()) {
                                                    let bpname = format!("{base_lvl}.{var}");
                                                    let bplbl = factor_term_label(
                                                        self.dataset.as_ref(),
                                                        &bpname,
                                                    );
                                                    coll.ensure_colname_level(&bpname, bplbl);
                                                    coll.base_colnames
                                                        .insert(bpname.clone(), BaseKind::Factor);
                                                    let mut btags = base_tags.clone();
                                                    btags.insert("colname".to_string(), bpname);
                                                    btags.insert(
                                                        "result".to_string(),
                                                        stat_name.to_string(),
                                                    );
                                                    coll.upsert_item(CollectionItem {
                                                        tags: btags,
                                                        value: base_val,
                                                        str_value: None,
                                                        is_zero_count: false,
                                                        result_kind: stat_name.to_string(),
                                                    });
                                                }
                                            }
                                        }
                                    }
                                    let plbl = factor_term_label(self.dataset.as_ref(), &pname);
                                    coll.ensure_colname_level(&pname, plbl);
                                    let mut tags = base_tags.clone();
                                    tags.insert("colname".to_string(), pname);
                                    tags.insert("result".to_string(), stat_name.to_string());
                                    let val = rtab.get(ri, j);
                                    coll.upsert_item(CollectionItem {
                                        tags,
                                        value: val,
                                        str_value: None,
                                        is_zero_count: false,
                                        result_kind: stat_name.to_string(),
                                    });
                                }
                            }
                            if rtab.rows >= 6 {
                                coll.ensure_dim_level("result", "_r_ci");
                                if !coll
                                    .level_labels
                                    .contains_key(&("result".to_string(), "_r_ci".to_string()))
                                {
                                    coll.set_level_label(
                                        "result",
                                        "_r_ci",
                                        default_result_label("_r_ci"),
                                    );
                                }
                            }
                            if !coll.autolevels.contains_key("result") {
                                if stat_specs.is_empty() {
                                    let mut auto = vec!["_r_b".to_string()];
                                    if rtab.rows > 1 {
                                        auto.push("_r_se".to_string());
                                    }
                                    coll.autolevels.insert("result".to_string(), auto);
                                } else {
                                    let mut auto: Vec<String> = Vec::new();
                                    for sp in &stat_specs {
                                        if !auto.contains(&sp.stat) {
                                            auto.push(sp.stat.clone());
                                        }
                                    }
                                    auto.push("_r_b".to_string());
                                    coll.autolevels.insert("result".to_string(), auto);
                                }
                            }
                        } else {
                            let mut keys: Vec<String> = self.r_results.keys().cloned().collect();
                            keys.sort();
                            for k in keys {
                                if let Some(val) = self.r_results.get(&k).and_then(Cell::as_number) {
                                    coll.ensure_dim_level("result", &k);
                                    if !coll.level_labels.contains_key(&("result".to_string(), k.clone())) {
                                        let lbl = if cmd_word == "ttest" && k == "p" {
                                            "Two-sided p-value".to_string()
                                        } else {
                                            default_result_label(&k)
                                        };
                                        coll.set_level_label("result", &k, lbl);
                                    }
                                    let mut tags = base_tags.clone();
                                    tags.insert("result".to_string(), k.clone());
                                    coll.upsert_item(CollectionItem {
                                        tags,
                                        value: val,
                                        str_value: None,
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
                                            let inferred_bases = infer_command_factor_bases(
                                                self.dataset.as_ref(),
                                                &cspec.command,
                                                &rtab.col_names,
                                            );
                                            let mut inserted_bases: std::collections::HashSet<String> =
                                                std::collections::HashSet::new();
                                            let base_val = if stat_tok == "_r_b" || stat_tok == "_r_se" {
                                                0.0
                                            } else {
                                                f64::NAN
                                            };
                                            for j in 0..rtab.cols {
                                                let pname = rtab.col_names.get(j).cloned().unwrap_or_default();
                                                if !pname.contains('#') && is_factor_level_token(&pname) {
                                                    if let Some((_, var)) = pname.split_once('.') {
                                                        if let Some(base_lvl) = inferred_bases.get(var) {
                                                            if inserted_bases.insert(var.to_string()) {
                                                                let bpname = format!("{base_lvl}b.{var}");
                                                                let bplbl = factor_term_label(
                                                                    self.dataset.as_ref(),
                                                                    &bpname,
                                                                );
                                                                coll.ensure_colname_level(&bpname, bplbl);
                                                                let mut btags = base_tags.clone();
                                                                btags.insert("colname".to_string(), bpname);
                                                                btags.insert(
                                                                    "result".to_string(),
                                                                    stat_tok.clone(),
                                                                );
                                                                coll.upsert_item(CollectionItem {
                                                                    tags: btags,
                                                                    value: base_val,
                                                                    str_value: None,
                                                                    is_zero_count: false,
                                                                    result_kind: stat_tok.clone(),
                                                                });
                                                            }
                                                        }
                                                    }
                                                }
                                                let plbl = factor_term_label(self.dataset.as_ref(), &pname);
                                                coll.ensure_colname_level(&pname, plbl);
                                                let mut tags = base_tags.clone();
                                                tags.insert("colname".to_string(), pname);
                                                tags.insert("result".to_string(), stat_tok.clone());
                                                let val = rtab.get(ri, j);
                                                coll.upsert_item(CollectionItem {
                                                    tags,
                                                    value: val,
                                                    str_value: None,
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
                                                    str_value: None,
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
                                            str_value: None,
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
                                        str_value: None,
                                        is_zero_count: false,
                                        result_kind: name.clone(),
                                    });
                                }
                                CmdExp::NamedMatrixExpr { alias, expr } => {
                                    let mat = self.eval_matrix_expr(expr)?;
                                    coll.ensure_dim_level("result", alias);
                                    if !coll.level_labels.contains_key(&("result".to_string(), alias.clone())) {
                                        coll.set_level_label("result", alias, alias.clone());
                                    }
                                    for r in 0..mat.rows {
                                        let rname = mat.row_names.get(r).cloned().unwrap_or_default();
                                        let req = mat.row_eqs.get(r).cloned().unwrap_or_default();
                                        if !rname.is_empty() {
                                            coll.ensure_dim_level("rowname", &rname);
                                            if !coll.level_labels.contains_key(&("rowname".to_string(), rname.clone())) {
                                                let rlbl = factor_term_label(self.dataset.as_ref(), &rname);
                                                coll.set_level_label("rowname", &rname, rlbl);
                                            }
                                        }
                                        if !req.is_empty() {
                                            coll.ensure_dim_level("roweq", &req);
                                            if !coll.level_labels.contains_key(&("roweq".to_string(), req.clone())) {
                                                let qlbl = factor_term_label(self.dataset.as_ref(), &req);
                                                coll.set_level_label("roweq", &req, qlbl);
                                            }
                                        }
                                        for c in 0..mat.cols {
                                            let raw_cname = mat.col_names.get(c).cloned().unwrap_or_default();
                                            let raw_ceq = mat.col_eqs.get(c).cloned().unwrap_or_default();
                                            let (ceq, cname) = if raw_ceq.is_empty() {
                                                if let Some((eq_p, cn_p)) = raw_cname.split_once(':') {
                                                    (eq_p.to_string(), cn_p.to_string())
                                                } else {
                                                    (String::new(), raw_cname)
                                                }
                                            } else {
                                                (raw_ceq, raw_cname)
                                            };
                                            if !cname.is_empty() {
                                                coll.ensure_dim_level("colname", &cname);
                                                if !coll.level_labels.contains_key(&("colname".to_string(), cname.clone())) {
                                                    let clbl = factor_term_label(self.dataset.as_ref(), &cname);
                                                    coll.set_level_label("colname", &cname, clbl);
                                                }
                                            }
                                            if !ceq.is_empty() {
                                                coll.ensure_dim_level("coleq", &ceq);
                                                if !coll.level_labels.contains_key(&("coleq".to_string(), ceq.clone())) {
                                                    let qlbl = factor_term_label(self.dataset.as_ref(), &ceq);
                                                    coll.set_level_label("coleq", &ceq, qlbl);
                                                }
                                            }
                                            let mut tags = base_tags.clone();
                                            tags.insert("result".to_string(), alias.clone());
                                            if !rname.is_empty() {
                                                tags.insert("rowname".to_string(), rname.clone());
                                            }
                                            if !req.is_empty() {
                                                tags.insert("roweq".to_string(), req.clone());
                                            }
                                            if !cname.is_empty() {
                                                tags.insert("colname".to_string(), cname.clone());
                                            }
                                            if !ceq.is_empty() {
                                                tags.insert("coleq".to_string(), ceq.clone());
                                            }
                                            coll.upsert_item(CollectionItem {
                                                tags,
                                                value: mat.get(r, c),
                                                str_value: None,
                                                is_zero_count: false,
                                                result_kind: alias.clone(),
                                            });
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        // Persist collection and make it current
        let rendered = render_collection(&coll, false, false);
        {
            let st = &mut self.collections;
            st.current = coll_name.clone();
            st.collections.insert(coll_name, coll);
        };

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

    pub(super) fn clear_all_collections(&mut self) {
        self.collections.collections.clear();
        self.collections.current.clear();
        self.collect_settings = CollectSettings::default();
        self.set_s_results_pairs(&[
            ("current", String::new()),
            ("collections", String::new()),
            ("k_collections", "0".to_string()),
            ("collection", String::new()),
        ]);
    }

    fn set_s_results_pairs(&mut self, pairs: &[(&str, String)]) {
        self.s_results.clear();
        for (k, v) in pairs {
            self.s_results
                .insert((*k).to_string(), Cell::String(v.clone()));
        }
    }

    fn ensure_target_collection(&mut self, name_override: Option<&str>, clear: bool) -> String {
        {
            let st = &mut self.collections;
            let target = if let Some(n) = name_override {
                n.to_string()
            } else if !st.current.is_empty() && st.collections.contains_key(&st.current) {
                st.current.clone()
            } else {
                "default".to_string()
            };
            if clear || !st.collections.contains_key(&target) {
                st.collections
                    .insert(target.clone(), Collection::new(target.clone()));
            }
            st.current = target.clone();
            target
        }
    }

    pub(super) fn exec_collect_prefix(
        &mut self,
        prefix_spec: &str,
        target_cmd: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let target_cmd = target_cmd.trim();
        if target_cmd.is_empty() {
            return Err(rc_err(198, "collect prefix requires a command"));
        }
        let (explist_str, opts_str) = split_comma(prefix_spec);
        let opt_tokens = split_option_tokens(opts_str);
        let mut name_override: Option<String> = None;
        let mut user_tags: Vec<(String, String)> = Vec::new();
        let mut clear_coll = false;
        let mut opt_quietly = false;
        for opt in &opt_tokens {
            let low = opt.to_ascii_lowercase();
            if let Some(n) = parse_paren_option(opt, &["name"]) {
                let name = strip_quotes(n.trim()).trim().to_string();
                if !name.is_empty() {
                    name_override = Some(name);
                }
            } else if let Some(t) = parse_paren_option_balanced(opt, &["tag", "tags"]) {
                user_tags.extend(parse_collect_tags(t));
            } else if low == "clear" {
                clear_coll = true;
            } else if matches!(low.as_str(), "qui" | "quie" | "quiet" | "quietl" | "quietly") {
                opt_quietly = true;
            }
        }
        let target_name = self.ensure_target_collection(name_override.as_deref(), clear_coll);

        // Check for `by`/`bysort`/`bys` prefix on the target command.
        let (first_word, after_first) = split_word(target_cmd);
        let first_low = first_word.to_ascii_lowercase();
        let by_sort = if first_low == "by" {
            Some(false)
        } else if matches!(first_low.as_str(), "bysort" | "bys") {
            Some(true)
        } else {
            None
        };

        if let Some(do_sort) = by_sort {
            if let Some(colon_pos) = find_top_level_char(after_first, ':') {
                let by_prefix_raw = after_first[..colon_pos].trim();
                let inner_cmd = after_first[colon_pos + 1..].trim();
                if !by_prefix_raw.is_empty() && !inner_cmd.is_empty() {
                    const E_SENTINEL: &str = "__dodo_e_stale_sentinel__";
                    let eff_quiet = quiet || opt_quietly;
                    let group_meta = self.exec_by_with_hook(
                        after_first,
                        do_sort,
                        eff_quiet,
                        true,
                        |interp, cmd, q, group_tags, g_idx| {
                            let mut g_tags = user_tags.clone();
                            g_tags.extend(group_tags.iter().cloned());
                            let prev_e = interp.e_results.clone();
                            let prev_em = interp.e_matrices.clone();
                            interp
                                .e_results
                                .insert(E_SENTINEL.to_string(), Cell::Number(0.0));
                            interp.r_results.clear();
                            interp.r_matrices.clear();
                            let cmd_res = interp.exec_command_line(cmd, q);
                            let sentinel_cleared = interp.e_results.remove(E_SENTINEL).is_none();
                            cmd_res?;
                            let include_e = sentinel_cleared
                                || interp.e_results != prev_e
                                || !matrices_map_eq(&interp.e_matrices, &prev_em);
                            interp.ingest_command_results(
                                &target_name,
                                explist_str,
                                &g_tags,
                                inner_cmd,
                                g_idx == 0,
                                include_e,
                            );
                            Ok(())
                        },
                    )?;
                    {
                        let st = &mut self.collections;
                        if let Some(coll) = st.collections.get_mut(&target_name) {
                            for meta in &group_meta {
                                coll.dim_labels
                                    .insert(meta.name.clone(), meta.label.clone());
                                if let Some(levels) = coll.dim_order.get(&meta.name).cloned() {
                                    for lv in levels {
                                        if let Some(lbl) = meta.value_labels.get(&lv) {
                                            coll.set_level_label(&meta.name, &lv, lbl.clone());
                                        }
                                    }
                                }
                            }
                        }
                    };
                    self.set_s_results_pairs(&[("collection", target_name)]);
                    return Ok(());
                }
            }
        }

        // Standard (non-`by`) command execution
        const E_SENTINEL: &str = "__dodo_e_stale_sentinel__";
        let prev_e = self.e_results.clone();
        let prev_em = self.e_matrices.clone();
        self.e_results.insert(E_SENTINEL.to_string(), Cell::Number(0.0));
        self.r_results.clear();
        self.r_matrices.clear();
        let cmd_res = self.exec_command_line(target_cmd, quiet || opt_quietly);
        let sentinel_cleared = self.e_results.remove(E_SENTINEL).is_none();
        cmd_res?;
        let include_e = sentinel_cleared
            || self.e_results != prev_e
            || !matrices_map_eq(&self.e_matrices, &prev_em);
        self.ingest_command_results(
            &target_name,
            explist_str,
            &user_tags,
            target_cmd,
            true,
            include_e,
        );
        self.set_s_results_pairs(&[("collection", target_name)]);
        Ok(())
    }

    pub(super) fn ingest_command_results(
        &mut self,
        target_name: &str,
        explist_str: &str,
        extra_tags: &[(String, String)],
        command_str: &str,
        record_autolevels: bool,
        include_e: bool,
    ) {
        let is_collect_get = command_str.trim().is_empty();
        let cmd_word = data::underlying_command_word(command_str);
        let has_e = include_e && !self.e_results.is_empty();
        let prog_class = if has_e {
            "eclass"
        } else if !self.r_results.is_empty() {
            "rclass"
        } else {
            "nclass"
        };

        // Pre-evaluate explicit `explist` items outside the COLLECTIONS borrow.
        let exp_tokens = parse_collect_explist(explist_str);
        let mut evaluated_items: Vec<(String, f64, Option<String>)> = Vec::new();
        let mut evaluated_matrices: Vec<(String, crate::matrix::StataMatrix)> = Vec::new();
        let mut explicit_result_order: Vec<String> = Vec::new();
        let mut has_est_or_class_token = false;
        let mut has_e_or_r_paren = false;
        for tok in &exp_tokens {
            match tok {
                CollectExp::Named { alias, expr } => {
                    let expr_trim = expr.trim();
                    let env = self.scalar_env();
                    if let Ok(cell) = evaluate(expr_trim, &env) {
                        match cell {
                            Cell::String(s) => {
                                evaluated_items.push((alias.clone(), f64::NAN, Some(s)));
                            }
                            other => {
                                if let Some(v) = other.as_number() {
                                    evaluated_items.push((alias.clone(), v, None));
                                }
                            }
                        }
                    } else if let Ok(mat) = self.eval_matrix_expr(expr_trim) {
                        evaluated_matrices.push((alias.clone(), mat));
                    } else if (expr_trim.starts_with('"') && expr_trim.ends_with('"'))
                        || (expr_trim.starts_with("`\"") && expr_trim.ends_with("\"'"))
                    {
                        evaluated_items.push((
                            alias.clone(),
                            f64::NAN,
                            Some(strip_stata_quotes(expr_trim)),
                        ));
                    }
                    if !explicit_result_order.iter().any(|r| r == alias) {
                        explicit_result_order.push(alias.clone());
                    }
                }
                CollectExp::EstStat(stat) => {
                    has_est_or_class_token = true;
                    let canon = if stat == "_r_t" { "_r_z" } else { stat.as_str() };
                    if !explicit_result_order.iter().any(|r| r == canon) {
                        explicit_result_order.push(canon.to_string());
                    }
                }
                CollectExp::Bare(name) => {
                    let nlow = name.trim().to_ascii_lowercase();
                    if nlow == "e()" || nlow == "r()" {
                        has_est_or_class_token = true;
                        has_e_or_r_paren = true;
                        continue;
                    }
                    let env = self.scalar_env();
                    if let Ok(cell) = evaluate(name, &env) {
                        let clean = if let Some(inner) = name
                            .strip_prefix("r(")
                            .or_else(|| name.strip_prefix("e("))
                            .and_then(|s| s.strip_suffix(')'))
                        {
                            inner.trim().to_string()
                        } else {
                            name.clone()
                        };
                        match cell {
                            Cell::String(s) => {
                                evaluated_items.push((clean.clone(), f64::NAN, Some(s)));
                            }
                            other => {
                                if let Some(v) = other.as_number() {
                                    evaluated_items.push((clean.clone(), v, None));
                                }
                            }
                        }
                        if !explicit_result_order.iter().any(|r| r == &clean) {
                            explicit_result_order.push(clean);
                        }
                        continue;
                    }
                    if !explicit_result_order.iter().any(|r| r == name) {
                        explicit_result_order.push(name.clone());
                    }
                }
            }
        }

        // For `collect get <explist>` (with explicit expressions and no `_r_*`/`e()`/`r()`),
        // only ingest the requested expressions.
        let selective_get = is_collect_get && !exp_tokens.is_empty() && !has_est_or_class_token;

        // Populate variable & value labels from active dataset for `extra_tags` (e.g. `tags(var[bpsystol] sex[1])`).
        let mut tag_dim_labels: Vec<(String, String)> = Vec::new();
        let mut tag_level_labels: Vec<(String, String, String)> = Vec::new();
        if let Some(ref ds) = self.dataset {
            for (dim, lv) in extra_tags {
                if let Ok(col) = ds.column_index(dim) {
                    let v = &ds.variables[col];
                    if !v.label.is_empty() {
                        tag_dim_labels.push((v.name.clone(), v.label.clone()));
                    }
                    if !v.value_label.is_empty() {
                        if let Ok(num) = lv.parse::<i32>() {
                            if let Some(set) =
                                ds.value_labels.iter().find(|s| s.name() == v.value_label)
                            {
                                if let Some(entry) = set.entries().iter().find(|e| e.value() == num)
                                {
                                    tag_level_labels.push((
                                        dim.clone(),
                                        lv.clone(),
                                        normalize_dashes(entry.label()),
                                    ));
                                }
                            }
                        }
                    }
                } else if dim == "var" {
                    if let Ok(col) = ds.column_index(lv) {
                        let v = &ds.variables[col];
                        if !v.label.is_empty() {
                            tag_level_labels.push((
                                dim.clone(),
                                lv.clone(),
                                normalize_dashes(&v.label),
                            ));
                        }
                    }
                }
            }
        }

        let rtab_opt = if selective_get {
            None
        } else {
            self.r_matrices.get("table").cloned().or_else(|| {
                if !include_e {
                    return None;
                }
                let b_mat = self.e_matrices.get("b")?;
                let v_mat = self.e_matrices.get("V");
                let k = b_mat.cols;
                if k == 0 {
                    return None;
                }
                let mut data = vec![f64::NAN; 6 * k];
                for j in 0..k {
                    let b = b_mat.get(0, j);
                    let se = v_mat
                        .and_then(|vm| {
                            if j < vm.rows && j < vm.cols {
                                let var = vm.get(j, j);
                                if var.is_finite() && var >= 0.0 {
                                    Some(var.sqrt())
                                } else {
                                    None
                                }
                            } else {
                                None
                            }
                        })
                        .unwrap_or(f64::NAN);
                    let z = if se.is_finite() && se > 0.0 { b / se } else { f64::NAN };
                    let level = if self.default_level > 0.0 && self.default_level < 100.0 {
                        self.default_level
                    } else {
                        95.0
                    };
                    let alpha = 1.0 - level / 100.0;
                    let df_r = self
                        .e_results
                        .get("df_r")
                        .and_then(Cell::as_number)
                        .filter(|d| d.is_finite() && *d > 0.0);
                    let p = if z.is_finite() {
                        match df_r {
                            Some(df) => crate::regression::t_two_sided_p(z.abs(), df),
                            None => 2.0 * crate::regression::normal_cdf(-z.abs()),
                        }
                    } else {
                        f64::NAN
                    };
                    let crit = match df_r {
                        Some(df) => crate::regression::t_inv_two_sided(alpha, df),
                        None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
                    };
                    let lb = if se.is_finite() { b - crit * se } else { f64::NAN };
                    let ub = if se.is_finite() { b + crit * se } else { f64::NAN };
                    data[j] = b;
                    data[k + j] = se;
                    data[2 * k + j] = z;
                    data[3 * k + j] = p;
                    data[4 * k + j] = lb;
                    data[5 * k + j] = ub;
                }
                let mut m = crate::matrix::StataMatrix::new(6, k, data);
                m.col_names = b_mat.col_names.clone();
                Some(m)
            })
        };
        let e_scalars: Vec<(String, f64)> = if selective_get || !include_e {
            Vec::new()
        } else {
            self.e_results
                .iter()
                .filter_map(|(k, v)| v.as_number().map(|n| (k.clone(), n)))
                .collect()
        };
        let e_strings: Vec<(String, String)> = if selective_get || !include_e {
            Vec::new()
        } else {
            self.e_results
                .iter()
                .filter_map(|(k, v)| match v {
                    Cell::String(s) if !s.is_empty() => Some((k.clone(), s.clone())),
                    _ => None,
                })
                .collect()
        };
        let r_scalars: Vec<(String, f64)> = if selective_get {
            Vec::new()
        } else {
            self.r_results
                .iter()
                .filter_map(|(k, v)| v.as_number().map(|n| (k.clone(), n)))
                .collect()
        };
        let inferred_bases = rtab_opt
            .as_ref()
            .map(|rtab| {
                infer_command_factor_bases(self.dataset.as_ref(), command_str, &rtab.col_names)
            })
            .unwrap_or_default();

        // Collect factor dimensions & levels present in r(table) so `collect dims` matches Stata.
        let mut factor_var_levels: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut interaction_bases: Vec<(String, usize)> = Vec::new();
        if let Some(ref rtab) = rtab_opt {
            for pname in &rtab.col_names {
                if pname.contains('#') {
                    for part in pname.split('#') {
                        if is_factor_level_token(part) {
                            if let Some((lvl, var)) = part.split_once('.') {
                                let entry = factor_var_levels.entry(var.to_string()).or_default();
                                if !entry.iter().any(|x| x == lvl) {
                                    entry.push(lvl.to_string());
                                }
                            }
                        }
                    }
                } else if is_factor_level_token(pname) {
                    if let Some((lvl, var)) = pname.split_once('.') {
                        let entry = factor_var_levels.entry(var.to_string()).or_default();
                        if !entry.iter().any(|x| x == lvl) {
                            entry.push(lvl.to_string());
                        }
                    }
                }
            }
            for (var, base_lvl) in &inferred_bases {
                let entry = factor_var_levels.entry(var.clone()).or_default();
                if !entry.iter().any(|x| x == base_lvl) {
                    entry.insert(0, base_lvl.clone());
                }
            }
            // Also include any missing dataset levels for factor variables.
            if let Some(ref ds) = self.dataset {
                for (var, levels) in factor_var_levels.iter_mut() {
                    if let Ok(col) = ds.column_index(var) {
                        let mut all_num: Vec<i64> = Vec::new();
                        for row in &ds.rows {
                            if let Some(v) = row[col].as_number() {
                                if v.is_finite() {
                                    let iv = v.round() as i64;
                                    if !all_num.contains(&iv) {
                                        all_num.push(iv);
                                    }
                                }
                            }
                        }
                        all_num.sort();
                        for iv in all_num {
                            let s = iv.to_string();
                            if !levels.iter().any(|x| x == &s) {
                                levels.push(s);
                            }
                        }
                    }
                    levels.sort_by(|a, b| match (a.parse::<f64>(), b.parse::<f64>()) {
                        (Ok(x), Ok(y)) => x.partial_cmp(&y).unwrap_or(std::cmp::Ordering::Equal),
                        _ => a.cmp(b),
                    });
                }
            }
            // Infer missing base combinations for pure factor interactions (`sex#agegrp`).
            let mut seen_interactions: std::collections::HashSet<String> = rtab
                .col_names
                .iter()
                .filter(|n| n.contains('#'))
                .cloned()
                .collect();
            let mut interaction_var_lists: Vec<(Vec<String>, usize)> = Vec::new();
            let mut seen_var_sigs: std::collections::HashSet<Vec<String>> =
                std::collections::HashSet::new();
            for (j, pname) in rtab.col_names.iter().enumerate() {
                if pname.contains('#') {
                    let parts: Vec<&str> = pname.split('#').collect();
                    if parts.iter().all(|p| is_factor_level_token(p)) {
                        let vars: Vec<String> = parts
                            .iter()
                            .filter_map(|p| p.split_once('.').map(|(_, v)| v.to_string()))
                            .collect();
                        if vars.len() == parts.len() && seen_var_sigs.insert(vars.clone()) {
                            interaction_var_lists.push((vars, j));
                        }
                    }
                }
            }
            for (vars, first_j) in interaction_var_lists {
                let mut combos: Vec<Vec<String>> = vec![Vec::new()];
                for v in &vars {
                    let Some(lvs) = factor_var_levels.get(v) else {
                        combos.clear();
                        break;
                    };
                    let mut next = Vec::new();
                    for c in &combos {
                        for lv in lvs {
                            let mut nc = c.clone();
                            nc.push(format!("{lv}.{v}"));
                            next.push(nc);
                        }
                    }
                    combos = next;
                }
                for combo in combos {
                    let iname = combo.join("#");
                    if seen_interactions.insert(iname.clone()) {
                        let is_empty = if let Some(ref ds) = self.dataset {
                            let pairs: Vec<(usize, f64)> = combo
                                .iter()
                                .filter_map(|p| {
                                    let (lv, v) = p.split_once('.')?;
                                    let col = ds.column_index(v).ok()?;
                                    let val = lv.parse::<f64>().ok()?;
                                    Some((col, val))
                                })
                                .collect();
                            if pairs.len() == combo.len() {
                                !ds.rows.iter().any(|row| {
                                    pairs.iter().all(|&(c, v)| {
                                        row[c].as_number().is_some_and(|rv| (rv - v).abs() < 1e-9)
                                    })
                                })
                            } else {
                                false
                            }
                        } else {
                            false
                        };
                        interaction_bases.push((iname, if is_empty { usize::MAX } else { first_j }));
                    }
                }
            }
        }

        {
            let st = &mut self.collections;
            let coll = st
                .collections
                .entry(target_name.to_string())
                .or_insert_with(|| Collection::new(target_name.to_string()));
            coll.cmdset_counter += 1;
            coll.is_from_collect = true;
            coll.ci_level = self.default_level;
            let cmdset_id = coll.cmdset_counter.to_string();

            let mut base_tags = BTreeMap::new();
            base_tags.insert("cmdset".to_string(), cmdset_id.clone());
            coll.ensure_dim_level("cmdset", &cmdset_id);
            if !cmd_word.is_empty() {
                base_tags.insert("cmd".to_string(), cmd_word.clone());
                coll.ensure_dim_level("cmd", &cmd_word);
            }
            base_tags.insert("program_class".to_string(), prog_class.to_string());
            coll.ensure_dim_level("program_class", prog_class);
            for (d, lv) in extra_tags {
                base_tags.insert(d.clone(), lv.clone());
                coll.ensure_dim_level(d, lv);
            }
            for (d, lbl) in &tag_dim_labels {
                coll.dim_labels.entry(d.clone()).or_insert_with(|| lbl.clone());
            }
            for (d, lv, lbl) in &tag_level_labels {
                if !coll.level_labels.contains_key(&(d.clone(), lv.clone())) {
                    coll.set_level_label(d, lv, lbl.clone());
                }
            }

            // 1. Extract all rows of r(table) if available.
            if let Some(ref rtab) = rtab_opt {
                let has_eq_prefix = rtab.col_names.iter().any(|n| n.contains(':'));
                if !has_eq_prefix {
                    coll.ensure_dim_level("coleq", "_");
                }
                coll.ensure_dim_level("colname_remainder", "_");
                coll.ensure_dim_level("rowname", "_");
                coll.ensure_dim_level("result_type", "matrix");
                coll.ensure_dim_level("result_type", "scalar");
                coll.ensure_dim_level("result_type", "function");
                for (var, levels) in &factor_var_levels {
                    if let Some(ref ds) = self.dataset {
                        if let Ok(col) = ds.column_index(var) {
                            let vl = &ds.variables[col].label;
                            if !vl.is_empty() {
                                coll.dim_labels.entry(var.clone()).or_insert_with(|| normalize_dashes(vl));
                            }
                        }
                    }
                    for lv in levels {
                        coll.ensure_dim_level(var, lv);
                    }
                }

                let row_stats = [
                    (0usize, "_r_b"),
                    (1, "_r_se"),
                    (2, "_r_z"),
                    (3, "_r_p"),
                    (4, "_r_lb"),
                    (5, "_r_ub"),
                ];
                for &(ri, stat_name) in &row_stats {
                    if ri >= rtab.rows {
                        continue;
                    }
                    coll.ensure_dim_level("result", stat_name);
                    if !coll
                        .level_labels
                        .contains_key(&("result".to_string(), stat_name.to_string()))
                    {
                        coll.set_level_label("result", stat_name, default_result_label(stat_name));
                    }
                    let mut inserted_bases: std::collections::HashSet<String> =
                        std::collections::HashSet::new();
                    let mut inserted_inter_bases = false;
                    let base_val = if stat_name == "_r_b" || stat_name == "_r_se" {
                        0.0
                    } else {
                        f64::NAN
                    };
                    for j in 0..rtab.cols {
                        let raw_pname = rtab.col_names.get(j).cloned().unwrap_or_default();
                        let (eq_opt, pname) = if let Some((eq, col)) = raw_pname.split_once(':') {
                            (Some(eq.to_string()), col.to_string())
                        } else {
                            (None, raw_pname)
                        };
                        if let Some(ref eq) = eq_opt {
                            coll.ensure_dim_level("coleq", eq);
                            if !coll.level_labels.contains_key(&("coleq".to_string(), eq.clone())) {
                                let eqlbl = factor_term_label(self.dataset.as_ref(), eq);
                                coll.set_level_label("coleq", eq, eqlbl);
                            }
                        }
                        if !inserted_inter_bases && pname.contains('#') {
                            inserted_inter_bases = true;
                            for (iname, flag) in &interaction_bases {
                                let ilbl = factor_term_label(self.dataset.as_ref(), iname);
                                coll.ensure_colname_level(iname, ilbl);
                                if *flag == usize::MAX {
                                    coll.empty_colnames.insert(iname.clone());
                                } else {
                                    coll.base_colnames
                                        .insert(iname.clone(), BaseKind::Interaction);
                                }
                                let mut itags = base_tags.clone();
                                itags.insert("colname".to_string(), iname.clone());
                                itags.insert("result".to_string(), stat_name.to_string());
                                coll.upsert_item(CollectionItem::num(
                                    itags,
                                    base_val,
                                    false,
                                    stat_name.to_string(),
                                ));
                            }
                        }
                        if !pname.contains('#') && is_factor_level_token(&pname) {
                            if let Some((_, var)) = pname.split_once('.') {
                                if let Some(base_lvl) = inferred_bases.get(var) {
                                    if inserted_bases.insert(var.to_string()) {
                                        // Use bare `<base>.<var>` (Stata 19 `collect` convention).
                                        let bpname = format!("{base_lvl}.{var}");
                                        let bplbl =
                                            factor_term_label(self.dataset.as_ref(), &bpname);
                                        coll.ensure_colname_level(&bpname, bplbl);
                                        coll.base_colnames
                                            .insert(bpname.clone(), BaseKind::Factor);
                                        let mut btags = base_tags.clone();
                                        btags.insert("colname".to_string(), bpname);
                                        btags.insert("result".to_string(), stat_name.to_string());
                                        coll.upsert_item(CollectionItem::num(
                                            btags,
                                            base_val,
                                            false,
                                            stat_name.to_string(),
                                        ));
                                    }
                                }
                            }
                        }
                        let val_j = rtab.get(ri, j);
                        let is_omit = pname.starts_with("o.")
                            || (!pname.contains('#')
                                && !is_factor_level_token(&pname)
                                && pname != "_cons"
                                && rtab.get(0, j) == 0.0
                                && rtab.rows > 1
                                && (rtab.get(1, j) == 0.0 || !rtab.get(1, j).is_finite()));
                        let clean_pname = pname
                            .strip_prefix("o.")
                            .unwrap_or(&pname)
                            .to_string();
                        if is_omit {
                            coll.omit_colnames.insert(clean_pname.clone());
                        }
                        if clean_pname.contains('#')
                            && rtab.get(0, j) == 0.0
                            && (rtab.rows <= 1
                                || rtab.get(1, j) == 0.0
                                || !rtab.get(1, j).is_finite())
                        {
                            let parts: Vec<&str> = clean_pname.split('#').collect();
                            if parts.iter().all(|p| is_factor_level_token(p)) {
                                if let Some(ref ds) = self.dataset {
                                    let pairs: Vec<(usize, f64)> = parts
                                        .iter()
                                        .filter_map(|p| {
                                            let (lv, v) = p.split_once('.')?;
                                            let col = ds.column_index(v).ok()?;
                                            let val = lv.trim_end_matches(['b', 'o', 'n']).parse::<f64>().ok()?;
                                            Some((col, val))
                                        })
                                        .collect();
                                    if pairs.len() == parts.len()
                                        && !ds.rows.iter().any(|row| {
                                            pairs.iter().all(|&(c, v)| {
                                                row[c].as_number().is_some_and(|rv| (rv - v).abs() < 1e-9)
                                            })
                                        })
                                    {
                                        coll.empty_colnames.insert(clean_pname.clone());
                                    }
                                }
                            }
                        }
                        let plbl = factor_term_label(self.dataset.as_ref(), &clean_pname);
                        coll.ensure_colname_level(&clean_pname, plbl);
                        let mut tags = base_tags.clone();
                        if let Some(ref eq) = eq_opt {
                            tags.insert("coleq".to_string(), eq.clone());
                        }
                        tags.insert("colname".to_string(), clean_pname);
                        tags.insert("result".to_string(), stat_name.to_string());
                    coll.upsert_item(CollectionItem::num(
                        tags,
                        val_j,
                        false,
                        stat_name.to_string(),
                    ));
                    }
                }
                if rtab.rows >= 6 {
                    coll.ensure_dim_level("result", "_r_ci");
                    if !coll
                        .level_labels
                        .contains_key(&("result".to_string(), "_r_ci".to_string()))
                    {
                        coll.set_level_label("result", "_r_ci", default_result_label("_r_ci"));
                    }
                }
            }

            // 2. Extract e() scalars.
            let mut e_sorted = e_scalars;
            e_sorted.sort_by(|a, b| a.0.cmp(&b.0));
            for (k, val) in e_sorted {
                coll.ensure_dim_level("result", &k);
                if !coll
                    .level_labels
                    .contains_key(&("result".to_string(), k.clone()))
                {
                    coll.set_level_label("result", &k, default_result_label(&k));
                }
                let mut tags = base_tags.clone();
                tags.insert("result".to_string(), k.clone());
                tags.insert("program_class".to_string(), "eclass".to_string());
                coll.upsert_item(CollectionItem::num(tags, val, false, k));
            }

            // 3. Extract r() scalars.
            let mut r_sorted = r_scalars;
            r_sorted.sort_by(|a, b| a.0.cmp(&b.0));
            for (k, val) in r_sorted {
                coll.ensure_dim_level("result", &k);
                let cmd_lbl = match (cmd_word.as_str(), k.as_str()) {
                    ("summarize", "sd") => Some("Std. dev."),
                    ("summarize", "min") => Some("Minimum"),
                    ("summarize", "max") => Some("Maximum"),
                    ("ranksum", "p") => Some("Two-sided p-value from normal approximation"),
                    ("ttest", "p") => Some("Two-sided p-value"),
                    _ => None,
                };
                if !coll
                    .level_labels
                    .contains_key(&("result".to_string(), k.clone()))
                {
                    coll.set_level_label(
                        "result",
                        &k,
                        cmd_lbl
                            .map(str::to_string)
                            .unwrap_or_else(|| default_result_label(&k)),
                    );
                }
                let mut tags = base_tags.clone();
                tags.insert("result".to_string(), k.clone());
                tags.insert("program_class".to_string(), "rclass".to_string());
                coll.upsert_item(CollectionItem::num(tags, val, false, k));
            }

            // 3b. Extract string e() results (e.g. `e(cmdline)`).
            for (k, s) in e_strings {
                coll.ensure_dim_level("result", &k);
                if !coll
                    .level_labels
                    .contains_key(&("result".to_string(), k.clone()))
                {
                    coll.set_level_label("result", &k, default_result_label(&k));
                }
                let mut tags = base_tags.clone();
                tags.insert("result".to_string(), k.clone());
                tags.insert("program_class".to_string(), "eclass".to_string());
                coll.upsert_item(CollectionItem {
                    tags,
                    value: f64::NAN,
                    str_value: Some(s),
                    is_zero_count: false,
                    result_kind: k,
                });
            }

            // 3c. Extract ANOVA `term` table rows (`Model`, terms, `Residual`, `Total`).
            if include_e && cmd_word == "anova" {
                let mss = self.e_results.get("mss").and_then(Cell::as_number);
                let df_m = self.e_results.get("df_m").and_then(Cell::as_number);
                let rss = self.e_results.get("rss").and_then(Cell::as_number);
                let df_r = self.e_results.get("df_r").and_then(Cell::as_number);
                let f_m = self.e_results.get("F").and_then(Cell::as_number);
                let mut emit_anova = |term: &str, ss: f64, df: f64, ms: f64, fv: Option<f64>, pv: Option<f64>| {
                    coll.ensure_dim_level("term", term);
                    for (rk, rv) in [("SS", ss), ("df", df), ("MS", ms)] {
                        coll.ensure_dim_level("result", rk);
                        let mut tags = base_tags.clone();
                        tags.insert("term".to_string(), term.to_string());
                        tags.insert("result".to_string(), rk.to_string());
                        coll.upsert_item(CollectionItem::num(tags, rv, false, rk.to_string()));
                    }
                    if let Some(fval) = fv {
                        coll.ensure_dim_level("result", "F");
                        let mut tags = base_tags.clone();
                        tags.insert("term".to_string(), term.to_string());
                        tags.insert("result".to_string(), "F".to_string());
                        coll.upsert_item(CollectionItem::num(tags, fval, false, "F".to_string()));
                    }
                    if let Some(pval) = pv {
                        coll.ensure_dim_level("result", "p");
                        let mut tags = base_tags.clone();
                        tags.insert("term".to_string(), term.to_string());
                        tags.insert("result".to_string(), "p".to_string());
                        coll.upsert_item(CollectionItem::num(tags, pval, false, "p".to_string()));
                    }
                };
                if let (Some(mss_v), Some(dfm_v), Some(rss_v), Some(dfr_v)) = (mss, df_m, rss, df_r) {
                    let ms_m = if dfm_v > 0.0 { mss_v / dfm_v } else { f64::NAN };
                    let p_m = f_m.map(|fv| crate::regression::f_sf(fv, dfm_v, dfr_v));
                    emit_anova("Model", mss_v, dfm_v, ms_m, f_m, p_m);
                    for k in 1..=32 {
                        let vkey = format!("var_{k}");
                        let Some(Cell::String(vname)) = self.e_results.get(&vkey) else {
                            break;
                        };
                        let ss_k = self.e_results.get(&format!("ss_{k}")).and_then(Cell::as_number).unwrap_or(f64::NAN);
                        let df_k = self.e_results.get(&format!("df_{k}")).and_then(Cell::as_number).unwrap_or(f64::NAN);
                        let f_k = self.e_results.get(&format!("F_{k}")).and_then(Cell::as_number);
                        let ms_k = if df_k > 0.0 { ss_k / df_k } else { f64::NAN };
                        let p_k = f_k.map(|fv| crate::regression::f_sf(fv, df_k, dfr_v));
                        emit_anova(vname, ss_k, df_k, ms_k, f_k, p_k);
                    }
                    let ms_r = if dfr_v > 0.0 { rss_v / dfr_v } else { f64::NAN };
                    emit_anova("Residual", rss_v, dfr_v, ms_r, None, None);
                    let tss = mss_v + rss_v;
                    let dft = dfm_v + dfr_v;
                    let mst = if dft > 0.0 { tss / dft } else { f64::NAN };
                    emit_anova("Total", tss, dft, mst, None, None);
                }
            }

            // 3d. Insert matrix expressions from `collect get alias=mat_expr`.
            for (alias, mat) in evaluated_matrices {
                coll.ensure_dim_level("result", &alias);
                if !coll
                    .level_labels
                    .contains_key(&("result".to_string(), alias.clone()))
                {
                    coll.set_level_label("result", &alias, default_result_label(&alias));
                }
                for i in 0..mat.rows {
                    let r_full = mat
                        .row_names
                        .get(i)
                        .cloned()
                        .unwrap_or_else(|| format!("r{}", i + 1));
                    let (req, rnm) = if let Some((eq, nm)) = r_full.split_once(':') {
                        (eq.to_string(), nm.to_string())
                    } else {
                        ("_".to_string(), r_full)
                    };
                    coll.ensure_dim_level("roweq", &req);
                    coll.ensure_dim_level("rowname", &rnm);
                    if let Some(ref ds) = self.dataset {
                        if let Ok(c) = ds.column_index(&rnm) {
                            let lbl = &ds.variables[c].label;
                            if !lbl.is_empty() {
                                coll.set_level_label("rowname", &rnm, normalize_dashes(lbl));
                            }
                        }
                        if let Ok(c) = ds.column_index(&req) {
                            let lbl = &ds.variables[c].label;
                            if !lbl.is_empty() {
                                coll.set_level_label("roweq", &req, normalize_dashes(lbl));
                            }
                        }
                    }
                    for j in 0..mat.cols {
                        let c_full = mat
                            .col_names
                            .get(j)
                            .cloned()
                            .unwrap_or_else(|| format!("c{}", j + 1));
                        let (ceq, cnm) = if let Some((eq, nm)) = c_full.split_once(':') {
                            (eq.to_string(), nm.to_string())
                        } else {
                            ("_".to_string(), c_full)
                        };
                        coll.ensure_dim_level("coleq", &ceq);
                        coll.ensure_dim_level("colname", &cnm);
                        let mut tags = base_tags.clone();
                        tags.insert("roweq".to_string(), req.clone());
                        tags.insert("rowname".to_string(), rnm.clone());
                        tags.insert("coleq".to_string(), ceq);
                        tags.insert("colname".to_string(), cnm);
                        tags.insert("result".to_string(), alias.clone());
                        coll.upsert_item(CollectionItem::num(
                            tags,
                            mat.get(i, j),
                            false,
                            alias.clone(),
                        ));
                    }
                }
            }

            // 4. Insert explicitly named alias=expr (numeric or string) results.
            for (alias, val, str_val) in evaluated_items {
                coll.ensure_dim_level("result", &alias);
                if !coll
                    .level_labels
                    .contains_key(&("result".to_string(), alias.clone()))
                {
                    coll.set_level_label("result", &alias, default_result_label(&alias));
                }
                let mut tags = base_tags.clone();
                tags.insert("result".to_string(), alias.clone());
                coll.upsert_item(CollectionItem {
                    tags,
                    value: val,
                    str_value: str_val,
                    is_zero_count: false,
                    result_kind: alias,
                });
            }

            // 5. Update autolevels for result when an explicit explist was provided.
            if record_autolevels
                && !has_e_or_r_paren
                && !explicit_result_order.is_empty()
                && !(is_collect_get && !has_est_or_class_token)
            {
                let entry = coll
                    .autolevels
                    .entry("result".to_string())
                    .or_default();
                for r in explicit_result_order {
                    if !entry.iter().any(|x| x == &r) {
                        entry.push(r);
                    }
                }
            }
        };
    }

    /// Stata 19 `[TABLES] collect` suite (`label`, `style`, `layout`, `preview`, etc.).
    pub(super) fn exec_collect(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            return self.exec_collect("dir", quiet);
        }
        if let Some(after_colon) = trimmed.strip_prefix(':') {
            return self.exec_collect_prefix("", after_colon, quiet);
        }
        let (subcmd_raw, after_sub) = split_subcmd(trimmed);
        let subcmd = subcmd_raw.to_ascii_lowercase();
        let is_known_subcmd = matches!(
            subcmd.as_str(),
            "preview"
                | "layout"
                | "label"
                | "style"
                | "clear"
                | "set"
                | "drop"
                | "dir"
                | "dims"
                | "export"
                | "create"
                | "copy"
                | "rename"
                | "keep"
                | "levelsof"
                | "get"
                | "unget"
                | "fromframe"
                | "addtags"
                | "combine"
                | "composite"
                | "notes"
                | "title"
                | "recode"
                | "remap"
                | "stars"
                | "save"
                | "use"
                | "query"
        );
        if !is_known_subcmd {
            if let Some(colon_pos) = find_top_level_char(trimmed, ':') {
                return self.exec_collect_prefix(
                    &trimmed[..colon_pos],
                    &trimmed[colon_pos + 1..],
                    quiet,
                );
            }
        }

        match subcmd.as_str() {
            "create" => {
                let (main, opts) = split_comma(after_sub);
                let name = strip_quotes(split_word(main.trim()).0).trim().to_string();
                if name.is_empty() {
                    return Err(rc_err(198, "collect create requires a collection name"));
                }
                let replace = split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                {
                    let st = &mut self.collections;
                    if st.collections.contains_key(&name) && !replace {
                        return Err(rc_err(110, format!("collection {name} already defined")));
                    }
                    st.collections
                        .insert(name.clone(), Collection::new(name.clone()));
                    st.current = name.clone();
                    Ok::<(), String>(())
                }?;
                self.set_s_results_pairs(&[
                    ("collection", name.clone()),
                    ("current", name),
                ]);
                Ok(())
            }
            "copy" => {
                let (main, opts) = split_comma(after_sub);
                let toks = split_quoted_tokens(main);
                if toks.len() < 2 {
                    return Err(rc_err(198, "collect copy requires old and new collection names"));
                }
                let old_name = strip_quotes(&toks[0]).trim().to_string();
                let new_name = strip_quotes(&toks[1]).trim().to_string();
                let replace = split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                {
                    let st = &mut self.collections;
                    let Some(orig) = st.collections.get(&old_name).cloned() else {
                        return Err(rc_err(111, format!("collection {old_name} not found")));
                    };
                    if st.collections.contains_key(&new_name) && !replace {
                        return Err(rc_err(110, format!("collection {new_name} already defined")));
                    }
                    let mut cloned = orig;
                    cloned.name = new_name.clone();
                    st.collections.insert(new_name.clone(), cloned);
                    st.current = new_name.clone();
                    Ok::<(), String>(())
                }?;
                self.set_s_results_pairs(&[
                    ("collection", new_name.clone()),
                    ("current", new_name),
                ]);
                Ok(())
            }
            "rename" => {
                let (main, opts) = split_comma(after_sub);
                let toks = split_quoted_tokens(main);
                if toks.len() < 2 {
                    return Err(rc_err(
                        198,
                        "collect rename requires old and new collection names",
                    ));
                }
                let old_name = strip_quotes(&toks[0]).trim().to_string();
                let new_name = strip_quotes(&toks[1]).trim().to_string();
                let replace = split_option_tokens(opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                {
                    let st = &mut self.collections;
                    if !st.collections.contains_key(&old_name) {
                        return Err(rc_err(111, format!("collection {old_name} not found")));
                    }
                    if old_name != new_name && st.collections.contains_key(&new_name) && !replace {
                        return Err(rc_err(110, format!("collection {new_name} already defined")));
                    }
                    if let Some(mut coll) = st.collections.remove(&old_name) {
                        coll.name = new_name.clone();
                        st.collections.insert(new_name.clone(), coll);
                    }
                    if st.current == old_name {
                        st.current = new_name.clone();
                    }
                    Ok::<(), String>(())
                }?;
                self.set_s_results_pairs(&[
                    ("collection", new_name.clone()),
                    ("current", new_name),
                ]);
                Ok(())
            }
            "preview" => {
                let (_, opts) = split_comma(after_sub);
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                let (coll_name, rows_s, cols_s, tabs_s, rendered, k_tables) = {
                    let st = &self.collections;
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    st.collections.get(target).map(|c| {
                        let (txt, kt) = if c.layout_rows.is_empty() && c.layout_cols.is_empty() {
                            let mut tmp = c.clone();
                            if tmp.dim_order.contains_key("colname") {
                                tmp.raw_rowspec = "colname".to_string();
                                tmp.layout_rows = parse_collect_layout_spec("colname");
                            }
                            tmp.raw_colspec = "result".to_string();
                            tmp.layout_cols = parse_collect_layout_spec("result");
                            render_collection_with_count(&tmp, false, false)
                        } else {
                            render_collection_with_count(c, false, false)
                        };
                        (
                            c.name.clone(),
                            c.raw_rowspec.clone(),
                            c.raw_colspec.clone(),
                            c.raw_tabspec.clone(),
                            txt,
                            kt,
                        )
                    })
                }.ok_or_else(|| rc_err(111, "collection not found"))?;
                if !quiet {
                    println!("{rendered}");
                }
                self.set_s_results_pairs(&[
                    ("collection", coll_name),
                    ("rows", rows_s),
                    ("columns", cols_s),
                    ("tables", tabs_s),
                    ("k_tables", k_tables.to_string()),
                ]);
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
                let (coll_name, rows_s, cols_s, tabs_s, rendered, k_tables) = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    if !slots.is_empty() {
                        coll.extra_table_rows.clear();
                    }
                    if let Some(r) = slots.first() {
                        coll.raw_rowspec = r.clone();
                        coll.layout_rows = parse_collect_layout_spec(r);
                    }
                    if let Some(c) = slots.get(1) {
                        coll.raw_colspec = c.clone();
                        coll.layout_cols = parse_collect_layout_spec(c);
                    } else if slots.len() == 1 {
                        coll.raw_colspec.clear();
                        coll.layout_cols.clear();
                    }
                    if let Some(t) = slots.get(2) {
                        coll.raw_tabspec = t.clone();
                        coll.layout_tabs = parse_collect_layout_spec(t);
                    } else if !slots.is_empty() && slots.len() <= 2 {
                        coll.raw_tabspec.clear();
                        coll.layout_tabs.clear();
                    }
                    let (txt, kt) = render_collection_with_count(coll, true, true);
                    Ok::<_, String>((
                        coll.name.clone(),
                        coll.raw_rowspec.clone(),
                        coll.raw_colspec.clone(),
                        coll.raw_tabspec.clone(),
                        txt,
                        kt,
                    ))
                }?;
                if !quiet {
                    println!("{rendered}");
                }
                self.set_s_results_pairs(&[
                    ("collection", coll_name),
                    ("rows", rows_s),
                    ("columns", cols_s),
                    ("tables", tabs_s),
                    ("k_tables", k_tables.to_string()),
                ]);
                Ok(())
            }
            "label" => {
                let (kind_raw, after_kind) = split_subcmd(after_sub.trim());
                let kind = kind_raw.to_ascii_lowercase();
                let (main, opts) = split_comma(after_kind);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override = None;
                let mut show_all = false;
                let mut replace = false;
                for opt in &opt_tokens {
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if opt.eq_ignore_ascii_case("all") {
                        show_all = true;
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    }
                }
                if kind == "save" {
                    let mut fname = strip_quotes(main.trim()).trim().to_string();
                    if fname.is_empty() {
                        return Err(rc_err(198, "collect label save requires a filename"));
                    }
                    if !fname.to_ascii_lowercase().ends_with(".stjson") {
                        fname.push_str(".stjson");
                    }
                    let (cname, json_text) = {
                        let st = &self.collections;
                        let target = name_override.as_deref().unwrap_or(&st.current);
                        let Some(coll) = st.collections.get(target) else {
                            return Err(rc_err(111, format!("collection {target} not found")));
                        };
                        Ok::<_, String>((coll.name.clone(), serialize_collection_json(coll)))
                    }?;
                    let path = self.resolve_path(&fname)?;
                    if path.exists() && !replace {
                        return Err(rc_err(602, format!("file {fname} already exists")));
                    }
                    write_stjson_atomic(&path, &fname, &json_text)?;
                    if !quiet {
                        println!("(labels from {cname} saved to file {fname})");
                    }
                    self.set_s_results_pairs(&[("collection", cname), ("filename", fname)]);
                    return Ok(());
                }
                if kind == "use" {
                    let mut fname = strip_quotes(main.trim()).trim().to_string();
                    if fname.is_empty() {
                        return Err(rc_err(198, "collect label use requires a filename"));
                    }
                    if !fname.to_ascii_lowercase().ends_with(".stjson") {
                        fname.push_str(".stjson");
                    }
                    let path = self.resolve_path(&fname)?;
                    let content = std::fs::read_to_string(&path)
                        .map_err(|e| rc_err(601, format!("file {fname} not found: {e}")))?;
                    let loaded = deserialize_collection_json(&content)?;
                    let cname = {
                        let st = &mut self.collections;
                        let target = name_override.unwrap_or_else(|| st.current.clone());
                        let Some(coll) = st.collections.get_mut(&target) else {
                            return Err(rc_err(111, format!("collection {target} not found")));
                        };
                        for (k, v) in loaded.dim_labels {
                            coll.dim_labels.insert(k, v);
                        }
                        for (k, v) in loaded.level_labels {
                            coll.level_labels.insert(k, v);
                        }
                        Ok::<_, String>(coll.name.clone())
                    }?;
                    self.set_s_results_pairs(&[("collection", cname), ("filename", fname)]);
                    return Ok(());
                }
                let mut extra_s: Vec<(&str, String)> = Vec::new();
                let (coll_name, label_out) = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let cname = coll.name.clone();
                    let out = match kind.as_str() {
                        "levels" | "values" => {
                            let toks = split_quoted_tokens(main);
                            if toks.len() >= 3 {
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
                            }
                            None
                        }
                        "dim" | "dimension" => {
                            let toks = split_quoted_tokens(main);
                            if toks.len() >= 2 {
                                let dim = strip_quotes(&toks[0]).to_string();
                                let lbl = strip_quotes(&toks[1]).to_string();
                                coll.dim_labels.insert(dim, lbl);
                            }
                            None
                        }
                        "drop" => {
                            let dim = strip_quotes(split_word(main.trim()).0).to_string();
                            if !dim.is_empty() {
                                coll.dim_labels.remove(&dim);
                                coll.level_labels.retain(|(d, _), _| d != &dim);
                            }
                            None
                        }
                        "list" => {
                            let dim = strip_quotes(split_word(main.trim()).0).to_string();
                            let mut out = String::new();
                            out.push_str(&format!("  Collection: {}\n", coll.name));
                            out.push_str(&format!("   Dimension: {dim}\n"));
                            let dlbl = coll.get_dim_label(&dim);
                            if !dlbl.is_empty() {
                                out.push_str(&format!("       Label: {dlbl}\n"));
                            }
                            extra_s.push(("dimname", dim.clone()));
                            extra_s.push(("label", dlbl));
                            if let Some(levels) = coll.dim_order.get(&dim) {
                                out.push_str("Level labels:\n");
                                for lv in levels {
                                    let lbl = coll
                                        .level_labels
                                        .get(&(dim.clone(), lv.clone()))
                                        .cloned()
                                        .unwrap_or_else(|| {
                                            if show_all && dim == "result" {
                                                default_result_label(lv)
                                            } else {
                                                String::new()
                                            }
                                        });
                                    out.push_str(&format!("{lv:>12}  {lbl}\n"));
                                }
                            }
                            Some(out.trim_end_matches('\n').to_string())
                        }
                        _ => {
                            return Err(rc_err(
                                198,
                                format!("unknown collect label subcommand '{kind}'"),
                            ));
                        }
                    };
                    Ok::<_, String>((cname, out))
                }?;
                if !quiet {
                    if let Some(text) = label_out {
                        println!("{text}");
                    }
                }
                extra_s.insert(0, ("collection", coll_name));
                self.set_s_results_pairs(&extra_s);
                Ok(())
            }
            "style" => {
                let (kind_raw, after_kind) = split_subcmd(after_sub.trim());
                let kind = kind_raw.to_ascii_lowercase();
                let (main, opts) = split_comma(after_kind);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override = None;
                let mut replace = false;
                let mut layout_opt = false;
                for opt in &opt_tokens {
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if opt.eq_ignore_ascii_case("layout") {
                        layout_opt = true;
                    }
                }
                if kind == "save" {
                    let mut fname = strip_quotes(main.trim()).trim().to_string();
                    if fname.is_empty() {
                        return Err(rc_err(198, "collect style save requires a filename"));
                    }
                    if !fname.to_ascii_lowercase().ends_with(".stjson") {
                        fname.push_str(".stjson");
                    }
                    let (cname, json_text) = {
                        let st = &self.collections;
                        let target = name_override.as_deref().unwrap_or(&st.current);
                        let Some(coll) = st.collections.get(target) else {
                            return Err(rc_err(111, format!("collection {target} not found")));
                        };
                        Ok::<_, String>((coll.name.clone(), serialize_collection_json(coll)))
                    }?;
                    let path = self.resolve_path(&fname)?;
                    if path.exists() && !replace {
                        return Err(rc_err(602, format!("file {fname} already exists")));
                    }
                    write_stjson_atomic(&path, &fname, &json_text)?;
                    if !quiet {
                        println!("(style from {cname} saved to file {fname})");
                    }
                    self.set_s_results_pairs(&[("collection", cname), ("filename", fname)]);
                    return Ok(());
                }
                if kind == "use" {
                    let raw_style = strip_quotes(main.trim()).trim().to_string();
                    if raw_style.is_empty() {
                        return Err(rc_err(198, "collect style use requires a style name"));
                    }
                    let target_name = self.ensure_target_collection(name_override.as_deref(), false);
                    let low_style = raw_style.to_ascii_lowercase();
                    if low_style == "anova" {
                        let anova_header = {
                            let st = &mut self.collections;
                            if let Some(coll) = st.collections.get_mut(&target_name) {
                                coll.style_name = Some("anova".to_string());
                                coll.raw_rowspec = "term".to_string();
                                coll.raw_colspec = "result[SS df MS F p]".to_string();
                                coll.raw_tabspec = "cmdset".to_string();
                                coll.layout_rows = parse_collect_layout_spec("term");
                                coll.layout_cols = parse_collect_layout_spec("result[SS df MS F p]");
                                coll.layout_tabs = parse_collect_layout_spec("cmdset");
                                coll.set_level_label("result", "F", "F statistic".to_string());
                                coll.set_level_label("result", "p", "Prob>F".to_string());
                                for k in ["SS", "MS", "F"] {
                                    coll.dim_level_nformat.insert(("result".to_string(), k.to_string()), "%9.2f".to_string());
                                }
                                coll.dim_level_nformat.insert(("result".to_string(), "df".to_string()), "%9.0fc".to_string());
                                coll.dim_level_nformat.insert(("result".to_string(), "p".to_string()), "%6.4f".to_string());
                                coll.dim_level_minimum.insert(("result".to_string(), "p".to_string()), 0.0001);
                                if replace || layout_opt {
                                    Some(format!(
                                        "Collection: {}\n      Rows: {}\n   Columns: {}\n    Tables: {}",
                                        coll.name, coll.raw_rowspec, coll.raw_colspec, coll.raw_tabspec
                                    ))
                                } else {
                                    None
                                }
                            } else {
                                None
                            }
                        };
                        if !quiet {
                            if let Some(hdr) = anova_header {
                                println!("{hdr}");
                            }
                        }
                        self.set_s_results_pairs(&[
                            ("collection", target_name),
                            ("filename", "anova.stjson".to_string()),
                        ]);
                        return Ok(());
                    }
                    let mut fname = raw_style.clone();
                    if !fname.to_ascii_lowercase().ends_with(".stjson") {
                        fname.push_str(".stjson");
                    }
                    let maybe_path = self.resolve_path(&fname).ok().filter(|p| p.is_file());
                    if let Some(path) = maybe_path {
                        let content = std::fs::read_to_string(&path)
                            .map_err(|e| rc_err(601, format!("file {fname} not found: {e}")))?;
                        let loaded = deserialize_collection_json(&content)?;
                        {
                            let st = &mut self.collections;
                            if let Some(coll) = st.collections.get_mut(&target_name) {
                                apply_loaded_style(coll, &loaded, layout_opt || replace, replace);
                            }
                        };
                    } else {
                        {
                            let st = &mut self.collections;
                            if let Some(coll) = st.collections.get_mut(&target_name) {
                                coll.style_name = Some(raw_style.clone());
                            }
                        };
                    }
                    self.set_s_results_pairs(&[("collection", target_name), ("filename", fname)]);
                    return Ok(());
                }
                let mut style_s_pairs: Vec<(&str, String)> = Vec::new();
                let cname = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let cname = coll.name.clone();
                    match kind.as_str() {
                        "header" => {
                            let dims_raw = split_spec_tokens(main);
                            let mut level_mode = None;
                            let mut show_title = None;
                            let mut title_mode_str = None;
                            let mut fvlevels_hide = false;
                            for opt in &opt_tokens {
                                if let Some(inner) = parse_paren_option(opt, &["level"]) {
                                    level_mode = Some(match inner.trim().to_ascii_lowercase().as_str() {
                                        "label" => LevelDisplayMode::Label,
                                        "value" => LevelDisplayMode::Value,
                                        "hide" => LevelDisplayMode::Hide,
                                        _ => LevelDisplayMode::Default,
                                    });
                                } else if let Some(inner) = parse_paren_option(opt, &["title"]) {
                                    let tlow = inner.trim().to_ascii_lowercase();
                                    show_title = Some(tlow != "hide");
                                    title_mode_str = Some(tlow);
                                } else if let Some(inner) = parse_paren_option(opt, &["fvlevels"]) {
                                    if inner.trim().eq_ignore_ascii_case("hide") {
                                        fvlevels_hide = true;
                                    }
                                }
                            }
                            if fvlevels_hide {
                                coll.fvlevels_hide = true;
                            }
                            if dims_raw.is_empty() {
                                let all_dims: Vec<String> = coll.dim_order.keys().cloned().collect();
                                for d in all_dims {
                                    let hs = coll.header_styles.entry(d.clone()).or_default();
                                    if let Some(lm) = level_mode {
                                        hs.level_mode = lm;
                                    }
                                    if let Some(st_flag) = show_title {
                                        hs.show_title = Some(st_flag);
                                    }
                                    if let Some(ref tm) = title_mode_str {
                                        coll.header_title_mode.insert(d, tm.clone());
                                    }
                                }
                            } else {
                                for d in dims_raw {
                                    if let Some(b) = d.find('[') {
                                        let dname = d[..b].trim().to_string();
                                        let lvs = d[b + 1..].trim_end_matches(']');
                                        if level_mode == Some(LevelDisplayMode::Hide) {
                                            for lv in lvs.split_whitespace() {
                                                coll.dim_level_header_hide
                                                    .insert((dname.clone(), lv.to_string()));
                                                coll.dim_level_header_show
                                                    .remove(&(dname.clone(), lv.to_string()));
                                            }
                                        } else if matches!(
                                            level_mode,
                                            Some(LevelDisplayMode::Label | LevelDisplayMode::Value)
                                        ) {
                                            for lv in lvs.split_whitespace() {
                                                coll.dim_level_header_hide
                                                    .remove(&(dname.clone(), lv.to_string()));
                                                coll.dim_level_header_show
                                                    .insert((dname.clone(), lv.to_string()));
                                            }
                                        }
                                    } else {
                                        let hs = coll.header_styles.entry(d.clone()).or_default();
                                        if let Some(lm) = level_mode {
                                            hs.level_mode = lm;
                                        }
                                        if let Some(st_flag) = show_title {
                                            hs.show_title = Some(st_flag);
                                        }
                                        if let Some(ref tm) = title_mode_str {
                                            coll.header_title_mode.insert(d, tm.clone());
                                        }
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "cell" => {
                            let mut nfmt = None;
                            let mut sfmt = None;
                            let mut cidelim = None;
                            let mut minimum = None;
                            let mut maximum: Option<(f64, String)> = None;
                            let mut halign = None;
                            for opt in &opt_tokens {
                                if let Some(inner) = parse_paren_option(opt, &["nformat"]) {
                                    let f = strip_quotes(inner.trim()).to_string();
                                    if !f.is_empty() {
                                        validate_stata_nformat(&f)?;
                                        nfmt = Some(f);
                                    }
                                } else if let Some(inner) = parse_paren_option(opt, &["sformat"]) {
                                    let f = strip_quotes(inner.trim()).to_string();
                                    if !f.is_empty() {
                                        sfmt = Some(f);
                                    }
                                } else if let Some(inner) = parse_paren_option(opt, &["cidelimiter"]) {
                                    cidelim = Some(strip_quotes(&inner).to_string());
                                } else if let Some(inner) = parse_paren_option(opt, &["minimum"]) {
                                    if let Ok(m) = inner.trim().parse::<f64>() {
                                        minimum = Some(m);
                                    }
                                } else if let Some(inner) = parse_paren_option_balanced(opt, &["maximum"]) {
                                    let (m_str, m_opts) = split_comma(inner);
                                    if let Ok(mv) = m_str.trim().parse::<f64>() {
                                        let mut mlbl = format!(">{mv}");
                                        for mo in split_option_tokens(m_opts) {
                                            if let Some(lv) = parse_paren_option(&mo, &["label"]) {
                                                mlbl = strip_quotes(&lv).to_string();
                                            }
                                        }
                                        maximum = Some((mv, mlbl));
                                    }
                                } else if let Some(inner) = parse_paren_option(opt, &["halign"]) {
                                    let h = strip_quotes(inner.trim()).to_ascii_lowercase();
                                    if !h.is_empty() {
                                        halign = Some(h);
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
                                if let Some(d) = cidelim {
                                    coll.global_cidelimiter = Some(d);
                                }
                                if let Some(m) = minimum {
                                    coll.global_minimum = Some(m);
                                }
                            } else {
                                for term in tags {
                                    if term.factors.len() > 1 {
                                        let rfactors: Vec<(String, Vec<String>)> = term
                                            .factors
                                            .into_iter()
                                            .map(|f| (f.dim, f.levels.unwrap_or_default()))
                                            .collect();
                                        if nfmt.is_some() {
                                            coll.has_collect_cell_style = true;
                                        }
                                        coll.cell_rules.push(CellStyleRule {
                                            factors: rfactors,
                                            nformat: nfmt.clone(),
                                            sformat: sfmt.clone(),
                                            cidelimiter: cidelim.clone(),
                                            minimum,
                                            maximum: maximum.clone(),
                                        });
                                        continue;
                                    }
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
                                                        .insert((factor.dim.clone(), lv.clone()), f.clone());
                                                }
                                                if let Some(ref d) = cidelim {
                                                    coll.dim_level_cidelimiter
                                                        .insert((factor.dim.clone(), lv.clone()), d.clone());
                                                }
                                                if let Some(m) = minimum {
                                                    coll.dim_level_minimum
                                                        .insert((factor.dim.clone(), lv.clone()), m);
                                                }
                                                if let Some(ref mx) = maximum {
                                                    coll.cell_rules.push(CellStyleRule {
                                                        factors: vec![(factor.dim.clone(), vec![lv.clone()])],
                                                        nformat: nfmt.clone(),
                                                        sformat: sfmt.clone(),
                                                        cidelimiter: cidelim.clone(),
                                                        minimum,
                                                        maximum: Some(mx.clone()),
                                                    });
                                                }
                                                if let Some(ref h) = halign {
                                                    coll.dim_level_halign
                                                        .insert((factor.dim.clone(), lv), h.clone());
                                                }
                                            }
                                        } else if factor.dim != "border_block" && factor.dim != "cell_type" {
                                            if let Some(ref f) = nfmt {
                                                coll.global_nformat = Some(f.clone());
                                                coll.has_collect_cell_style = true;
                                            }
                                            if let Some(ref f) = sfmt {
                                                coll.global_sformat = Some(f.clone());
                                            }
                                            if let Some(ref d) = cidelim {
                                                coll.global_cidelimiter = Some(d.clone());
                                            }
                                            if let Some(m) = minimum {
                                                coll.global_minimum = Some(m);
                                            }
                                        }
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "row" => {
                            let mode = main.trim().to_ascii_lowercase();
                            let has_opts = opt_tokens.iter().any(|o| {
                                let ol = o.to_ascii_lowercase();
                                ol == "nobinder"
                                    || ol == "spacer"
                                    || parse_paren_option(o, &["delimiter", "binder"]).is_some()
                            });
                            if mode == "stack" {
                                coll.row_stack = true;
                                coll.row_split = false;
                                coll.row_titles_stack = false;
                                if !has_opts && coll.row_binder.is_none() && !coll.row_nobinder {
                                    coll.row_binder = Some("=".to_string());
                                }
                            } else if mode == "split" {
                                coll.row_stack = false;
                                coll.row_split = true;
                                coll.row_nobinder = false;
                                coll.row_binder = None;
                            }
                            for opt in &opt_tokens {
                                let olow = opt.to_ascii_lowercase();
                                if let Some(inner) = parse_paren_option(opt, &["delimiter"]) {
                                    coll.row_delimiter =
                                        Some(strip_quotes(inner.trim()).to_string());
                                } else if olow == "nodelimiter" {
                                    coll.row_delimiter = Some("   ".to_string());
                                } else if let Some(inner) = parse_paren_option(opt, &["titles"]) {
                                    if inner.to_ascii_lowercase().contains("stack") {
                                        coll.row_titles_stack = true;
                                    }
                                } else if let Some(inner) = parse_paren_option(opt, &["binder"]) {
                                    coll.row_binder = Some(strip_quotes(&inner).to_string());
                                    coll.row_nobinder = false;
                                } else if olow == "nobinder" {
                                    coll.row_binder = None;
                                    coll.row_nobinder = true;
                                }
                            }
                            Ok(cname)
                        }
                        "showbase" => {
                            let mode = main.trim().to_ascii_lowercase();
                            let sb_str = match mode.as_str() {
                                "factor" => {
                                    coll.showbase = ShowBaseMode::Factor;
                                    "factor"
                                }
                                "off" => {
                                    coll.showbase = ShowBaseMode::Off;
                                    "off"
                                }
                                _ => {
                                    coll.showbase = ShowBaseMode::All;
                                    "all"
                                }
                            };
                            style_s_pairs.push(("showbase", sb_str.to_string()));
                            Ok(cname)
                        }
                        "autolevels" => {
                            let toks = split_quoted_tokens(main);
                            let clear = opt_tokens
                                .iter()
                                .any(|o| o.eq_ignore_ascii_case("clear"));
                            if let Some(dim_raw) = toks.first() {
                                let dim = strip_quotes(dim_raw).trim().to_string();
                                let new_lvs: Vec<String> = toks
                                    .iter()
                                    .skip(1)
                                    .map(|s| strip_quotes(s).trim().to_string())
                                    .filter(|s| !s.is_empty())
                                    .collect();
                                if clear {
                                    if new_lvs.is_empty() {
                                        coll.autolevels.remove(&dim);
                                    } else {
                                        coll.autolevels.insert(dim.clone(), new_lvs);
                                    }
                                } else {
                                    let entry = coll.autolevels.entry(dim.clone()).or_default();
                                    for lv in new_lvs {
                                        if !entry.iter().any(|x| x == &lv) {
                                            entry.push(lv);
                                        }
                                    }
                                }
                                let cur_auto = coll
                                    .autolevels
                                    .get(&dim)
                                    .cloned()
                                    .unwrap_or_default()
                                    .join(" ");
                                style_s_pairs.push(("dimname", dim));
                                style_s_pairs.push(("levels", cur_auto));
                            }
                            Ok(cname)
                        }
                        "_cons" | "cons" => {
                            let mode = main.trim().to_ascii_lowercase();
                            coll.cons_first = mode == "first";
                            Ok(cname)
                        }
                        "showempty" => {
                            let mode = main.trim().to_ascii_lowercase();
                            coll.showempty = mode != "off";
                            style_s_pairs.push((
                                "showempty",
                                if coll.showempty { "on" } else { "off" }.to_string(),
                            ));
                            Ok(cname)
                        }
                        "showomit" => {
                            let mode = main.trim().to_ascii_lowercase();
                            coll.showomit = mode != "off";
                            style_s_pairs.push((
                                "showomit",
                                if coll.showomit { "on" } else { "off" }.to_string(),
                            ));
                            Ok(cname)
                        }
                        "clear" => {
                            coll.header_styles.clear();
                            coll.dim_level_header_hide.clear();
                            coll.dim_level_header_show.clear();
                            coll.global_nformat = None;
                            coll.dim_level_nformat.clear();
                            coll.global_sformat = None;
                            coll.dim_level_sformat.clear();
                            coll.global_cidelimiter = None;
                            coll.dim_level_cidelimiter.clear();
                            coll.global_minimum = None;
                            coll.dim_level_minimum.clear();
                            coll.dim_level_halign.clear();
                            coll.style_name = None;
                            coll.has_collect_cell_style = false;
                            coll.row_stack = false;
                            coll.row_split = false;
                            coll.row_titles_stack = false;
                            coll.row_delimiter = None;
                            coll.table_dimdelimiter = ", ".to_string();
                            coll.showbase = ShowBaseMode::All;
                            coll.showempty = true;
                            coll.showomit = true;
                            coll.cons_first = false;
                            coll.col_dups = "default".to_string();
                            coll.col_delimiter = None;
                            coll.col_binder = None;
                            coll.col_extraspace = 0;
                            coll.html_useth = false;
                            coll.html_bcollapse = true;
                            coll.tex_centering = true;
                            coll.tex_begintable = true;
                            coll.smcl_wrapnotes = true;
                            coll.txt_wrapnotes = true;
                            coll.putdocx_width = "100%".to_string();
                            coll.putdocx_halign = "left".to_string();
                            coll.putpdf_width = "100%".to_string();
                            coll.putpdf_halign = "left".to_string();
                            coll.notes_bold = false;
                            coll.notes_latex = None;
                            coll.title_bold = false;
                            coll.title_latex = None;
                            Ok(cname)
                        }
                        "column" => {
                            for opt in &opt_tokens {
                                if let Some(v) = parse_paren_option(opt, &["dups"]) {
                                    coll.col_dups = strip_quotes(v.trim()).to_ascii_lowercase();
                                } else if let Some(v) = parse_paren_option(opt, &["delimiter"]) {
                                    coll.col_delimiter = Some(strip_quotes(&v).to_string());
                                } else if let Some(v) = parse_paren_option(opt, &["binder"]) {
                                    coll.col_binder = Some(strip_quotes(&v).to_string());
                                } else if let Some(v) = parse_paren_option(opt, &["extraspace"]) {
                                    if let Ok(n) = v.trim().parse::<usize>() {
                                        coll.col_extraspace = n;
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "html" => {
                            if opt_tokens.is_empty() {
                                coll.html_useth = false;
                                coll.html_bcollapse = true;
                            } else {
                                for opt in &opt_tokens {
                                    match opt.to_ascii_lowercase().as_str() {
                                        "useth" => coll.html_useth = true,
                                        "nouseth" => coll.html_useth = false,
                                        "bcollapse" => coll.html_bcollapse = true,
                                        "nobcollapse" => coll.html_bcollapse = false,
                                        _ => {}
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "tex" => {
                            if opt_tokens.is_empty() {
                                coll.tex_centering = true;
                                coll.tex_begintable = true;
                            } else {
                                for opt in &opt_tokens {
                                    match opt.to_ascii_lowercase().as_str() {
                                        "centering" => coll.tex_centering = true,
                                        "nocentering" => coll.tex_centering = false,
                                        "begintable" => coll.tex_begintable = true,
                                        "nobegintable" => coll.tex_begintable = false,
                                        _ => {}
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "smcl" => {
                            if opt_tokens.is_empty() {
                                coll.smcl_wrapnotes = true;
                            } else {
                                for opt in &opt_tokens {
                                    match opt.to_ascii_lowercase().as_str() {
                                        "wrapnotes" => coll.smcl_wrapnotes = true,
                                        "nowrapnotes" => coll.smcl_wrapnotes = false,
                                        _ => {}
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "txt" => {
                            if opt_tokens.is_empty() {
                                coll.txt_wrapnotes = true;
                            } else {
                                for opt in &opt_tokens {
                                    match opt.to_ascii_lowercase().as_str() {
                                        "wrapnotes" => coll.txt_wrapnotes = true,
                                        "nowrapnotes" => coll.txt_wrapnotes = false,
                                        _ => {}
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "putdocx" => {
                            let non_name: Vec<&String> = opt_tokens
                                .iter()
                                .filter(|o| parse_paren_option(o, &["name"]).is_none())
                                .collect();
                            if non_name.is_empty() {
                                coll.putdocx_width = "100%".to_string();
                                coll.putdocx_halign = "left".to_string();
                            } else {
                                for opt in non_name {
                                    if let Some(v) = parse_paren_option(opt, &["width"]) {
                                        coll.putdocx_width = strip_quotes(v.trim()).to_string();
                                    } else if let Some(v) = parse_paren_option(opt, &["halign"]) {
                                        coll.putdocx_halign =
                                            strip_quotes(v.trim()).to_ascii_lowercase();
                                    } else if let Some(v) = parse_paren_option(opt, &["layout"]) {
                                        coll.putdocx_layout =
                                            strip_quotes(v.trim()).to_ascii_lowercase();
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "putpdf" => {
                            let non_name: Vec<&String> = opt_tokens
                                .iter()
                                .filter(|o| parse_paren_option(o, &["name"]).is_none())
                                .collect();
                            if non_name.is_empty() {
                                coll.putpdf_width = "100%".to_string();
                                coll.putpdf_halign = "left".to_string();
                            } else {
                                for opt in non_name {
                                    if let Some(v) = parse_paren_option(opt, &["width"]) {
                                        coll.putpdf_width = strip_quotes(v.trim()).to_string();
                                    } else if let Some(v) = parse_paren_option(opt, &["halign"]) {
                                        coll.putpdf_halign =
                                            strip_quotes(v.trim()).to_ascii_lowercase();
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "notes" => {
                            let clear = opt_tokens.iter().any(|o| o.eq_ignore_ascii_case("clear"));
                            if clear {
                                coll.notes_bold = false;
                                coll.notes_latex = None;
                            } else {
                                for opt in &opt_tokens {
                                    if let Some(v) = parse_paren_option(opt, &["font"]) {
                                        if v.to_ascii_lowercase().contains("bold") {
                                            coll.notes_bold = true;
                                        }
                                    } else if let Some(v) = parse_paren_option(opt, &["latex"]) {
                                        coll.notes_latex =
                                            Some(strip_quotes(v.trim()).to_string());
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "title" => {
                            let clear = opt_tokens.iter().any(|o| o.eq_ignore_ascii_case("clear"));
                            if clear {
                                coll.title_bold = false;
                                coll.title_latex = None;
                            } else {
                                for opt in &opt_tokens {
                                    if let Some(v) = parse_paren_option(opt, &["font"]) {
                                        if v.to_ascii_lowercase().contains("bold") {
                                            coll.title_bold = true;
                                        }
                                    } else if let Some(v) = parse_paren_option(opt, &["latex"]) {
                                        coll.title_latex =
                                            Some(strip_quotes(v.trim()).to_string());
                                    }
                                }
                            }
                            Ok(cname)
                        }
                        "table" => {
                            for opt in &opt_tokens {
                                if let Some(v) = parse_paren_option(opt, &["dimdelimiter"]) {
                                    coll.table_dimdelimiter = strip_quotes(&v).to_string();
                                }
                            }
                            Ok(cname)
                        }
                        "docx" | "pdf" | "xlsx" | "md" => Ok(cname),
                        "" => Err(rc_err(198, "collect style requires a subcommand")),
                        other => Err(rc_err(
                            198,
                            format!("unknown collect style subcommand '{other}'"),
                        )),
                    }
                }?;
                style_s_pairs.insert(0, ("collection", cname));
                self.set_s_results_pairs(&style_s_pairs);
                Ok(())
            }
            "clear" => {
                self.clear_all_collections();
                Ok(())
            }
            "set" => {
                let name = strip_quotes(split_word(after_sub.trim()).0).trim().to_string();
                if name.is_empty() {
                    return Err(rc_err(198, "collect set requires a collection name"));
                }
                {
                    let st = &mut self.collections;
                    if !st.collections.contains_key(&name) {
                        return Err(rc_err(111, format!("collection {name} not found")));
                    }
                    st.current = name.clone();
                    Ok::<(), String>(())
                }?;
                self.set_s_results_pairs(&[
                    ("collection", name.clone()),
                    ("current", name),
                ]);
                Ok(())
            }
            "drop" => {
                let (main, _) = split_comma(after_sub);
                let names: Vec<String> = split_quoted_tokens(main)
                    .into_iter()
                    .map(|s| strip_quotes(&s).trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                if names.is_empty() {
                    return Err(rc_err(198, "collect drop requires a collection name"));
                }
                let (dropped, cur) = {
                    let st = &mut self.collections;
                    let dropped_list: Vec<String> = if names.len() == 1 && names[0] == "_all" {
                        let mut all: Vec<String> = st.collections.keys().cloned().collect();
                        all.sort();
                        st.collections.clear();
                        st.current.clear();
                        all
                    } else {
                        for n in &names {
                            if !st.collections.contains_key(n) {
                                return Err(rc_err(111, format!("collection {n} not found")));
                            }
                        }
                        for n in &names {
                            st.collections.remove(n);
                            if st.current == *n {
                                st.current.clear();
                            }
                        }
                        names
                    };
                    if st.current.is_empty() {
                        st.collections
                            .entry("default".to_string())
                            .or_insert_with(|| Collection::new("default".to_string()));
                        st.current = "default".to_string();
                    }
                    Ok::<_, String>((dropped_list.join(" "), st.current.clone()))
                }?;
                self.set_s_results_pairs(&[("collections", dropped), ("current", cur)]);
                Ok(())
            }
            "keep" => {
                let (main, _) = split_comma(after_sub);
                let keep_names: Vec<String> = split_quoted_tokens(main)
                    .into_iter()
                    .map(|s| strip_quotes(&s).trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                if keep_names.is_empty() {
                    return Err(rc_err(198, "collect keep requires a collection name"));
                }
                let (dropped, cur) = {
                    let st = &mut self.collections;
                    for n in &keep_names {
                        if !st.collections.contains_key(n) {
                            return Err(rc_err(111, format!("collection {n} not found")));
                        }
                    }
                    let mut to_drop: Vec<String> = st
                        .collections
                        .keys()
                        .filter(|k| !keep_names.iter().any(|kn| kn == *k))
                        .cloned()
                        .collect();
                    to_drop.sort();
                    for n in &to_drop {
                        st.collections.remove(n);
                        if st.current == *n {
                            st.current.clear();
                        }
                    }
                    if st.current.is_empty() {
                        st.collections
                            .entry("default".to_string())
                            .or_insert_with(|| Collection::new("default".to_string()));
                        st.current = "default".to_string();
                    }
                    Ok::<_, String>((to_drop.join(" "), st.current.clone()))
                }?;
                self.set_s_results_pairs(&[("collections", dropped), ("current", cur)]);
                Ok(())
            }
            "dir" => {
                let (current, names_counts) = {
                    let st = &self.collections;
                    let mut names: Vec<String> = st.collections.keys().cloned().collect();
                    names.sort();
                    let pairs: Vec<(String, usize)> = names
                        .into_iter()
                        .map(|n| {
                            let c = st.collections.get(&n).map_or(0, |x| x.items.len());
                            (n, c)
                        })
                        .collect();
                    (st.current.clone(), pairs)
                };
                if !quiet {
                    println!("Collections in memory");
                    if !current.is_empty() {
                        println!("Current: {current}");
                    }
                    println!();
                    println!("{:<12} {:>9}", "Name", "No. items");
                    println!();
                    for (n, count) in &names_counts {
                        println!("{n:<12} {count:>9}");
                    }
                }
                let joined = names_counts
                    .iter()
                    .map(|(n, _)| n.as_str())
                    .collect::<Vec<_>>()
                    .join(" ");
                let k = names_counts.len().to_string();
                self.set_s_results_pairs(&[
                    ("collections", joined),
                    ("current", current),
                    ("k_collections", k),
                ]);
                Ok(())
            }
            "dims" => {
                let (_, opts) = split_comma(after_sub);
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                let (coll_name, dims_counts) = {
                    let st = &self.collections;
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    let Some(coll) = st.collections.get(target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let mut dims: Vec<String> = coll.dim_order.keys().cloned().collect();
                    dims.sort();
                    let pairs: Vec<(String, usize)> = dims
                        .into_iter()
                        .map(|d| {
                            let cnt = coll.dim_order.get(&d).map_or(0, Vec::len);
                            (d, cnt)
                        })
                        .collect();
                    Ok::<_, String>((coll.name.clone(), pairs))
                }?;
                if !quiet {
                    println!("Collection: {coll_name}");
                    println!();
                    println!("Collection dimensions");
                    println!("-----------------------------------------");
                    println!("{:>24} {:>12}", "Dimension", "No. levels");
                    println!("-----------------------------------------");
                    println!("Layout, style, header, label");
                    for (d, cnt) in &dims_counts {
                        println!("{d:>24} {cnt:>12}");
                    }
                    println!("Style only");
                    println!("{:>24} {:>12}", "border_block", 4);
                    println!("{:>24} {:>12}", "cell_type", 4);
                    println!("{:>24} {:>12}", "header_cell_contents", 3);
                    println!("-----------------------------------------");
                }
                let joined = dims_counts
                    .iter()
                    .map(|(d, _)| d.as_str())
                    .collect::<Vec<_>>()
                    .join(" ");
                let sizes = dims_counts
                    .iter()
                    .map(|(_, c)| c.to_string())
                    .collect::<Vec<_>>()
                    .join(" ");
                let k = dims_counts.len().to_string();
                self.set_s_results_pairs(&[
                    ("collection", coll_name),
                    ("dims", joined.clone()),
                    ("dimnames", joined),
                    ("dimsizes", sizes),
                    ("k_dims", k),
                ]);
                Ok(())
            }
            "levelsof" => {
                let (main, opts) = split_comma(after_sub);
                let dim = strip_quotes(split_word(main.trim()).0).trim().to_string();
                if dim.is_empty() {
                    return Err(rc_err(198, "collect levelsof requires a dimension name"));
                }
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                let (coll_name, levels) = {
                    let st = &self.collections;
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    let Some(coll) = st.collections.get(target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let lvs = if let Some(list) = coll.dim_order.get(&dim) {
                        if dim == "result" {
                            let mut sorted = list.clone();
                            sorted.sort();
                            sorted
                        } else {
                            list.clone()
                        }
                    } else if dim == "cell_type" || dim == "border_block" {
                        vec![
                            "column-header".to_string(),
                            "corner".to_string(),
                            "item".to_string(),
                            "row-header".to_string(),
                        ]
                    } else if dim == "header_cell_contents" {
                        vec![
                            "factor".to_string(),
                            "interaction".to_string(),
                            "var".to_string(),
                        ]
                    } else {
                        Vec::new()
                    };
                    Ok::<_, String>((coll.name.clone(), lvs))
                }?;
                let joined = levels.join(" ");
                if !quiet {
                    println!("Collection: {coll_name}");
                    println!(" Dimension: {dim}");
                    println!("    Levels: {joined}");
                }
                let k = levels.len().to_string();
                self.set_s_results_pairs(&[
                    ("collection", coll_name),
                    ("dimname", dim),
                    ("levels", joined),
                    ("k_levels", k),
                ]);
                Ok(())
            }
            "get" => {
                let (explist_str, opts_str) = split_comma(after_sub);
                let opt_tokens = split_option_tokens(opts_str);
                let mut name_override: Option<String> = None;
                let mut user_tags: Vec<(String, String)> = Vec::new();
                for opt in &opt_tokens {
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        let name = strip_quotes(n.trim()).trim().to_string();
                        if !name.is_empty() {
                            name_override = Some(name);
                        }
                    } else if let Some(t) = parse_paren_option_balanced(opt, &["tag", "tags"]) {
                        user_tags.extend(parse_collect_tags(t));
                    }
                }
                let target_name = self.ensure_target_collection(name_override.as_deref(), false);
                self.ingest_command_results(&target_name, explist_str, &user_tags, "", true, true);
                self.set_s_results_pairs(&[("collection", target_name)]);
                Ok(())
            }
            "query" => {
                let (main, opts) = split_comma(after_sub);
                let (qsub_raw, qrest) = split_subcmd(main.trim());
                let qsub = qsub_raw.to_ascii_lowercase();
                let mut name_override = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    }
                }
                let info = {
                    let st = &self.collections;
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    st.collections.get(target).cloned()
                };
                let Some(coll) = info else {
                    if qsub.is_empty() || qsub == "collection" {
                        self.set_s_results_pairs(&[("collection", String::new())]);
                        return Ok(());
                    }
                    return Err(rc_err(111, "collection not found"));
                };
                let cname = coll.name.clone();
                match qsub.as_str() {
                    "" | "collection" => {
                        if !quiet {
                            println!("Collection: {cname}");
                        }
                        self.set_s_results_pairs(&[("collection", cname)]);
                    }
                    "layout" => {
                        if !quiet {
                            println!("Collection: {cname}");
                            println!("      Rows: {}", coll.raw_rowspec);
                            println!("   Columns: {}", coll.raw_colspec);
                            if !coll.raw_tabspec.is_empty() {
                                println!("    Tables: {}", coll.raw_tabspec);
                            }
                        }
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("rows", coll.raw_rowspec),
                            ("columns", coll.raw_colspec),
                            ("tables", coll.raw_tabspec),
                        ]);
                    }
                    "autolevels" => {
                        let dim = strip_quotes(split_word(qrest.trim()).0).trim().to_string();
                        let lvs = coll
                            .autolevels
                            .get(&dim)
                            .cloned()
                            .or_else(|| coll.dim_order.get(&dim).cloned())
                            .unwrap_or_default()
                            .join(" ");
                        if !quiet {
                            println!("Collection: {cname}");
                            println!(" Dimension: {dim}");
                            println!("    Levels: {lvs}");
                        }
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("dim", dim),
                            ("levels", lvs),
                        ]);
                    }
                    "notes" => {
                        if !quiet {
                            let has_tagged = coll.notes.iter().any(|n| n.fortags.is_some());
                            if has_tagged {
                                let common: Vec<&NoteEntry> =
                                    coll.notes.iter().filter(|n| n.fortags.is_none()).collect();
                                if !common.is_empty() {
                                    println!("Common notes:");
                                    for (i, n) in common.iter().enumerate() {
                                        println!("  Note {}: {}", i + 1, n.text);
                                    }
                                }
                                let mut groups: Vec<(String, Vec<&NoteEntry>)> = Vec::new();
                                for n in coll.notes.iter().filter(|n| n.fortags.is_some()) {
                                    let tag_str = n
                                        .fortags
                                        .as_ref()
                                        .unwrap()
                                        .iter()
                                        .map(|(d, lvs)| format!("{d}[{}]", lvs.join(" ")))
                                        .collect::<Vec<_>>()
                                        .join("#");
                                    if let Some((_, list)) =
                                        groups.iter_mut().find(|(k, _)| k == &tag_str)
                                    {
                                        list.push(n);
                                    } else {
                                        groups.push((tag_str, vec![n]));
                                    }
                                }
                                for (tag_str, list) in groups {
                                    println!("Notes for tag: {tag_str}");
                                    for (i, n) in list.iter().enumerate() {
                                        println!("  Note {}: {}", i + 1, n.text);
                                    }
                                }
                            } else {
                                for (i, n) in coll.notes.iter().enumerate() {
                                    println!("Note {}: {}", i + 1, n.text);
                                }
                            }
                        }
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("k_notes", coll.notes.len().to_string()),
                        ]);
                    }
                    "title" => {
                        let t = coll.title.unwrap_or_default();
                        if !quiet && !t.is_empty() {
                            println!("{t}");
                        }
                        self.set_s_results_pairs(&[("collection", cname), ("title", t)]);
                    }
                    "stars" => {
                        if let Some(ref spec) = coll.stars_spec {
                            if !quiet {
                                for (v, l) in &spec.thresholds {
                                    println!("{v}  {l}");
                                }
                            }
                        }
                        self.set_s_results_pairs(&[("collection", cname)]);
                    }
                    "showbase" => {
                        let sb = match coll.showbase {
                            ShowBaseMode::All => "all",
                            ShowBaseMode::Factor => "factor",
                            ShowBaseMode::Off => "off",
                        };
                        if !quiet {
                            println!("showbase: {sb}");
                        }
                        self.set_s_results_pairs(&[("collection", cname), ("showbase", sb.to_string())]);
                    }
                    "showempty" => {
                        let se = if coll.showempty { "on" } else { "off" };
                        if !quiet {
                            println!("showempty: {se}");
                        }
                        self.set_s_results_pairs(&[("collection", cname), ("showempty", se.to_string())]);
                    }
                    "showomit" => {
                        let so = if coll.showomit { "on" } else { "off" };
                        if !quiet {
                            println!("showomit: {so}");
                        }
                        self.set_s_results_pairs(&[("collection", cname), ("showomit", so.to_string())]);
                    }
                    "html" => {
                        let useth = if coll.html_useth { "true" } else { "false" };
                        let bcollapse = if coll.html_bcollapse { "true" } else { "false" };
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("useth", useth.to_string()),
                            ("bcollapse", bcollapse.to_string()),
                        ]);
                    }
                    "tex" => {
                        let centering = if coll.tex_centering { "true" } else { "false" };
                        let begintable = if coll.tex_begintable { "true" } else { "false" };
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("centering", centering.to_string()),
                            ("begintable", begintable.to_string()),
                        ]);
                    }
                    "smcl" => {
                        let w = if coll.smcl_wrapnotes { "true" } else { "false" };
                        self.set_s_results_pairs(&[("collection", cname), ("wrapnotes", w.to_string())]);
                    }
                    "txt" => {
                        let w = if coll.txt_wrapnotes { "true" } else { "false" };
                        self.set_s_results_pairs(&[("collection", cname), ("wrapnotes", w.to_string())]);
                    }
                    "putdocx" => {
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("width", coll.putdocx_width),
                            ("halign", coll.putdocx_halign),
                            ("layout", coll.putdocx_layout),
                        ]);
                    }
                    "putpdf" => {
                        self.set_s_results_pairs(&[
                            ("collection", cname),
                            ("width", coll.putpdf_width),
                            ("halign", coll.putpdf_halign),
                        ]);
                    }
                    "row" | "column" | "table" | "cons" | "_cons" | "composite" | "cell"
                    | "header" => {
                        self.set_s_results_pairs(&[("collection", cname)]);
                    }
                    other => {
                        return Err(rc_err(
                            198,
                            format!("unknown collect query subcommand '{other}'"),
                        ));
                    }
                }
                Ok(())
            }
            "export" => {
                let (main, opts) = split_comma(after_sub);
                let mut filename = strip_quotes(main.trim()).trim().to_string();
                if filename.is_empty() {
                    return Err(rc_err(198, "collect export requires a filename"));
                }
                let mut name_override: Option<String> = None;
                let mut append = false;
                let mut replace = false;
                let mut tableonly = false;
                let mut noisily = false;
                let mut as_fmt: Option<String> = None;
                let mut sheet_name: Option<String> = None;
                let mut dofile: Option<String> = None;
                let mut dofile_replace = false;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(a) = parse_paren_option(&opt, &["as"]) {
                        as_fmt = Some(strip_quotes(a.trim()).to_ascii_lowercase());
                    } else if let Some(s) = parse_paren_option(&opt, &["sheet"]) {
                        sheet_name = Some(strip_quotes(s.trim()).to_string());
                    } else if let Some(d) = parse_paren_option(&opt, &["dofile"]) {
                        let (df_part, df_opts) = split_comma(&d);
                        let mut df = strip_quotes(df_part.trim()).to_string();
                        if !df.to_ascii_lowercase().ends_with(".do") {
                            df.push_str(".do");
                        }
                        if split_option_tokens(df_opts)
                            .iter()
                            .any(|o| o.eq_ignore_ascii_case("replace"))
                        {
                            dofile_replace = true;
                        }
                        dofile = Some(df);
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if opt.eq_ignore_ascii_case("append") {
                        append = true;
                    } else if opt.eq_ignore_ascii_case("tableonly") {
                        tableonly = true;
                    } else if opt.eq_ignore_ascii_case("noisily") {
                        noisily = true;
                    }
                }
                if let Some(ref fmt) = as_fmt {
                    if std::path::Path::new(&filename).extension().is_none() {
                        filename.push('.');
                        filename.push_str(fmt);
                    }
                }
                let ext = as_fmt.unwrap_or_else(|| {
                    std::path::Path::new(&filename)
                        .extension()
                        .and_then(|e| e.to_str())
                        .unwrap_or("txt")
                        .to_ascii_lowercase()
                });
                if !matches!(
                    ext.as_str(),
                    "xlsx" | "docx" | "pdf" | "html" | "htm" | "tex" | "txt" | "smcl" | "md"
                ) {
                    if ext == "xls" {
                        return Err(rc_err(
                            198,
                            "collect export: legacy .xls format is not supported; use .xlsx",
                        ));
                    }
                    return Err(rc_err(
                        198,
                        format!("collect export: unsupported file format '{ext}'"),
                    ));
                }
                if append && matches!(ext.as_str(), "xlsx" | "docx" | "pdf") {
                    return Err(rc_err(
                        198,
                        format!("collect export: append is not supported for '{ext}'"),
                    ));
                }
                let coll = {
                    let st = &self.collections;
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    st.collections
                        .get(target)
                        .cloned()
                        .ok_or_else(|| rc_err(111, format!("collection {target} not found")))
                }?;
                let coll_name = coll.name.clone();
                let path = self.resolve_path(&filename)?;
                if std::fs::symlink_metadata(&path).is_ok() && !replace && !append {
                    return Err(rc_err(602, format!("file {filename} already exists")));
                }
                check_no_dest_symlink(&path, &filename)?;
                if let Some(ref df) = dofile {
                    let df_path = self.resolve_path(df)?;
                    if std::fs::symlink_metadata(&df_path).is_ok() && !dofile_replace && !replace {
                        return Err(rc_err(602, format!("file {df} already exists")));
                    }
                    check_no_dest_symlink(&df_path, df)?;
                }
                match ext.as_str() {
                    "xlsx" => {
                        let has_subset = term_has_subset_filter(&coll.layout_rows)
                            || term_has_subset_filter(&coll.layout_cols);
                        let mut panel_specs: Vec<(String, BTreeMap<String, String>)> = Vec::new();
                        for term in &coll.layout_tabs {
                            expand_tab_factors(
                                &coll,
                                &term.factors,
                                Vec::new(),
                                BTreeMap::new(),
                                false,
                                &mut panel_specs,
                            );
                        }
                        if panel_specs.is_empty() {
                            panel_specs.push((String::new(), BTreeMap::new()));
                        }
                        let mut wb = rust_xlsxwriter::Workbook::new();
                        let ws = wb.add_worksheet();
                        if let Some(ref sn) = sheet_name {
                            let _ = ws.set_name(sn);
                        }
                        let mut r_idx = 0u32;
                        if let Some(ref t) = coll.title {
                            if !t.is_empty() {
                                ws.write_string(r_idx, 0, t)
                                    .map_err(|e| rc_err(603, format!("xlsx error: {e}")))?;
                                r_idx += 1;
                            }
                        }
                        for (p_idx, (panel_title, tab_tags)) in panel_specs.iter().enumerate() {
                            if p_idx > 0 {
                                r_idx += 1;
                            }
                            if !panel_title.is_empty() {
                                ws.write_string(r_idx, 0, panel_title)
                                    .map_err(|e| rc_err(603, format!("xlsx error: {e}")))?;
                                r_idx += 1;
                            }
                            let (cols, rows, body_cells, row_labels, _, _) =
                                build_panel_grid(&coll, false, tab_tags, has_subset);
                            let max_hdr_depth =
                                cols.iter().map(|c| c.headers.len()).max().unwrap_or(1);
                            for level in 0..max_hdr_depth {
                                for (j, col) in cols.iter().enumerate() {
                                    ws.write_string(r_idx, (j + 1) as u16, &col.headers[level])
                                        .map_err(|e| rc_err(603, format!("xlsx error: {e}")))?;
                                }
                                r_idx += 1;
                            }
                            for (i, row) in rows.iter().enumerate() {
                                if row.is_header && row.label.is_empty() && row.tags.is_empty() {
                                    continue;
                                }
                                ws.write_string(r_idx, 0, &row_labels[i])
                                    .map_err(|e| rc_err(603, format!("xlsx error: {e}")))?;
                                if !row.is_header {
                                    for (j, cell) in body_cells[i].iter().enumerate() {
                                        if let Some(v) = cell
                                            .trim()
                                            .parse::<f64>()
                                            .ok()
                                            .filter(|v| v.is_finite())
                                        {
                                            ws.write_number(r_idx, (j + 1) as u16, v).map_err(
                                                |e| rc_err(603, format!("xlsx error: {e}")),
                                            )?;
                                        } else {
                                            ws.write_string(r_idx, (j + 1) as u16, cell).map_err(
                                                |e| rc_err(603, format!("xlsx error: {e}")),
                                            )?;
                                        }
                                    }
                                }
                                r_idx += 1;
                            }
                            for n in &coll.notes {
                                if note_matches_tags(n, tab_tags) {
                                    ws.write_string(r_idx, 0, &n.text)
                                        .map_err(|e| rc_err(603, format!("xlsx error: {e}")))?;
                                    r_idx += 1;
                                }
                            }
                        }
                        let tmp = create_temp_sibling(&path, &filename, "xlsx")?;
                        if let Err(e) = wb.save(&tmp) {
                            let _ = std::fs::remove_file(&tmp);
                            return Err(rc_err(603, format!("could not write {filename}: {e}")));
                        }
                        if let Err(e) = check_no_dest_symlink(&path, &filename) {
                            let _ = std::fs::remove_file(&tmp);
                            return Err(e);
                        }
                        std::fs::rename(&tmp, &path).map_err(|e| {
                            let _ = std::fs::remove_file(&tmp);
                            rc_err(603, format!("could not write {filename}: {e}"))
                        })?;
                    }
                    "docx" => {
                        let has_subset = term_has_subset_filter(&coll.layout_rows)
                            || term_has_subset_filter(&coll.layout_cols);
                        let (cols, rows, body_cells, row_labels, _, _) =
                            build_panel_grid(&coll, false, &BTreeMap::new(), has_subset);
                        let mut headers = vec![String::new()];
                        for col in &cols {
                            headers.push(col.headers.last().cloned().unwrap_or_default());
                        }
                        let mut body_rows = Vec::new();
                        for (i, row) in rows.iter().enumerate() {
                            if row.is_header && row.label.is_empty() && row.tags.is_empty() {
                                continue;
                            }
                            let mut r = vec![row_labels[i].clone()];
                            if row.is_header {
                                r.extend(vec![String::new(); cols.len()]);
                            } else {
                                r.extend(body_cells[i].clone());
                            }
                            body_rows.push(r);
                        }
                        let note = coll.notes.first().map(|n| n.text.as_str());
                        let tmp = create_temp_sibling(&path, &filename, "docx")?;
                        if let Err(e) = write_table_docx(&tmp, coll.title.as_deref(), &headers, &body_rows, note) {
                            let _ = std::fs::remove_file(&tmp);
                            return Err(e);
                        }
                        if let Err(e) = check_no_dest_symlink(&path, &filename) {
                            let _ = std::fs::remove_file(&tmp);
                            return Err(e);
                        }
                        std::fs::rename(&tmp, &path).map_err(|e| {
                            let _ = std::fs::remove_file(&tmp);
                            rc_err(603, format!("could not write {filename}: {e}"))
                        })?;
                    }
                    "pdf" => {
                        let text = render_collection(&coll, false, false);
                        let pdf_bytes = render_collection_pdf(&text);
                        write_bytes_atomic(&path, &filename, &pdf_bytes)?;
                    }
                    _ => {
                        let content = if matches!(ext.as_str(), "html" | "htm") {
                            render_collection_html(&coll, tableonly)
                        } else if ext == "tex" {
                            render_collection_tex(&coll, tableonly)
                        } else if ext == "md" {
                            let has_subset = term_has_subset_filter(&coll.layout_rows)
                                || term_has_subset_filter(&coll.layout_cols);
                            let mut panel_specs: Vec<(String, BTreeMap<String, String>)> =
                                Vec::new();
                            for term in &coll.layout_tabs {
                                expand_tab_factors(
                                    &coll,
                                    &term.factors,
                                    Vec::new(),
                                    BTreeMap::new(),
                                    false,
                                    &mut panel_specs,
                                );
                            }
                            if panel_specs.is_empty() {
                                panel_specs.push((String::new(), BTreeMap::new()));
                            }
                            let mut md = String::new();
                            if let Some(ref t) = coll.title {
                                if !t.is_empty() {
                                    md.push_str(&format!("{t}\n\n"));
                                }
                            }
                            for (p_idx, (panel_title, tab_tags)) in panel_specs.iter().enumerate() {
                                if p_idx > 0 {
                                    md.push('\n');
                                }
                                if !panel_title.is_empty() {
                                    md.push_str(&format!("{panel_title}\n\n"));
                                }
                                let (cols, rows, body_cells, row_labels, _, _) =
                                    build_panel_grid(&coll, false, tab_tags, has_subset);
                                let hdr: Vec<String> = std::iter::once(String::new())
                                    .chain(cols.iter().map(|c| {
                                        escape_md_cell(
                                            c.headers.last().map(String::as_str).unwrap_or_default(),
                                        )
                                    }))
                                    .collect();
                                md.push_str(&format!("| {} |\n", hdr.join(" | ")));
                                md.push_str(&format!(
                                    "| {} |\n",
                                    std::iter::repeat_n("---", hdr.len())
                                        .collect::<Vec<_>>()
                                        .join(" | ")
                                ));
                                for (i, row) in rows.iter().enumerate() {
                                    if row.is_header && row.label.is_empty() && row.tags.is_empty()
                                    {
                                        continue;
                                    }
                                    let mut cells = vec![escape_md_cell(&row_labels[i])];
                                    if row.is_header {
                                        cells.extend(vec![String::new(); cols.len()]);
                                    } else {
                                        cells.extend(body_cells[i].iter().map(|c| escape_md_cell(c)));
                                    }
                                    md.push_str(&format!("| {} |\n", cells.join(" | ")));
                                }
                                for n in &coll.notes {
                                    if note_matches_tags(n, tab_tags) {
                                        md.push('\n');
                                        md.push_str(&n.text);
                                        md.push('\n');
                                    }
                                }
                            }
                            md
                        } else {
                            format!("{}\n", render_collection(&coll, false, false))
                        };
                        if append {
                            use std::io::Write;
                            let mut f = std::fs::OpenOptions::new()
                                .create(true)
                                .append(true)
                                .open(&path)
                                .map_err(|e| rc_err(603, format!("could not open {filename}: {e}")))?;
                            f.write_all(content.as_bytes())
                                .map_err(|e| rc_err(603, format!("could not write {filename}: {e}")))?;
                        } else {
                            write_bytes_atomic(&path, &filename, content.as_bytes())?;
                        }
                    }
                }
                if let Some(ref df) = dofile {
                    let df_path = self.resolve_path(df)?;
                    let body = format!("// Generated by dodo collect export\n// collection: {coll_name}\n");
                    write_bytes_atomic(&df_path, df, body.as_bytes())?;
                }
                if !quiet {
                    println!("(collection {coll_name} exported to file {filename})");
                }
                let mut pairs = vec![
                    ("collection", coll_name),
                    ("file", filename.clone()),
                    ("filename", filename),
                    ("noisily", if noisily { "1" } else { "0" }.to_string()),
                ];
                if let Some(df) = dofile {
                    pairs.push(("dofile", df));
                }
                self.set_s_results_pairs(&pairs);
                Ok(())
            }
            "fromframe" => {
                let (main, opts) = split_comma(after_sub);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override: Option<String> = None;
                let mut dims_opt: Option<Vec<String>> = None;
                let mut replace = false;
                for opt in &opt_tokens {
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(d) = parse_paren_option(opt, &["dimensions", "dimension", "dims"]) {
                        dims_opt = Some(
                            d.split_whitespace()
                                .map(|s| s.to_string())
                                .filter(|s| !s.is_empty())
                                .collect(),
                        );
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    }
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
                let var_names: Vec<String> = main
                    .split_whitespace()
                    .map(|s| s.to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                if var_names.is_empty() {
                    return Err(rc_err(198, "collect fromframe requires a varlist"));
                }
                let mut res_cols = Vec::new();
                for vn in &var_names {
                    let c = ds.column_index(vn)?;
                    res_cols.push((c, ds.variables[c].name.clone()));
                }
                let tag_cols: Vec<(usize, String, String, HashMap<String, String>)> =
                    if let Some(ref dnames) = dims_opt {
                        let mut v = Vec::new();
                        for dn in dnames {
                            let c = ds.column_index(dn)?;
                            let vm = &ds.variables[c];
                            let mut vlmap = HashMap::new();
                            if !vm.value_label.is_empty() {
                                if let Some(set) = ds.value_labels.iter().find(|s| s.name() == vm.value_label) {
                                    for e in set.entries() {
                                        vlmap.insert(e.value().to_string(), normalize_dashes(e.label()));
                                    }
                                }
                            }
                            v.push((c, vm.name.clone(), vm.label.clone(), vlmap));
                        }
                        v
                    } else {
                        let mut v = Vec::new();
                        for (c, vm) in ds.variables.iter().enumerate() {
                            if !res_cols.iter().any(|(rc, _)| *rc == c) {
                                let mut vlmap = HashMap::new();
                                if !vm.value_label.is_empty() {
                                    if let Some(set) = ds.value_labels.iter().find(|s| s.name() == vm.value_label) {
                                        for e in set.entries() {
                                            vlmap.insert(e.value().to_string(), normalize_dashes(e.label()));
                                        }
                                    }
                                }
                                v.push((c, vm.name.clone(), vm.label.clone(), vlmap));
                            }
                        }
                        v
                    };
                let target_name = {
                    let st = &mut self.collections;
                    let target = if let Some(n) = name_override.as_deref() {
                        n.to_string()
                    } else if !st.current.is_empty() && st.collections.contains_key(&st.current) {
                        st.current.clone()
                    } else {
                        "default".to_string()
                    };
                    if replace || !st.collections.contains_key(&target) {
                        st.collections
                            .insert(target.clone(), Collection::new(target.clone()));
                    }
                    st.current = target.clone();
                    target
                };
                {
                    let st = &mut self.collections;
                    let coll = st
                        .collections
                        .entry(target_name.clone())
                        .or_insert_with(|| Collection::new(target_name.clone()));
                    for (_, dname, dlbl, _) in &tag_cols {
                        if !dlbl.is_empty() {
                            coll.dim_labels.entry(dname.clone()).or_insert_with(|| dlbl.clone());
                        }
                    }
                    for (_, rname) in &res_cols {
                        coll.ensure_dim_level("result", rname);
                        if !coll.level_labels.contains_key(&("result".to_string(), rname.clone())) {
                            coll.set_level_label("result", rname, rname.clone());
                        }
                    }
                    for row in &ds.rows {
                        let mut base_tags = BTreeMap::new();
                        for (tc, dname, _, vlmap) in &tag_cols {
                            let key = cell_key_string(&row[*tc]);
                            coll.ensure_dim_level(dname, &key);
                            if let Some(lbl) = vlmap.get(&key) {
                                coll.set_level_label(dname, &key, lbl.clone());
                            }
                            base_tags.insert(dname.clone(), key);
                        }
                        for (rc, rname) in &res_cols {
                            let mut tags = base_tags.clone();
                            tags.insert("result".to_string(), rname.clone());
                            let cell = &row[*rc];
                            let (val, s_val) = match cell {
                                Cell::String(s) => (f64::NAN, Some(s.clone())),
                                _ => (cell.as_number().unwrap_or(f64::NAN), None),
                            };
                            coll.upsert_item(CollectionItem {
                                tags,
                                value: val,
                                str_value: s_val,
                                is_zero_count: false,
                                result_kind: rname.clone(),
                            });
                        }
                    }
                };
                self.set_s_results_pairs(&[("collection", target_name)]);
                Ok(())
            }
            "unget" => {
                let (main, opts) = split_comma(after_sub);
                let mut name_override: Option<String> = None;
                let mut fortags: Option<Vec<(String, Vec<String>)>> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(ft) = parse_paren_option_balanced(&opt, &["fortags", "fortag"]) {
                        fortags = Some(parse_fortags_spec(ft));
                    }
                }
                let res_filter: Vec<String> = main
                    .split_whitespace()
                    .map(|s| strip_quotes(s).to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                let (cname, k_removed) = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let before = coll.items.len();
                    coll.items.retain(|it| {
                        let res_ok = res_filter.is_empty()
                            || it
                                .tags
                                .get("result")
                                .is_some_and(|r| res_filter.iter().any(|f| f == r));
                        let tag_ok = match fortags {
                            Some(ref ft) => item_matches_fortags(&it.tags, ft),
                            None => true,
                        };
                        !(res_ok && tag_ok)
                    });
                    let removed = before - coll.items.len();
                    Ok::<_, String>((coll.name.clone(), removed))
                }?;
                if !quiet {
                    println!("({k_removed} items removed from collection {cname})");
                }
                self.set_s_results_pairs(&[
                    ("collection", cname),
                    ("k_removed", k_removed.to_string()),
                ]);
                Ok(())
            }
            "addtags" => {
                let (main, opts) = split_comma(after_sub);
                let new_tags = parse_collect_tags(main);
                let mut name_override: Option<String> = None;
                let mut fortags: Option<Vec<(String, Vec<String>)>> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(ft) = parse_paren_option_balanced(&opt, &["fortags", "fortag"]) {
                        fortags = Some(parse_fortags_spec(ft));
                    }
                }
                let (cname, k_changed) = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let mut changed = 0usize;
                    let mut dims_to_ensure: Vec<(String, String)> = Vec::new();
                    for it in &mut coll.items {
                        let tag_ok = match fortags {
                            Some(ref ft) => item_matches_fortags(&it.tags, ft),
                            None => true,
                        };
                        if tag_ok {
                            for (d, lv) in &new_tags {
                                it.tags.insert(d.clone(), lv.clone());
                                dims_to_ensure.push((d.clone(), lv.clone()));
                            }
                            changed += 1;
                        }
                    }
                    for (d, lv) in dims_to_ensure {
                        coll.ensure_dim_level(&d, &lv);
                    }
                    Ok::<_, String>((coll.name.clone(), changed))
                }?;
                if !quiet {
                    println!("({k_changed} items changed in collection {cname})");
                }
                self.set_s_results_pairs(&[
                    ("collection", cname),
                    ("k_changed", k_changed.to_string()),
                ]);
                Ok(())
            }
            "recode" => {
                let (main, opts) = split_comma(after_sub);
                let (dim_raw, rules_raw) = split_word(main.trim());
                let dim = strip_quotes(dim_raw).trim().to_string();
                if dim.is_empty() {
                    return Err(rc_err(198, "collect recode requires a dimension name"));
                }
                let rules = parse_recode_rules(rules_raw);
                let mut name_override: Option<String> = None;
                let mut fortags: Option<Vec<(String, Vec<String>)>> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(ft) = parse_paren_option_balanced(&opt, &["fortags", "fortag"]) {
                        fortags = Some(parse_fortags_spec(ft));
                    }
                }
                let (cname, k_recoded) = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let mut recoded = 0usize;
                    let mut new_levels: Vec<String> = Vec::new();
                    for it in &mut coll.items {
                        let tag_ok = match fortags {
                            Some(ref ft) => item_matches_fortags(&it.tags, ft),
                            None => true,
                        };
                        if !tag_ok {
                            continue;
                        }
                        if let Some(cur_lv) = it.tags.get(&dim).cloned() {
                            if let Some((_, new_lv)) = rules.iter().find(|(o, _)| o == &cur_lv) {
                                it.tags.insert(dim.clone(), new_lv.clone());
                                if dim == "result" {
                                    it.result_kind = new_lv.clone();
                                }
                                new_levels.push(new_lv.clone());
                                recoded += 1;
                            }
                        }
                    }
                    for nl in new_levels {
                        coll.ensure_dim_level(&dim, &nl);
                    }
                    // Prune orphaned levels from dim_order[dim]
                    let active: std::collections::HashSet<String> = coll
                        .items
                        .iter()
                        .filter_map(|it| it.tags.get(&dim).cloned())
                        .collect();
                    if let Some(list) = coll.dim_order.get_mut(&dim) {
                        list.retain(|lv| active.contains(lv));
                    }
                    Ok::<_, String>((coll.name.clone(), recoded))
                }?;
                if !quiet {
                    println!("({k_recoded} items recoded in collection {cname})");
                }
                self.set_s_results_pairs(&[
                    ("collection", cname),
                    ("dimname", dim),
                    ("k_recoded", k_recoded.to_string()),
                ]);
                Ok(())
            }
            "remap" => {
                let (main, opts) = split_comma(after_sub);
                let Some(eq_pos) = find_top_level_char(main, '=') else {
                    return Err(rc_err(198, "collect remap requires '='"));
                };
                let lhs_str = main[..eq_pos].trim();
                let rhs_str = main[eq_pos + 1..].trim();
                let (old_dim, old_levels_opt) = if lhs_str.contains('[') {
                    let lhs_specs = parse_fortags_spec(lhs_str);
                    let Some((od, ols)) = lhs_specs.into_iter().next() else {
                        return Err(rc_err(198, "collect remap requires a source dimension specification"));
                    };
                    (od, Some(ols))
                } else {
                    let od = strip_quotes(lhs_str).trim().to_string();
                    if od.is_empty() {
                        return Err(rc_err(198, "collect remap requires a source dimension specification"));
                    }
                    (od, None)
                };
                let (new_dim, new_levels_opt) = if rhs_str.contains('[') {
                    let rhs_specs = parse_fortags_spec(rhs_str);
                    if let Some((nd, nls)) = rhs_specs.into_iter().next() {
                        (nd, Some(nls))
                    } else {
                        return Err(rc_err(198, "invalid target dimension in collect remap"));
                    }
                } else {
                    (strip_quotes(rhs_str).trim().to_string(), None)
                };
                let mut name_override: Option<String> = None;
                let mut fortags: Option<Vec<(String, Vec<String>)>> = None;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(ft) = parse_paren_option_balanced(&opt, &["fortags", "fortag"]) {
                        fortags = Some(parse_fortags_spec(ft));
                    }
                }
                let (cname, k_remapped) = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    let mut remapped = 0usize;
                    let mut added: Vec<String> = Vec::new();
                    let mut copied_labels: Vec<(String, String)> = Vec::new();
                    for it in &mut coll.items {
                        let tag_ok = match fortags {
                            Some(ref ft) => item_matches_fortags(&it.tags, ft),
                            None => true,
                        };
                        if !tag_ok {
                            continue;
                        }
                        if let Some(cur_lv) = it.tags.get(&old_dim).cloned() {
                            let matched_pos = match &old_levels_opt {
                                Some(ols) => ols.iter().position(|x| x == &cur_lv),
                                None => Some(0),
                            };
                            if let Some(pos) = matched_pos {
                                let mapped = match &new_levels_opt {
                                    Some(nls) if nls.len() == 1 => nls[0].clone(),
                                    Some(nls) if pos < nls.len() => nls[pos].clone(),
                                    _ => cur_lv.clone(),
                                };
                                if let Some(lbl) = coll.level_labels.get(&(old_dim.clone(), cur_lv)) {
                                    copied_labels.push((mapped.clone(), lbl.clone()));
                                }
                                if old_dim != new_dim {
                                    it.tags.remove(&old_dim);
                                }
                                it.tags.insert(new_dim.clone(), mapped.clone());
                                if new_dim == "result" {
                                    it.result_kind = mapped.clone();
                                }
                                added.push(mapped);
                                remapped += 1;
                            }
                        }
                    }
                    for nl in added {
                        coll.ensure_dim_level(&new_dim, &nl);
                    }
                    for (lv, lbl) in copied_labels {
                        coll.level_labels
                            .entry((new_dim.clone(), lv))
                            .or_insert(lbl);
                    }
                    let active: std::collections::HashSet<String> = coll
                        .items
                        .iter()
                        .filter_map(|it| it.tags.get(&old_dim).cloned())
                        .collect();
                    if let Some(list) = coll.dim_order.get_mut(&old_dim) {
                        list.retain(|lv| active.contains(lv));
                    }
                    Ok::<_, String>((coll.name.clone(), remapped))
                }?;
                if !quiet {
                    println!("({k_remapped} items remapped in collection {cname})");
                }
                self.set_s_results_pairs(&[
                    ("collection", cname),
                    ("k_remapped", k_remapped.to_string()),
                ]);
                Ok(())
            }
            "combine" => {
                let (main, opts) = split_comma(after_sub);
                let Some(eq_pos) = find_top_level_char(main, '=') else {
                    return Err(rc_err(198, "collect combine requires '='"));
                };
                let new_name = strip_quotes(main[..eq_pos].trim()).trim().to_string();
                let src_names: Vec<String> = main[eq_pos + 1..]
                    .split_whitespace()
                    .map(|s| strip_quotes(s).trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                if new_name.is_empty() || src_names.is_empty() {
                    return Err(rc_err(198, "collect combine requires a new name and source collections"));
                }
                let mut replace = false;
                let mut layout_right = false;
                let mut style_right = false;
                for opt in split_option_tokens(opts) {
                    if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if let Some(l) = parse_paren_option(&opt, &["layout"]) {
                        layout_right = l.trim().eq_ignore_ascii_case("right");
                    } else if let Some(s) = parse_paren_option(&opt, &["style"]) {
                        style_right = s.trim().eq_ignore_ascii_case("right");
                    }
                }
                {
                    let st = &mut self.collections;
                    for sn in &src_names {
                        if !st.collections.contains_key(sn) {
                            return Err(rc_err(111, format!("collection {sn} not found")));
                        }
                    }
                    if st.collections.contains_key(&new_name) && !replace {
                        return Err(rc_err(110, format!("collection {new_name} already defined")));
                    }
                    let layout_src = if layout_right {
                        st.collections.get(src_names.last().unwrap()).unwrap().clone()
                    } else {
                        st.collections.get(&src_names[0]).unwrap().clone()
                    };
                    let style_src = if style_right {
                        st.collections.get(src_names.last().unwrap()).unwrap().clone()
                    } else {
                        st.collections.get(&src_names[0]).unwrap().clone()
                    };
                    let mut combined = style_src;
                    combined.name = new_name.clone();
                    combined.items.clear();
                    combined.dim_order.clear();
                    combined.layout_rows = layout_src.layout_rows;
                    combined.layout_cols = layout_src.layout_cols;
                    combined.layout_tabs = layout_src.layout_tabs;
                    combined.raw_rowspec = layout_src.raw_rowspec;
                    combined.raw_colspec = layout_src.raw_colspec;
                    combined.raw_tabspec = layout_src.raw_tabspec;
                    for sn in &src_names {
                        let sc = st.collections.get(sn).unwrap().clone();
                        for (d, lvs) in sc.dim_order {
                            for lv in lvs {
                                combined.ensure_dim_level(&d, &lv);
                            }
                        }
                        for (k, v) in sc.dim_labels {
                            combined.dim_labels.entry(k).or_insert(v);
                        }
                        for (k, v) in sc.level_labels {
                            combined.level_labels.entry(k).or_insert(v);
                        }
                        for (k, v) in sc.base_colnames {
                            combined.base_colnames.entry(k).or_insert(v);
                        }
                        for (k, v) in sc.composites {
                            combined.composites.entry(k).or_insert(v);
                        }
                        for it in sc.items {
                            combined.upsert_item(it);
                        }
                    }
                    st.collections.insert(new_name.clone(), combined);
                    st.current = new_name.clone();
                    Ok::<(), String>(())
                }?;
                self.set_s_results_pairs(&[
                    ("current", new_name.clone()),
                    ("collection", new_name),
                    ("collections", src_names.join(" ")),
                ]);
                Ok(())
            }
            "composite" => {
                let (csub_raw, crest) = split_subcmd(after_sub.trim());
                let csub = csub_raw.to_ascii_lowercase();
                let (main, opts) = split_comma(crest);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override: Option<String> = None;
                let mut delim = " ".to_string();
                let mut trim = false;
                let mut override_style = false;
                for opt in &opt_tokens {
                    let low = opt.to_ascii_lowercase();
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(d) = parse_paren_option(opt, &["delimiter"]) {
                        delim = strip_quotes(&d).to_string();
                    } else if low == "trim" {
                        trim = true;
                    } else if low == "override" {
                        override_style = true;
                    }
                }
                let cname = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    match csub.as_str() {
                        "define" => {
                            let Some(eq_pos) = find_top_level_char(main, '=') else {
                                return Err(rc_err(198, "collect composite define requires '='"));
                            };
                            let comp_name = strip_quotes(main[..eq_pos].trim()).trim().to_string();
                            let elements: Vec<String> = main[eq_pos + 1..]
                                .split_whitespace()
                                .map(|s| strip_quotes(s).to_string())
                                .filter(|s| !s.is_empty())
                                .collect();
                            coll.composites.insert(
                                comp_name.clone(),
                                CompositeDef {
                                    elements,
                                    delimiter: delim,
                                    trim,
                                    override_style,
                                },
                            );
                            coll.ensure_dim_level("result", &comp_name);
                        }
                        "drop" => {
                            let comp_name = strip_quotes(split_word(main.trim()).0).trim().to_string();
                            coll.composites.remove(&comp_name);
                            if let Some(list) = coll.dim_order.get_mut("result") {
                                list.retain(|x| x != &comp_name);
                            }
                        }
                        "list" | "query" => {}
                        other => {
                            return Err(rc_err(
                                198,
                                format!("unknown collect composite subcommand '{other}'"),
                            ));
                        }
                    }
                    Ok::<_, String>(coll.name.clone())
                }?;
                self.set_s_results_pairs(&[("collection", cname)]);
                Ok(())
            }
            "stars" => {
                let (main, opts) = split_comma(after_sub);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override: Option<String> = None;
                let mut attach: Vec<String> = Vec::new();
                let mut dimension = false;
                let mut shownote = false;
                let mut clear = false;
                for opt in &opt_tokens {
                    let low = opt.to_ascii_lowercase();
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if let Some(a) = parse_paren_option(opt, &["attach"]) {
                        attach.extend(
                            a.split_whitespace()
                                .map(|s| strip_quotes(s).to_string())
                                .filter(|s| !s.is_empty()),
                        );
                    } else if low == "dimension" || low == "dim" {
                        dimension = true;
                    } else if low == "shownote" {
                        shownote = true;
                    } else if low == "clear" {
                        clear = true;
                    }
                }
                let mut s_pairs: Vec<(String, String)> = Vec::new();
                let cname = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    if clear {
                        coll.stars_spec = None;
                        coll.items.retain(|it| it.tags.get("result").map(String::as_str) != Some("stars"));
                        if let Some(list) = coll.dim_order.get_mut("result") {
                            list.retain(|x| x != "stars");
                        }
                        Ok::<_, String>(coll.name.clone())
                    } else if main.trim().is_empty() && shownote {
                        if let Some(ref mut spec) = coll.stars_spec {
                            spec.shownote = true;
                            let note_txt = build_stars_note(&spec.thresholds);
                            if !note_txt.is_empty() {
                                coll.notes.push(NoteEntry {
                                    text: note_txt,
                                    fortags: None,
                                });
                            }
                        }
                        Ok::<_, String>(coll.name.clone())
                    } else {
                        let toks = split_quoted_tokens(main);
                        let mut p_results = Vec::new();
                        let mut idx = 0usize;
                        while idx < toks.len() && toks[idx].trim().parse::<f64>().is_err() {
                            p_results.push(strip_quotes(&toks[idx]).to_string());
                            idx += 1;
                        }
                        let mut thresholds: Vec<(f64, String)> = Vec::new();
                        while idx + 1 < toks.len() {
                            if let Ok(v) = toks[idx].trim().parse::<f64>() {
                                let lbl = strip_stata_quotes(&toks[idx + 1]);
                                thresholds.push((v, lbl));
                                idx += 2;
                            } else {
                                break;
                            }
                        }
                        thresholds.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
                        for (k, (v, l)) in thresholds.iter().enumerate() {
                            s_pairs.push((format!("value{}", k + 1), format!("{v}")));
                            s_pairs.push((format!("label{}", k + 1), l.trim().to_string()));
                        }
                        let spec = StarsSpec {
                            p_results: p_results.clone(),
                            thresholds: thresholds.clone(),
                        attach: attach.clone(),
                        dimension,
                        shownote,
                    };
                    // Compute star label for each distinct context containing a p-value result.
                    let mut star_items: Vec<(BTreeMap<String, String>, String, String)> = Vec::new();
                    for it in &coll.items {
                        if let Some(res) = it.tags.get("result") {
                            if p_results.iter().any(|pr| pr == res) && it.value.is_finite() {
                                let mut star_lbl = String::new();
                                for &(thr, ref lbl) in &thresholds {
                                    if (thr < 1.0 && it.value < thr) || (thr >= 1.0 && it.value <= thr) {
                                        star_lbl = lbl.clone();
                                        break;
                                    }
                                }
                                let mut ctx = it.tags.clone();
                                ctx.remove("result");
                                ctx.remove("stars");
                                star_items.push((ctx, res.clone(), star_lbl));
                            }
                        }
                    }
                    // Clear previous stars items.
                    coll.items
                        .retain(|it| it.tags.get("result").map(String::as_str) != Some("stars"));
                    if dimension {
                        coll.ensure_dim_level("stars", "value");
                        coll.ensure_dim_level("stars", "stars");
                        coll.header_styles
                            .entry("stars".to_string())
                            .or_default()
                            .level_mode = LevelDisplayMode::Hide;
                        for it in &mut coll.items {
                            if it.tags.contains_key("result") {
                                it.tags.insert("stars".to_string(), "value".to_string());
                            }
                        }
                        let paired = p_results.len() > 1 && attach.len() == p_results.len();
                        for (ctx, pres, slbl) in star_items {
                            for (ai, att) in attach.iter().enumerate() {
                                if paired && p_results[ai] != pres {
                                    continue;
                                }
                                let mut tags = ctx.clone();
                                tags.insert("result".to_string(), att.clone());
                                tags.insert("stars".to_string(), "stars".to_string());
                                coll.upsert_item(CollectionItem {
                                    tags,
                                    value: f64::NAN,
                                    str_value: Some(slbl.clone()),
                                    is_zero_count: false,
                                    result_kind: "stars".to_string(),
                                });
                            }
                        }
                    } else {
                        coll.ensure_dim_level("result", "stars");
                        coll.set_level_label("result", "stars", "stars".to_string());
                        for (ctx, _pres, slbl) in star_items {
                            let mut tags = ctx;
                            tags.insert("result".to_string(), "stars".to_string());
                            coll.upsert_item(CollectionItem {
                                tags,
                                value: f64::NAN,
                                str_value: Some(slbl),
                                is_zero_count: false,
                                result_kind: "stars".to_string(),
                            });
                        }
                    }
                    if shownote {
                        let note_txt = build_stars_note(&thresholds);
                        if !note_txt.is_empty() {
                            coll.notes.push(NoteEntry {
                                text: note_txt,
                                fortags: None,
                            });
                        }
                    }
                    coll.stars_spec = Some(spec);
                    Ok::<_, String>(coll.name.clone())
                    }
                }?;
                self.s_results.clear();
                self.s_results.insert("collection".to_string(), Cell::String(cname));
                for (k, v) in s_pairs {
                    self.s_results.insert(k, Cell::String(v));
                }
                Ok(())
            }
            "notes" => {
                let (main, opts) = split_comma(after_sub);
                let opt_tokens = split_option_tokens(opts);
                let mut name_override: Option<String> = None;
                let mut clear = false;
                let mut fortags: Option<Vec<(String, Vec<String>)>> = None;
                for opt in &opt_tokens {
                    if let Some(n) = parse_paren_option(opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if opt.eq_ignore_ascii_case("clear") {
                        clear = true;
                    } else if let Some(ft) = parse_paren_option_balanced(opt, &["fortags", "fortag"]) {
                        fortags = Some(parse_fortags_spec(ft));
                    }
                }
                let trimmed = main.trim();
                let (pos_opt, text_raw) = if let Some(colon) = find_top_level_char(trimmed, ':') {
                    let p_str = trimmed[..colon].trim();
                    let pos = if p_str.is_empty() {
                        None
                    } else {
                        p_str.parse::<usize>().ok()
                    };
                    (Some(pos), trimmed[colon + 1..].trim())
                } else {
                    (None, trimmed)
                };
                let cname = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    if clear {
                        if let Some(Some(k)) = pos_opt {
                            if k >= 1 && k <= coll.notes.len() {
                                coll.notes.remove(k - 1);
                            }
                        } else {
                            coll.notes.clear();
                        }
                    } else if !text_raw.is_empty() {
                        let txt = strip_stata_quotes(text_raw);
                        let entry = NoteEntry { text: txt, fortags };
                        match pos_opt {
                            Some(Some(0)) => coll.notes.insert(0, entry),
                            Some(Some(k)) => {
                                let idx = k.min(coll.notes.len());
                                coll.notes.insert(idx, entry);
                            }
                            _ => coll.notes.push(entry),
                        }
                    }
                    Ok::<_, String>(coll.name.clone())
                }?;
                self.set_s_results_pairs(&[("collection", cname)]);
                Ok(())
            }
            "title" => {
                let (main, opts) = split_comma(after_sub);
                let mut name_override: Option<String> = None;
                let mut clear = false;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if opt.eq_ignore_ascii_case("clear") {
                        clear = true;
                    }
                }
                let cname = {
                    let st = &mut self.collections;
                    let target = name_override.unwrap_or_else(|| st.current.clone());
                    let Some(coll) = st.collections.get_mut(&target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    if clear {
                        coll.title = None;
                    } else {
                        coll.title = Some(strip_stata_quotes(main.trim()));
                    }
                    Ok::<_, String>(coll.name.clone())
                }?;
                self.set_s_results_pairs(&[("collection", cname)]);
                Ok(())
            }
            "save" => {
                let (main, opts) = split_comma(after_sub);
                let mut name_override: Option<String> = None;
                let mut replace = false;
                for opt in split_option_tokens(opts) {
                    if let Some(n) = parse_paren_option(&opt, &["name"]) {
                        name_override = Some(strip_quotes(n.trim()).to_string());
                    } else if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    }
                }
                let (cname, json_text) = {
                    let st = &self.collections;
                    let target = name_override.as_deref().unwrap_or(&st.current);
                    let Some(coll) = st.collections.get(target) else {
                        return Err(rc_err(111, format!("collection {target} not found")));
                    };
                    Ok::<_, String>((coll.name.clone(), serialize_collection_json(coll)))
                }?;
                let mut fname = strip_quotes(main.trim()).trim().to_string();
                if fname.is_empty() {
                    fname = format!("{cname}.stjson");
                } else if !fname.to_ascii_lowercase().ends_with(".stjson") {
                    fname.push_str(".stjson");
                }
                let path = self.resolve_path(&fname)?;
                if path.exists() && !replace {
                    return Err(rc_err(602, format!("file {fname} already exists")));
                }
                write_stjson_atomic(&path, &fname, &json_text)?;
                if !quiet {
                    println!("(collection {cname} saved to file {fname})");
                }
                self.set_s_results_pairs(&[("collection", cname), ("filename", fname)]);
                Ok(())
            }
            "use" => {
                let (main, opts) = split_comma(after_sub);
                let mut replace = false;
                for opt in split_option_tokens(opts) {
                    if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if !opt.trim().is_empty() {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let toks = split_quoted_tokens(main);
                if toks.is_empty() {
                    return Err(rc_err(198, "collect use requires a filename"));
                }
                let (rename_to, raw_fname) = if toks.len() >= 2 {
                    (
                        Some(strip_quotes(&toks[0]).trim().to_string()),
                        strip_quotes(&toks[1]).trim().to_string(),
                    )
                } else {
                    (None, strip_quotes(&toks[0]).trim().to_string())
                };
                let mut fname = raw_fname;
                if !fname.to_ascii_lowercase().ends_with(".stjson") {
                    fname.push_str(".stjson");
                }
                let path = self.resolve_path(&fname)?;
                let content = std::fs::read_to_string(&path)
                    .map_err(|e| rc_err(601, format!("file {fname} not found: {e}")))?;
                let mut coll = deserialize_collection_json(&content)?;
                if let Some(nn) = rename_to {
                    coll.name = nn;
                }
                let cname = coll.name.clone();
                {
                    let st = &mut self.collections;
                    if !replace
                        && st
                            .collections
                            .get(&cname)
                            .is_some_and(|c| !c.is_empty_collection())
                    {
                        return Err(rc_err(110, format!("collection {cname} already exists")));
                    }
                    st.collections.insert(cname.clone(), coll);
                    st.current = cname.clone();
                    Ok::<_, String>(())
                }?;
                if !quiet {
                    println!("(collection {cname} read from file {fname})");
                }
                self.set_s_results_pairs(&[
                    ("current", cname.clone()),
                    ("collection", cname),
                    ("filename", fname),
                ]);
                Ok(())
            }
            "" => Err(rc_err(198, "collect requires a subcommand")),
            other => Err(rc_err(
                198,
                format!("unknown collect subcommand '{other}'"),
            )),
        }
    }
}

enum CollectExp {
    Named { alias: String, expr: String },
    EstStat(String),
    Bare(String),
}

fn parse_collect_explist(spec: &str) -> Vec<CollectExp> {
    let mut out = Vec::new();
    let trimmed = spec.trim();
    if trimmed.is_empty() {
        return out;
    }
    // Split on whitespace outside parens/brackets/quotes.
    let mut toks = Vec::new();
    let mut cur = String::new();
    let mut paren = 0usize;
    let mut bracket = 0usize;
    let mut in_quote = false;
    for ch in trimmed.chars() {
        match ch {
            '"' => {
                in_quote = !in_quote;
                cur.push(ch);
            }
            '(' if !in_quote => {
                paren += 1;
                cur.push(ch);
            }
            ')' if !in_quote => {
                paren = paren.saturating_sub(1);
                cur.push(ch);
            }
            '[' if !in_quote => {
                bracket += 1;
                cur.push(ch);
            }
            ']' if !in_quote => {
                bracket = bracket.saturating_sub(1);
                cur.push(ch);
            }
            c if c.is_whitespace() && !in_quote && paren == 0 && bracket == 0 => {
                if !cur.is_empty() {
                    toks.push(std::mem::take(&mut cur));
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.is_empty() {
        toks.push(cur);
    }

    // Rejoin `alias = expr` if split by whitespace around `=`.
    let mut i = 0;
    while i < toks.len() {
        let t = &toks[i];
        if let Some(eq) = t.find('=') {
            let alias = t[..eq].trim().to_string();
            let rhs = t[eq + 1..].trim().to_string();
            if !rhs.is_empty() {
                out.push(CollectExp::Named { alias, expr: rhs });
                i += 1;
            } else if i + 1 < toks.len() {
                out.push(CollectExp::Named {
                    alias,
                    expr: toks[i + 1].clone(),
                });
                i += 2;
            } else {
                i += 1;
            }
        } else if i + 1 < toks.len() && toks[i + 1] == "=" && i + 2 < toks.len() {
            out.push(CollectExp::Named {
                alias: t.clone(),
                expr: toks[i + 2].clone(),
            });
            i += 3;
        } else if matches!(
            t.as_str(),
            "_r_b" | "_r_se" | "_r_z" | "_r_t" | "_r_p" | "_r_lb" | "_r_ub" | "_r_ci" | "_r_df"
        ) {
            out.push(CollectExp::EstStat(t.clone()));
            i += 1;
        } else {
            out.push(CollectExp::Bare(t.clone()));
            i += 1;
        }
    }
    out
}

fn parse_paren_option_balanced<'a>(opt: &'a str, names: &[&str]) -> Option<&'a str> {
    let open = opt.find('(')?;
    let prefix = opt[..open].trim().to_ascii_lowercase();
    if !names.iter().any(|n| prefix == *n) {
        return None;
    }
    let bytes = opt.as_bytes();
    let mut depth = 0usize;
    let mut in_bracket = 0usize;
    for (idx, &b) in bytes.iter().enumerate().skip(open) {
        match b {
            b'[' => in_bracket += 1,
            b']' => in_bracket = in_bracket.saturating_sub(1),
            b'(' if in_bracket == 0 => depth += 1,
            b')' if in_bracket == 0 => {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    return Some(&opt[open + 1..idx]);
                }
            }
            _ => {}
        }
    }
    opt.strip_suffix(')').map(|s| &s[open + 1..])
}

fn parse_collect_tags(spec: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let chars: Vec<char> = spec.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        let dim_start = i;
        while i < chars.len() && chars[i] != '[' && !chars[i].is_whitespace() {
            i += 1;
        }
        let dim: String = chars[dim_start..i].iter().collect();
        if i < chars.len() && chars[i] == '[' {
            i += 1;
            let val_start = i;
            let mut bdepth = 1usize;
            while i < chars.len() && bdepth > 0 {
                if chars[i] == '[' {
                    bdepth += 1;
                } else if chars[i] == ']' {
                    bdepth -= 1;
                }
                if bdepth > 0 {
                    i += 1;
                }
            }
            let val: String = chars[val_start..i].iter().collect();
            if i < chars.len() && chars[i] == ']' {
                i += 1;
            }
            let dim = dim.trim().to_string();
            let val = strip_quotes(val.trim()).to_string();
            if !dim.is_empty() && !val.is_empty() {
                out.push((dim, val));
            }
        }
    }
    out
}

fn strip_stata_quotes(raw: &str) -> String {
    let t = raw.trim();
    if t.starts_with("`\"") && t.ends_with("\"'") && t.len() >= 4 {
        return t[2..t.len() - 2].to_string();
    }
    if t.starts_with('"') && t.ends_with('"') && t.len() >= 2 {
        return t[1..t.len() - 1].to_string();
    }
    t.to_string()
}

fn parse_fortags_spec(spec: &str) -> Vec<(String, Vec<String>)> {
    let mut out = Vec::new();
    let chars: Vec<char> = spec.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        let dim_start = i;
        while i < chars.len() && chars[i] != '[' && !chars[i].is_whitespace() {
            i += 1;
        }
        let dim: String = chars[dim_start..i].iter().collect();
        if i < chars.len() && chars[i] == '[' {
            i += 1;
            let val_start = i;
            let mut bdepth = 1usize;
            while i < chars.len() && bdepth > 0 {
                if chars[i] == '[' {
                    bdepth += 1;
                } else if chars[i] == ']' {
                    bdepth -= 1;
                }
                if bdepth > 0 {
                    i += 1;
                }
            }
            let inner: String = chars[val_start..i].iter().collect();
            if i < chars.len() && chars[i] == ']' {
                i += 1;
            }
            let levels: Vec<String> = inner
                .split_whitespace()
                .map(|s| strip_quotes(s).to_string())
                .filter(|s| !s.is_empty())
                .collect();
            let dim = dim.trim().to_string();
            if !dim.is_empty() && !levels.is_empty() {
                out.push((dim, levels));
            }
        }
    }
    out
}

fn item_matches_fortags(tags: &BTreeMap<String, String>, req: &[(String, Vec<String>)]) -> bool {
    req.iter()
        .all(|(dim, allowed)| tags.get(dim).is_some_and(|v| allowed.iter().any(|a| a == v)))
}

fn parse_recode_rules(spec: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let toks: Vec<&str> = spec.split_whitespace().collect();
    let mut i = 0;
    while i < toks.len() {
        let t = toks[i];
        if let Some(eq) = t.find('=') {
            let old = strip_quotes(t[..eq].trim()).to_string();
            let rhs = t[eq + 1..].trim();
            if !rhs.is_empty() {
                out.push((old, strip_quotes(rhs).to_string()));
                i += 1;
            } else if i + 1 < toks.len() {
                out.push((old, strip_quotes(toks[i + 1]).to_string()));
                i += 2;
            } else {
                i += 1;
            }
        } else if i + 1 < toks.len() && toks[i + 1] == "=" && i + 2 < toks.len() {
            out.push((
                strip_quotes(t).to_string(),
                strip_quotes(toks[i + 2]).to_string(),
            ));
            i += 3;
        } else {
            i += 1;
        }
    }
    out
}

fn build_stars_note(thresholds: &[(f64, String)]) -> String {
    let mut parts = Vec::new();
    for (v, lbl) in thresholds {
        if *v >= 1.0 {
            continue;
        }
        let trim_lbl = lbl.trim();
        if trim_lbl.is_empty() {
            continue;
        }
        let raw_v = format!("{v}");
        let v_str = raw_v.strip_prefix("0.").map(|s| format!(".{s}")).unwrap_or(raw_v);
        parts.push(format!("{trim_lbl} p<{v_str}"));
    }
    parts.join(", ")
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn escape_md_cell(s: &str) -> String {
    s.replace('\\', "\\\\")
        .replace('|', "\\|")
        .replace('\r', "")
        .replace('\n', " ")
}

fn check_no_dest_symlink(path: &Path, fname: &str) -> Result<(), String> {
    if let Ok(meta) = std::fs::symlink_metadata(path) {
        if meta.file_type().is_symlink() {
            return Err(rc_err(603, format!("refusing to write through symlink: {fname}")));
        }
    }
    Ok(())
}

fn create_temp_sibling(path: &Path, fname: &str, ext: &str) -> Result<std::path::PathBuf, String> {
    check_no_dest_symlink(path, fname)?;
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let pid = std::process::id();
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    for attempt in 0..1000u32 {
        let candidate = if ext.is_empty() {
            parent.join(format!(".dodo_tmp_{pid}_{stamp}_{attempt}"))
        } else {
            parent.join(format!(".dodo_tmp_{pid}_{stamp}_{attempt}.{ext}"))
        };
        if let Ok(f) = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&candidate)
        {
            drop(f);
            return Ok(candidate);
        }
    }
    Err(rc_err(603, format!("could not create temporary file for {fname}")))
}

fn write_bytes_atomic(path: &Path, fname: &str, bytes: &[u8]) -> Result<(), String> {
    use std::io::Write;
    check_no_dest_symlink(path, fname)?;
    let tmp = create_temp_sibling(path, fname, "")?;
    let res = std::fs::OpenOptions::new()
        .write(true)
        .truncate(true)
        .open(&tmp)
        .and_then(|mut f| {
            f.write_all(bytes)?;
            f.sync_all()
        });
    if let Err(e) = res {
        let _ = std::fs::remove_file(&tmp);
        return Err(rc_err(603, format!("could not write {fname}: {e}")));
    }
    if let Err(e) = check_no_dest_symlink(path, fname) {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    std::fs::rename(&tmp, path).map_err(|e| {
        let _ = std::fs::remove_file(&tmp);
        rc_err(603, format!("could not write {fname}: {e}"))
    })
}

fn write_stjson_atomic(path: &Path, fname: &str, json_text: &str) -> Result<(), String> {
    write_bytes_atomic(path, fname, json_text.as_bytes())
}

fn apply_loaded_style(
    dst: &mut Collection,
    src: &Collection,
    include_layout: bool,
    replace_styles: bool,
) {
    let src_has_cell_style = src.has_collect_cell_style
        || src.global_nformat.is_some()
        || !src.dim_level_nformat.is_empty()
        || !src.cell_rules.is_empty();
    if replace_styles {
        dst.style_name = src.style_name.clone();
        dst.has_collect_cell_style = src_has_cell_style;
        dst.global_nformat = src.global_nformat.clone();
        dst.global_sformat = src.global_sformat.clone();
        dst.global_cidelimiter = src.global_cidelimiter.clone();
        dst.global_minimum = src.global_minimum;
        dst.dim_level_nformat = src.dim_level_nformat.clone();
        dst.dim_level_sformat = src.dim_level_sformat.clone();
        dst.dim_level_cidelimiter = src.dim_level_cidelimiter.clone();
        dst.dim_level_minimum = src.dim_level_minimum.clone();
        dst.dim_level_halign = src.dim_level_halign.clone();
        dst.cell_rules = src.cell_rules.clone();
        dst.header_styles = src.header_styles.clone();
        dst.dim_level_header_hide = src.dim_level_header_hide.clone();
        dst.dim_level_header_show = src.dim_level_header_show.clone();
        dst.header_title_mode = src.header_title_mode.clone();
        dst.fvlevels_hide = src.fvlevels_hide;
        dst.row_stack = src.row_stack;
        dst.row_split = src.row_split;
        dst.row_nobinder = src.row_nobinder;
        dst.row_titles_stack = src.row_titles_stack;
        dst.row_delimiter = src.row_delimiter.clone();
        dst.row_binder = src.row_binder.clone();
        dst.table_dimdelimiter = src.table_dimdelimiter.clone();
        dst.showbase = src.showbase;
        dst.showempty = src.showempty;
        dst.showomit = src.showomit;
        dst.cons_first = src.cons_first;
        dst.col_dups = src.col_dups.clone();
        dst.col_delimiter = src.col_delimiter.clone();
        dst.col_binder = src.col_binder.clone();
        dst.col_extraspace = src.col_extraspace;
        dst.html_useth = src.html_useth;
        dst.html_bcollapse = src.html_bcollapse;
        dst.tex_centering = src.tex_centering;
        dst.tex_begintable = src.tex_begintable;
        dst.smcl_wrapnotes = src.smcl_wrapnotes;
        dst.txt_wrapnotes = src.txt_wrapnotes;
        dst.putdocx_width = src.putdocx_width.clone();
        dst.putdocx_halign = src.putdocx_halign.clone();
        dst.putdocx_layout = src.putdocx_layout.clone();
        dst.putpdf_width = src.putpdf_width.clone();
        dst.putpdf_halign = src.putpdf_halign.clone();
        dst.notes_bold = src.notes_bold;
        dst.notes_latex = src.notes_latex.clone();
        dst.title_bold = src.title_bold;
        dst.title_latex = src.title_latex.clone();
    } else {
        let def = Collection::new(String::new());
        if src.style_name.is_some() {
            dst.style_name = src.style_name.clone();
        }
        dst.has_collect_cell_style = dst.has_collect_cell_style || src_has_cell_style;
        if let Some(ref v) = src.global_nformat {
            dst.global_nformat = Some(v.clone());
        }
        if let Some(ref v) = src.global_sformat {
            dst.global_sformat = Some(v.clone());
        }
        if let Some(ref v) = src.global_cidelimiter {
            dst.global_cidelimiter = Some(v.clone());
        }
        if let Some(v) = src.global_minimum {
            dst.global_minimum = Some(v);
        }
        dst.dim_level_nformat.extend(src.dim_level_nformat.clone());
        dst.dim_level_sformat.extend(src.dim_level_sformat.clone());
        dst.dim_level_cidelimiter
            .extend(src.dim_level_cidelimiter.clone());
        dst.dim_level_minimum.extend(src.dim_level_minimum.clone());
        dst.dim_level_halign.extend(src.dim_level_halign.clone());
        for rule in &src.cell_rules {
            if !dst.cell_rules.contains(rule) {
                dst.cell_rules.push(rule.clone());
            }
        }
        dst.header_styles.extend(src.header_styles.clone());
        dst.dim_level_header_hide
            .extend(src.dim_level_header_hide.clone());
        dst.dim_level_header_show
            .extend(src.dim_level_header_show.clone());
        dst.header_title_mode.extend(src.header_title_mode.clone());
        if src.fvlevels_hide != def.fvlevels_hide {
            dst.fvlevels_hide = src.fvlevels_hide;
        }
        if src.row_stack != def.row_stack {
            dst.row_stack = src.row_stack;
        }
        if src.row_split != def.row_split {
            dst.row_split = src.row_split;
        }
        if src.row_nobinder != def.row_nobinder {
            dst.row_nobinder = src.row_nobinder;
        }
        if src.row_titles_stack != def.row_titles_stack {
            dst.row_titles_stack = src.row_titles_stack;
        }
        if src.row_delimiter.is_some() {
            dst.row_delimiter = src.row_delimiter.clone();
        }
        if src.row_binder.is_some() {
            dst.row_binder = src.row_binder.clone();
        }
        if src.table_dimdelimiter != def.table_dimdelimiter {
            dst.table_dimdelimiter = src.table_dimdelimiter.clone();
        }
        if src.showbase != def.showbase {
            dst.showbase = src.showbase;
        }
        if src.showempty != def.showempty {
            dst.showempty = src.showempty;
        }
        if src.showomit != def.showomit {
            dst.showomit = src.showomit;
        }
        if src.cons_first != def.cons_first {
            dst.cons_first = src.cons_first;
        }
        if src.col_dups != def.col_dups {
            dst.col_dups = src.col_dups.clone();
        }
        if src.col_delimiter.is_some() {
            dst.col_delimiter = src.col_delimiter.clone();
        }
        if src.col_binder.is_some() {
            dst.col_binder = src.col_binder.clone();
        }
        if src.col_extraspace != def.col_extraspace {
            dst.col_extraspace = src.col_extraspace;
        }
        if src.html_useth != def.html_useth {
            dst.html_useth = src.html_useth;
        }
        if src.html_bcollapse != def.html_bcollapse {
            dst.html_bcollapse = src.html_bcollapse;
        }
        if src.tex_centering != def.tex_centering {
            dst.tex_centering = src.tex_centering;
        }
        if src.tex_begintable != def.tex_begintable {
            dst.tex_begintable = src.tex_begintable;
        }
        if src.smcl_wrapnotes != def.smcl_wrapnotes {
            dst.smcl_wrapnotes = src.smcl_wrapnotes;
        }
        if src.txt_wrapnotes != def.txt_wrapnotes {
            dst.txt_wrapnotes = src.txt_wrapnotes;
        }
        if src.putdocx_width != def.putdocx_width {
            dst.putdocx_width = src.putdocx_width.clone();
        }
        if src.putdocx_halign != def.putdocx_halign {
            dst.putdocx_halign = src.putdocx_halign.clone();
        }
        if src.putdocx_layout != def.putdocx_layout {
            dst.putdocx_layout = src.putdocx_layout.clone();
        }
        if src.putpdf_width != def.putpdf_width {
            dst.putpdf_width = src.putpdf_width.clone();
        }
        if src.putpdf_halign != def.putpdf_halign {
            dst.putpdf_halign = src.putpdf_halign.clone();
        }
        if src.notes_bold != def.notes_bold {
            dst.notes_bold = src.notes_bold;
        }
        if src.notes_latex.is_some() {
            dst.notes_latex = src.notes_latex.clone();
        }
        if src.title_bold != def.title_bold {
            dst.title_bold = src.title_bold;
        }
        if src.title_latex.is_some() {
            dst.title_latex = src.title_latex.clone();
        }
    }
    // Never wipe existing composites or stars_spec when the style file lacks them,
    // and never overwrite data-derived autolevels from a style file.
    for (k, v) in &src.composites {
        dst.composites.insert(k.clone(), v.clone());
    }
    if let Some(ref sp) = src.stars_spec {
        dst.stars_spec = Some(sp.clone());
    }
    if include_layout {
        if !src.raw_rowspec.is_empty() {
            dst.raw_rowspec = src.raw_rowspec.clone();
            dst.layout_rows = parse_collect_layout_spec(&src.raw_rowspec);
        }
        if !src.raw_colspec.is_empty() {
            dst.raw_colspec = src.raw_colspec.clone();
            dst.layout_cols = parse_collect_layout_spec(&src.raw_colspec);
        }
        if !src.raw_tabspec.is_empty() {
            dst.raw_tabspec = src.raw_tabspec.clone();
            dst.layout_tabs = parse_collect_layout_spec(&src.raw_tabspec);
        }
    }
}

fn json_opt_str(v: Option<&str>) -> String {
    v.map(json_escape).unwrap_or_else(|| "null".to_string())
}

fn json_opt_f64(v: Option<f64>) -> String {
    v.filter(|x| x.is_finite())
        .map(|x| format!("{x}"))
        .unwrap_or_else(|| "null".to_string())
}

fn json_pair_map(map: &HashMap<(String, String), String>) -> String {
    let mut entries: Vec<(&(String, String), &String)> = map.iter().collect();
    entries.sort_by(|a, b| a.0.cmp(b.0));
    entries
        .into_iter()
        .map(|((d, l), v)| format!("[{}, {}, {}]", json_escape(d), json_escape(l), json_escape(v)))
        .collect::<Vec<_>>()
        .join(", ")
}

fn json_pair_f64_map(map: &HashMap<(String, String), f64>) -> String {
    let mut entries: Vec<(&(String, String), &f64)> = map.iter().collect();
    entries.sort_by(|a, b| a.0.cmp(b.0));
    entries
        .into_iter()
        .filter(|(_, v)| v.is_finite())
        .map(|((d, l), v)| format!("[{}, {}, {v}]", json_escape(d), json_escape(l)))
        .collect::<Vec<_>>()
        .join(", ")
}

fn json_pair_set(set: &std::collections::HashSet<(String, String)>) -> String {
    let mut entries: Vec<&(String, String)> = set.iter().collect();
    entries.sort();
    entries
        .into_iter()
        .map(|(d, l)| format!("[{}, {}]", json_escape(d), json_escape(l)))
        .collect::<Vec<_>>()
        .join(", ")
}

fn json_str_set(set: &std::collections::HashSet<String>) -> String {
    let mut entries: Vec<&String> = set.iter().collect();
    entries.sort();
    entries
        .into_iter()
        .map(|s| json_escape(s))
        .collect::<Vec<_>>()
        .join(", ")
}

fn json_str_map(map: &HashMap<String, String>) -> String {
    let mut entries: Vec<(&String, &String)> = map.iter().collect();
    entries.sort_by(|a, b| a.0.cmp(b.0));
    entries
        .into_iter()
        .map(|(k, v)| format!("{}: {}", json_escape(k), json_escape(v)))
        .collect::<Vec<_>>()
        .join(", ")
}

fn serialize_collection_json(coll: &Collection) -> String {
    let mut out = String::new();
    out.push_str("{\n");
    out.push_str(&format!("  \"name\": {},\n", json_escape(&coll.name)));
    out.push_str(&format!("  \"raw_rowspec\": {},\n", json_escape(&coll.raw_rowspec)));
    out.push_str(&format!("  \"raw_colspec\": {},\n", json_escape(&coll.raw_colspec)));
    out.push_str(&format!("  \"raw_tabspec\": {},\n", json_escape(&coll.raw_tabspec)));
    out.push_str(&format!("  \"style_name\": {},\n", json_opt_str(coll.style_name.as_deref())));
    out.push_str(&format!("  \"has_collect_cell_style\": {},\n", coll.has_collect_cell_style));
    out.push_str(&format!("  \"is_from_collect\": {},\n", coll.is_from_collect));
    out.push_str(&format!("  \"is_from_append\": {},\n", coll.is_from_append));
    out.push_str(&format!("  \"cmdset_counter\": {},\n", coll.cmdset_counter));
    out.push_str(&format!("  \"nototals\": {},\n", coll.nototals));
    out.push_str(&format!("  \"zerocounts\": {},\n", coll.zerocounts));
    let td_json = match &coll.totals_dims {
        Some(groups) => {
            let inner = groups
                .iter()
                .map(|g| {
                    let s = g.iter().map(|v| json_escape(v)).collect::<Vec<_>>().join(", ");
                    format!("[{s}]")
                })
                .collect::<Vec<_>>()
                .join(", ");
            format!("[{inner}]")
        }
        None => "null".to_string(),
    };
    out.push_str(&format!("  \"totals_dims\": {td_json},\n"));
    out.push_str(&format!("  \"var_labels\": {{{}}},\n", json_str_map(&coll.var_labels)));
    let etr_json = coll
        .extra_table_rows
        .iter()
        .map(|s| json_escape(s))
        .collect::<Vec<_>>()
        .join(", ");
    out.push_str(&format!("  \"extra_table_rows\": [{etr_json}],\n"));
    out.push_str(&format!("  \"global_nformat\": {},\n", json_opt_str(coll.global_nformat.as_deref())));
    out.push_str(&format!("  \"global_sformat\": {},\n", json_opt_str(coll.global_sformat.as_deref())));
    out.push_str(&format!("  \"global_cidelimiter\": {},\n", json_opt_str(coll.global_cidelimiter.as_deref())));
    out.push_str(&format!("  \"global_minimum\": {},\n", json_opt_f64(coll.global_minimum)));
    out.push_str(&format!("  \"dim_level_nformat\": [{}],\n", json_pair_map(&coll.dim_level_nformat)));
    out.push_str(&format!("  \"dim_level_sformat\": [{}],\n", json_pair_map(&coll.dim_level_sformat)));
    out.push_str(&format!("  \"dim_level_cidelimiter\": [{}],\n", json_pair_map(&coll.dim_level_cidelimiter)));
    out.push_str(&format!("  \"dim_level_minimum\": [{}],\n", json_pair_f64_map(&coll.dim_level_minimum)));
    out.push_str(&format!("  \"dim_level_halign\": [{}],\n", json_pair_map(&coll.dim_level_halign)));
    let rules_json = coll
        .cell_rules
        .iter()
        .map(|r| {
            let factors = r
                .factors
                .iter()
                .map(|(d, lvs)| {
                    let lv_s = lvs.iter().map(|l| json_escape(l)).collect::<Vec<_>>().join(", ");
                    format!("[{}, [{lv_s}]]", json_escape(d))
                })
                .collect::<Vec<_>>()
                .join(", ");
            let max_json = match &r.maximum {
                Some((mv, ml)) if mv.is_finite() => format!("[{mv}, {}]", json_escape(ml)),
                _ => "null".to_string(),
            };
            format!(
                "{{\"factors\": [{factors}], \"nformat\": {}, \"sformat\": {}, \"cidelimiter\": {}, \"minimum\": {}, \"maximum\": {max_json}}}",
                json_opt_str(r.nformat.as_deref()),
                json_opt_str(r.sformat.as_deref()),
                json_opt_str(r.cidelimiter.as_deref()),
                json_opt_f64(r.minimum),
            )
        })
        .collect::<Vec<_>>()
        .join(", ");
    out.push_str(&format!("  \"cell_rules\": [{rules_json}],\n"));
    let mut hs_entries: Vec<(&String, &HeaderStyle)> = coll.header_styles.iter().collect();
    hs_entries.sort_by(|a, b| a.0.cmp(b.0));
    let hs_json = hs_entries
        .into_iter()
        .map(|(d, hs)| {
            let lm = match hs.level_mode {
                LevelDisplayMode::Default => "default",
                LevelDisplayMode::Label => "label",
                LevelDisplayMode::Value => "value",
                LevelDisplayMode::Hide => "hide",
            };
            let st = match hs.show_title {
                Some(true) => "true",
                Some(false) => "false",
                None => "null",
            };
            format!("{}: {{\"level_mode\": {}, \"show_title\": {st}}}", json_escape(d), json_escape(lm))
        })
        .collect::<Vec<_>>()
        .join(", ");
    out.push_str(&format!("  \"header_styles\": {{{hs_json}}},\n"));
    out.push_str(&format!("  \"dim_level_header_hide\": [{}],\n", json_pair_set(&coll.dim_level_header_hide)));
    out.push_str(&format!("  \"dim_level_header_show\": [{}],\n", json_pair_set(&coll.dim_level_header_show)));
    out.push_str(&format!("  \"header_title_mode\": {{{}}},\n", json_str_map(&coll.header_title_mode)));
    out.push_str(&format!("  \"fvlevels_hide\": {},\n", coll.fvlevels_hide));
    let mut comp_entries: Vec<(&String, &CompositeDef)> = coll.composites.iter().collect();
    comp_entries.sort_by(|a, b| a.0.cmp(b.0));
    let comp_json = comp_entries
        .into_iter()
        .map(|(k, c)| {
            let els = c.elements.iter().map(|e| json_escape(e)).collect::<Vec<_>>().join(", ");
            format!(
                "{}: {{\"elements\": [{els}], \"delimiter\": {}, \"trim\": {}, \"override_style\": {}}}",
                json_escape(k),
                json_escape(&c.delimiter),
                c.trim,
                c.override_style
            )
        })
        .collect::<Vec<_>>()
        .join(", ");
    out.push_str(&format!("  \"composites\": {{{comp_json}}},\n"));
    let stars_json = match &coll.stars_spec {
        Some(sp) => {
            let pr = sp.p_results.iter().map(|s| json_escape(s)).collect::<Vec<_>>().join(", ");
            let th = sp
                .thresholds
                .iter()
                .filter(|(v, _)| v.is_finite())
                .map(|(v, l)| format!("[{v}, {}]", json_escape(l)))
                .collect::<Vec<_>>()
                .join(", ");
            let at = sp.attach.iter().map(|s| json_escape(s)).collect::<Vec<_>>().join(", ");
            format!(
                "{{\"p_results\": [{pr}], \"thresholds\": [{th}], \"attach\": [{at}], \"dimension\": {}, \"shownote\": {}}}",
                sp.dimension, sp.shownote
            )
        }
        None => "null".to_string(),
    };
    out.push_str(&format!("  \"stars_spec\": {stars_json},\n"));
    let mut auto_entries: Vec<(&String, &Vec<String>)> = coll.autolevels.iter().collect();
    auto_entries.sort_by(|a, b| a.0.cmp(b.0));
    let auto_json = auto_entries
        .into_iter()
        .map(|(k, lvs)| {
            let vs = lvs.iter().map(|v| json_escape(v)).collect::<Vec<_>>().join(", ");
            format!("{}: [{vs}]", json_escape(k))
        })
        .collect::<Vec<_>>()
        .join(", ");
    out.push_str(&format!("  \"autolevels\": {{{auto_json}}},\n"));
    let mut base_entries: Vec<(&String, &BaseKind)> = coll.base_colnames.iter().collect();
    base_entries.sort_by(|a, b| a.0.cmp(b.0));
    let base_json = base_entries
        .into_iter()
        .map(|(k, bk)| {
            let bks = match bk {
                BaseKind::Factor => "factor",
                BaseKind::Interaction => "interaction",
            };
            format!("{}: {}", json_escape(k), json_escape(bks))
        })
        .collect::<Vec<_>>()
        .join(", ");
    out.push_str(&format!("  \"base_colnames\": {{{base_json}}},\n"));
    out.push_str(&format!("  \"empty_colnames\": [{}],\n", json_str_set(&coll.empty_colnames)));
    out.push_str(&format!("  \"omit_colnames\": [{}],\n", json_str_set(&coll.omit_colnames)));
    out.push_str(&format!("  \"title\": {},\n", json_opt_str(coll.title.as_deref())));
    out.push_str(&format!("  \"row_stack\": {},\n", coll.row_stack));
    out.push_str(&format!("  \"row_split\": {},\n", coll.row_split));
    out.push_str(&format!("  \"row_nobinder\": {},\n", coll.row_nobinder));
    out.push_str(&format!("  \"row_titles_stack\": {},\n", coll.row_titles_stack));
    out.push_str(&format!("  \"row_delimiter\": {},\n", json_opt_str(coll.row_delimiter.as_deref())));
    out.push_str(&format!("  \"row_binder\": {},\n", json_opt_str(coll.row_binder.as_deref())));
    out.push_str(&format!("  \"table_dimdelimiter\": {},\n", json_escape(&coll.table_dimdelimiter)));
    out.push_str(&format!(
        "  \"showbase\": {},\n",
        json_escape(match coll.showbase {
            ShowBaseMode::All => "all",
            ShowBaseMode::Factor => "factor",
            ShowBaseMode::Off => "off",
        })
    ));
    out.push_str(&format!("  \"showempty\": {},\n", coll.showempty));
    out.push_str(&format!("  \"showomit\": {},\n", coll.showomit));
    out.push_str(&format!("  \"cons_first\": {},\n", coll.cons_first));
    out.push_str(&format!("  \"col_dups\": {},\n", json_escape(&coll.col_dups)));
    out.push_str(&format!("  \"col_delimiter\": {},\n", json_opt_str(coll.col_delimiter.as_deref())));
    out.push_str(&format!("  \"col_binder\": {},\n", json_opt_str(coll.col_binder.as_deref())));
    out.push_str(&format!("  \"col_extraspace\": {},\n", coll.col_extraspace));
    out.push_str(&format!("  \"html_useth\": {},\n", coll.html_useth));
    out.push_str(&format!("  \"html_bcollapse\": {},\n", coll.html_bcollapse));
    out.push_str(&format!("  \"tex_centering\": {},\n", coll.tex_centering));
    out.push_str(&format!("  \"tex_begintable\": {},\n", coll.tex_begintable));
    out.push_str(&format!("  \"smcl_wrapnotes\": {},\n", coll.smcl_wrapnotes));
    out.push_str(&format!("  \"txt_wrapnotes\": {},\n", coll.txt_wrapnotes));
    out.push_str(&format!("  \"putdocx_width\": {},\n", json_escape(&coll.putdocx_width)));
    out.push_str(&format!("  \"putdocx_halign\": {},\n", json_escape(&coll.putdocx_halign)));
    out.push_str(&format!("  \"putdocx_layout\": {},\n", json_escape(&coll.putdocx_layout)));
    out.push_str(&format!("  \"putpdf_width\": {},\n", json_escape(&coll.putpdf_width)));
    out.push_str(&format!("  \"putpdf_halign\": {},\n", json_escape(&coll.putpdf_halign)));
    out.push_str(&format!("  \"notes_bold\": {},\n", coll.notes_bold));
    out.push_str(&format!("  \"notes_latex\": {},\n", json_opt_str(coll.notes_latex.as_deref())));
    out.push_str(&format!("  \"title_bold\": {},\n", coll.title_bold));
    out.push_str(&format!("  \"title_latex\": {},\n", json_opt_str(coll.title_latex.as_deref())));
    out.push_str("  \"dim_order\": {\n");
    let mut dkeys: Vec<&String> = coll.dim_order.keys().collect();
    dkeys.sort();
    for (i, k) in dkeys.iter().enumerate() {
        let vals = coll.dim_order[*k]
            .iter()
            .map(|v| json_escape(v))
            .collect::<Vec<_>>()
            .join(", ");
        let comma = if i + 1 < dkeys.len() { "," } else { "" };
        out.push_str(&format!("    {}: [{vals}]{comma}\n", json_escape(k)));
    }
    out.push_str("  },\n");
    out.push_str("  \"dim_labels\": {\n");
    let mut dlkeys: Vec<&String> = coll.dim_labels.keys().collect();
    dlkeys.sort();
    for (i, k) in dlkeys.iter().enumerate() {
        let comma = if i + 1 < dlkeys.len() { "," } else { "" };
        out.push_str(&format!(
            "    {}: {}{comma}\n",
            json_escape(k),
            json_escape(&coll.dim_labels[*k])
        ));
    }
    out.push_str("  },\n");
    out.push_str("  \"level_labels\": [\n");
    let mut llvec: Vec<(&(String, String), &String)> = coll.level_labels.iter().collect();
    llvec.sort_by(|a, b| a.0.cmp(b.0));
    for (i, ((d, l), lbl)) in llvec.iter().enumerate() {
        let comma = if i + 1 < llvec.len() { "," } else { "" };
        out.push_str(&format!(
            "    [{}, {}, {}]{comma}\n",
            json_escape(d),
            json_escape(l),
            json_escape(lbl)
        ));
    }
    out.push_str("  ],\n");
    out.push_str("  \"items\": [\n");
    for (i, it) in coll.items.iter().enumerate() {
        let comma = if i + 1 < coll.items.len() { "," } else { "" };
        let tags_json = it
            .tags
            .iter()
            .map(|(k, v)| format!("{}: {}", json_escape(k), json_escape(v)))
            .collect::<Vec<_>>()
            .join(", ");
        let val_json = if it.value.is_finite() {
            format!("{}", it.value)
        } else {
            "null".to_string()
        };
        let str_json = it
            .str_value
            .as_deref()
            .map(json_escape)
            .unwrap_or_else(|| "null".to_string());
        out.push_str(&format!(
            "    {{\"tags\": {{{tags_json}}}, \"value\": {val_json}, \"str_value\": {str_json}, \"is_zero_count\": {}, \"result_kind\": {}}}{comma}\n",
            it.is_zero_count,
            json_escape(&it.result_kind)
        ));
    }
    out.push_str("  ],\n");
    out.push_str("  \"notes\": [\n");
    for (i, n) in coll.notes.iter().enumerate() {
        let comma = if i + 1 < coll.notes.len() { "," } else { "" };
        let ft_json = match &n.fortags {
            Some(ft) => {
                let inner = ft
                    .iter()
                    .map(|(d, lvs)| {
                        let ls = lvs.iter().map(|l| json_escape(l)).collect::<Vec<_>>().join(", ");
                        format!("[{}, [{ls}]]", json_escape(d))
                    })
                    .collect::<Vec<_>>()
                    .join(", ");
                format!("[{inner}]")
            }
            None => "null".to_string(),
        };
        out.push_str(&format!(
            "    {{\"text\": {}, \"fortags\": {ft_json}}}{comma}\n",
            json_escape(&n.text)
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");
    out
}

#[derive(Debug, Clone)]
enum SimpleJson {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<SimpleJson>),
    Obj(Vec<(String, SimpleJson)>),
}

impl SimpleJson {
    fn get(&self, key: &str) -> Option<&SimpleJson> {
        if let SimpleJson::Obj(entries) = self {
            entries.iter().find(|(k, _)| k == key).map(|(_, v)| v)
        } else {
            None
        }
    }
    fn as_str(&self) -> Option<&str> {
        if let SimpleJson::Str(s) = self {
            Some(s.as_str())
        } else {
            None
        }
    }
    fn as_f64(&self) -> Option<f64> {
        if let SimpleJson::Num(n) = self {
            Some(*n)
        } else {
            None
        }
    }
    fn as_bool(&self) -> Option<bool> {
        if let SimpleJson::Bool(b) = self {
            Some(*b)
        } else {
            None
        }
    }
}

const MAX_JSON_DEPTH: usize = 128;

struct JsonParser<'a> {
    bytes: &'a [u8],
    pos: usize,
    depth: usize,
}

impl<'a> JsonParser<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }
    fn parse_str(&mut self) -> Result<String, String> {
        self.skip_ws();
        if self.bytes.get(self.pos) != Some(&b'"') {
            return Err("expected string".to_string());
        }
        self.pos += 1;
        let mut s = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            self.pos += 1;
            if b == b'"' {
                return Ok(s);
            }
            if b == b'\\' {
                let esc = *self.bytes.get(self.pos).ok_or("truncated escape")?;
                self.pos += 1;
                match esc {
                    b'"' => s.push('"'),
                    b'\\' => s.push('\\'),
                    b'/' => s.push('/'),
                    b'n' => s.push('\n'),
                    b'r' => s.push('\r'),
                    b't' => s.push('\t'),
                    b'u' => {
                        let hex = std::str::from_utf8(
                            self.bytes.get(self.pos..self.pos + 4).ok_or("bad unicode escape")?,
                        )
                        .map_err(|_| "bad unicode escape")?;
                        let code = u32::from_str_radix(hex, 16).map_err(|_| "bad unicode escape")?;
                        if let Some(ch) = char::from_u32(code) {
                            s.push(ch);
                        }
                        self.pos += 4;
                    }
                    other => s.push(other as char),
                }
            } else {
                let start = self.pos - 1;
                if b < 0x80 {
                    s.push(b as char);
                } else {
                    let len = if b & 0xE0 == 0xC0 {
                        2
                    } else if b & 0xF0 == 0xE0 {
                        3
                    } else {
                        4
                    };
                    let slice = self
                        .bytes
                        .get(start..start + len)
                        .ok_or("truncated utf8")?;
                    let ch_s = std::str::from_utf8(slice).map_err(|_| "invalid utf8")?;
                    s.push_str(ch_s);
                    self.pos = start + len;
                }
            }
        }
        Err("unterminated string".to_string())
    }
    fn parse_val(&mut self) -> Result<SimpleJson, String> {
        self.skip_ws();
        match self.bytes.get(self.pos).copied() {
            Some(b'"') => Ok(SimpleJson::Str(self.parse_str()?)),
            Some(b'{') => {
                self.depth += 1;
                if self.depth > MAX_JSON_DEPTH {
                    return Err("JSON nesting depth exceeded".to_string());
                }
                self.pos += 1;
                let mut entries = Vec::new();
                self.skip_ws();
                if self.bytes.get(self.pos) == Some(&b'}') {
                    self.pos += 1;
                    self.depth -= 1;
                    return Ok(SimpleJson::Obj(entries));
                }
                loop {
                    let k = self.parse_str()?;
                    self.skip_ws();
                    if self.bytes.get(self.pos) != Some(&b':') {
                        return Err("expected ':'".to_string());
                    }
                    self.pos += 1;
                    let v = self.parse_val()?;
                    entries.push((k, v));
                    self.skip_ws();
                    match self.bytes.get(self.pos) {
                        Some(b',') => self.pos += 1,
                        Some(b'}') => {
                            self.pos += 1;
                            break;
                        }
                        _ => return Err("expected ',' or '}'".to_string()),
                    }
                }
                self.depth -= 1;
                Ok(SimpleJson::Obj(entries))
            }
            Some(b'[') => {
                self.depth += 1;
                if self.depth > MAX_JSON_DEPTH {
                    return Err("JSON nesting depth exceeded".to_string());
                }
                self.pos += 1;
                let mut arr = Vec::new();
                self.skip_ws();
                if self.bytes.get(self.pos) == Some(&b']') {
                    self.pos += 1;
                    self.depth -= 1;
                    return Ok(SimpleJson::Arr(arr));
                }
                loop {
                    arr.push(self.parse_val()?);
                    self.skip_ws();
                    match self.bytes.get(self.pos) {
                        Some(b',') => self.pos += 1,
                        Some(b']') => {
                            self.pos += 1;
                            break;
                        }
                        _ => return Err("expected ',' or ']'".to_string()),
                    }
                }
                self.depth -= 1;
                Ok(SimpleJson::Arr(arr))
            }
            Some(b't') => {
                if self.bytes.get(self.pos..self.pos + 4) == Some(b"true") {
                    self.pos += 4;
                    Ok(SimpleJson::Bool(true))
                } else {
                    Err("invalid literal".to_string())
                }
            }
            Some(b'f') => {
                if self.bytes.get(self.pos..self.pos + 5) == Some(b"false") {
                    self.pos += 5;
                    Ok(SimpleJson::Bool(false))
                } else {
                    Err("invalid literal".to_string())
                }
            }
            Some(b'n') => {
                if self.bytes.get(self.pos..self.pos + 4) == Some(b"null") {
                    self.pos += 4;
                    Ok(SimpleJson::Null)
                } else {
                    Err("invalid literal".to_string())
                }
            }
            Some(_) => {
                let start = self.pos;
                while self.pos < self.bytes.len()
                    && matches!(
                        self.bytes[self.pos],
                        b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'
                    )
                {
                    self.pos += 1;
                }
                let s = std::str::from_utf8(&self.bytes[start..self.pos])
                    .map_err(|_| "bad number")?;
                let n = s.parse::<f64>().map_err(|_| format!("bad number: {s}"))?;
                Ok(SimpleJson::Num(n))
            }
            None => Err("unexpected EOF".to_string()),
        }
    }
}

fn parse_json_pair_map(v: Option<&SimpleJson>) -> HashMap<(String, String), String> {
    let mut out = HashMap::new();
    if let Some(SimpleJson::Arr(arr)) = v {
        for entry in arr {
            if let SimpleJson::Arr(triple) = entry {
                if triple.len() == 3 {
                    if let (Some(d), Some(l), Some(val)) =
                        (triple[0].as_str(), triple[1].as_str(), triple[2].as_str())
                    {
                        out.insert((d.to_string(), l.to_string()), val.to_string());
                    }
                }
            }
        }
    }
    out
}

fn parse_json_pair_f64_map(v: Option<&SimpleJson>) -> HashMap<(String, String), f64> {
    let mut out = HashMap::new();
    if let Some(SimpleJson::Arr(arr)) = v {
        for entry in arr {
            if let SimpleJson::Arr(triple) = entry {
                if triple.len() == 3 {
                    if let (Some(d), Some(l), Some(val)) =
                        (triple[0].as_str(), triple[1].as_str(), triple[2].as_f64())
                    {
                        out.insert((d.to_string(), l.to_string()), val);
                    }
                }
            }
        }
    }
    out
}

fn parse_json_pair_set(v: Option<&SimpleJson>) -> std::collections::HashSet<(String, String)> {
    let mut out = std::collections::HashSet::new();
    if let Some(SimpleJson::Arr(arr)) = v {
        for entry in arr {
            if let SimpleJson::Arr(pair) = entry {
                if pair.len() == 2 {
                    if let (Some(d), Some(l)) = (pair[0].as_str(), pair[1].as_str()) {
                        out.insert((d.to_string(), l.to_string()));
                    }
                }
            }
        }
    }
    out
}

fn parse_json_str_set(v: Option<&SimpleJson>) -> std::collections::HashSet<String> {
    let mut out = std::collections::HashSet::new();
    if let Some(SimpleJson::Arr(arr)) = v {
        for s in arr.iter().filter_map(SimpleJson::as_str) {
            out.insert(s.to_string());
        }
    }
    out
}

pub(super) fn deserialize_collection_json(text: &str) -> Result<Collection, String> {
    let mut p = JsonParser {
        bytes: text.as_bytes(),
        pos: 0,
        depth: 0,
    };
    let root = p
        .parse_val()
        .map_err(|e| rc_err(610, format!("invalid .stjson file: {e}")))?;
    let name = root
        .get("name")
        .and_then(SimpleJson::as_str)
        .unwrap_or("default")
        .to_string();
    let mut coll = Collection::new(name);
    if let Some(s) = root.get("raw_rowspec").and_then(SimpleJson::as_str) {
        coll.raw_rowspec = s.to_string();
        coll.layout_rows = parse_collect_layout_spec(s);
    }
    if let Some(s) = root.get("raw_colspec").and_then(SimpleJson::as_str) {
        coll.raw_colspec = s.to_string();
        coll.layout_cols = parse_collect_layout_spec(s);
    }
    if let Some(s) = root.get("raw_tabspec").and_then(SimpleJson::as_str) {
        coll.raw_tabspec = s.to_string();
        coll.layout_tabs = parse_collect_layout_spec(s);
    }
    coll.style_name = root.get("style_name").and_then(SimpleJson::as_str).map(String::from);
    coll.is_from_collect = root.get("is_from_collect").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.is_from_append = root.get("is_from_append").and_then(SimpleJson::as_bool).unwrap_or(false);
    let saved_cmdset_counter = root
        .get("cmdset_counter")
        .and_then(SimpleJson::as_f64)
        .filter(|n| n.is_finite() && *n >= 0.0)
        .map(|n| n as usize)
        .unwrap_or(0);
    coll.nototals = root.get("nototals").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.zerocounts = root.get("zerocounts").and_then(SimpleJson::as_bool).unwrap_or(false);
    if let Some(SimpleJson::Arr(arr)) = root.get("totals_dims") {
        let mut groups = Vec::new();
        for g in arr {
            if let SimpleJson::Arr(items) = g {
                groups.push(items.iter().filter_map(SimpleJson::as_str).map(String::from).collect());
            }
        }
        coll.totals_dims = Some(groups);
    }
    if let Some(SimpleJson::Obj(entries)) = root.get("var_labels") {
        for (k, v) in entries {
            if let Some(s) = v.as_str() {
                coll.var_labels.insert(k.clone(), s.to_string());
            }
        }
    }
    if let Some(SimpleJson::Arr(arr)) = root.get("extra_table_rows") {
        coll.extra_table_rows = arr
            .iter()
            .filter_map(SimpleJson::as_str)
            .map(String::from)
            .collect();
    }
    coll.global_nformat = root.get("global_nformat").and_then(SimpleJson::as_str).map(String::from);
    coll.global_sformat = root.get("global_sformat").and_then(SimpleJson::as_str).map(String::from);
    coll.global_cidelimiter = root.get("global_cidelimiter").and_then(SimpleJson::as_str).map(String::from);
    coll.global_minimum = root.get("global_minimum").and_then(SimpleJson::as_f64);
    coll.dim_level_nformat = parse_json_pair_map(root.get("dim_level_nformat"));
    coll.dim_level_sformat = parse_json_pair_map(root.get("dim_level_sformat"));
    coll.dim_level_cidelimiter = parse_json_pair_map(root.get("dim_level_cidelimiter"));
    coll.dim_level_minimum = parse_json_pair_f64_map(root.get("dim_level_minimum"));
    coll.dim_level_halign = parse_json_pair_map(root.get("dim_level_halign"));
    if let Some(SimpleJson::Arr(arr)) = root.get("cell_rules") {
        for obj in arr {
            let mut factors = Vec::new();
            if let Some(SimpleJson::Arr(farr)) = obj.get("factors") {
                for fe in farr {
                    if let SimpleJson::Arr(pair) = fe {
                        if pair.len() == 2 {
                            if let (Some(d), SimpleJson::Arr(larr)) = (pair[0].as_str(), &pair[1]) {
                                let lvs = larr.iter().filter_map(SimpleJson::as_str).map(String::from).collect();
                                factors.push((d.to_string(), lvs));
                            }
                        }
                    }
                }
            }
            let maximum = match obj.get("maximum") {
                Some(SimpleJson::Arr(pair)) if pair.len() == 2 => {
                    match (pair[0].as_f64(), pair[1].as_str()) {
                        (Some(mv), Some(ml)) => Some((mv, ml.to_string())),
                        _ => None,
                    }
                }
                _ => None,
            };
            coll.cell_rules.push(CellStyleRule {
                factors,
                nformat: obj.get("nformat").and_then(SimpleJson::as_str).map(String::from),
                sformat: obj.get("sformat").and_then(SimpleJson::as_str).map(String::from),
                cidelimiter: obj.get("cidelimiter").and_then(SimpleJson::as_str).map(String::from),
                minimum: obj.get("minimum").and_then(SimpleJson::as_f64),
                maximum,
            });
        }
    }
    coll.has_collect_cell_style = root
        .get("has_collect_cell_style")
        .and_then(SimpleJson::as_bool)
        .unwrap_or(
            coll.global_nformat.is_some()
                || !coll.dim_level_nformat.is_empty()
                || !coll.cell_rules.is_empty(),
        );
    if let Some(SimpleJson::Obj(entries)) = root.get("header_styles") {
        for (dim, val) in entries {
            let level_mode = match val.get("level_mode").and_then(SimpleJson::as_str) {
                Some("label") => LevelDisplayMode::Label,
                Some("value") => LevelDisplayMode::Value,
                Some("hide") => LevelDisplayMode::Hide,
                _ => LevelDisplayMode::Default,
            };
            let show_title = val.get("show_title").and_then(SimpleJson::as_bool);
            coll.header_styles.insert(
                dim.clone(),
                HeaderStyle {
                    level_mode,
                    show_title,
                },
            );
        }
    }
    coll.dim_level_header_hide = parse_json_pair_set(root.get("dim_level_header_hide"));
    coll.dim_level_header_show = parse_json_pair_set(root.get("dim_level_header_show"));
    if let Some(SimpleJson::Obj(entries)) = root.get("header_title_mode") {
        for (k, v) in entries {
            if let Some(s) = v.as_str() {
                coll.header_title_mode.insert(k.clone(), s.to_string());
            }
        }
    }
    coll.fvlevels_hide = root.get("fvlevels_hide").and_then(SimpleJson::as_bool).unwrap_or(false);
    if let Some(SimpleJson::Obj(entries)) = root.get("composites") {
        for (k, v) in entries {
            let elements = match v.get("elements") {
                Some(SimpleJson::Arr(arr)) => arr.iter().filter_map(SimpleJson::as_str).map(String::from).collect(),
                _ => Vec::new(),
            };
            let delimiter = v.get("delimiter").and_then(SimpleJson::as_str).unwrap_or(" ").to_string();
            let trim = v.get("trim").and_then(SimpleJson::as_bool).unwrap_or(false);
            let override_style = v.get("override_style").and_then(SimpleJson::as_bool).unwrap_or(false);
            coll.composites.insert(
                k.clone(),
                CompositeDef {
                    elements,
                    delimiter,
                    trim,
                    override_style,
                },
            );
        }
    }
    if let Some(sp) = root.get("stars_spec") {
        if matches!(sp, SimpleJson::Obj(_)) {
            let p_results = match sp.get("p_results") {
                Some(SimpleJson::Arr(arr)) => arr.iter().filter_map(SimpleJson::as_str).map(String::from).collect(),
                _ => Vec::new(),
            };
            let mut thresholds = Vec::new();
            if let Some(SimpleJson::Arr(arr)) = sp.get("thresholds") {
                for entry in arr {
                    if let SimpleJson::Arr(pair) = entry {
                        if pair.len() == 2 {
                            if let (Some(v), Some(l)) = (pair[0].as_f64(), pair[1].as_str()) {
                                thresholds.push((v, l.to_string()));
                            }
                        }
                    }
                }
            }
            let attach = match sp.get("attach") {
                Some(SimpleJson::Arr(arr)) => arr.iter().filter_map(SimpleJson::as_str).map(String::from).collect(),
                _ => Vec::new(),
            };
            coll.stars_spec = Some(StarsSpec {
                p_results,
                thresholds,
                attach,
                dimension: sp.get("dimension").and_then(SimpleJson::as_bool).unwrap_or(false),
                shownote: sp.get("shownote").and_then(SimpleJson::as_bool).unwrap_or(false),
            });
        }
    }
    if let Some(SimpleJson::Obj(entries)) = root.get("autolevels") {
        for (dim, val) in entries {
            if let SimpleJson::Arr(arr) = val {
                let lvs = arr.iter().filter_map(SimpleJson::as_str).map(String::from).collect();
                coll.autolevels.insert(dim.clone(), lvs);
            }
        }
    }
    if let Some(SimpleJson::Obj(entries)) = root.get("base_colnames") {
        for (k, v) in entries {
            let bk = match v.as_str() {
                Some("interaction") => BaseKind::Interaction,
                _ => BaseKind::Factor,
            };
            coll.base_colnames.insert(k.clone(), bk);
        }
    }
    coll.empty_colnames = parse_json_str_set(root.get("empty_colnames"));
    coll.omit_colnames = parse_json_str_set(root.get("omit_colnames"));
    coll.title = root.get("title").and_then(SimpleJson::as_str).map(String::from);
    coll.row_stack = root.get("row_stack").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.row_split = root.get("row_split").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.row_nobinder = root.get("row_nobinder").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.row_titles_stack = root.get("row_titles_stack").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.row_delimiter = root.get("row_delimiter").and_then(SimpleJson::as_str).map(String::from);
    coll.row_binder = root.get("row_binder").and_then(SimpleJson::as_str).map(String::from);
    if let Some(s) = root.get("table_dimdelimiter").and_then(SimpleJson::as_str) {
        coll.table_dimdelimiter = s.to_string();
    }
    coll.showbase = match root.get("showbase").and_then(SimpleJson::as_str) {
        Some("factor") => ShowBaseMode::Factor,
        Some("off") => ShowBaseMode::Off,
        _ => ShowBaseMode::All,
    };
    coll.showempty = root.get("showempty").and_then(SimpleJson::as_bool).unwrap_or(true);
    coll.showomit = root.get("showomit").and_then(SimpleJson::as_bool).unwrap_or(true);
    coll.cons_first = root.get("cons_first").and_then(SimpleJson::as_bool).unwrap_or(false);
    if let Some(s) = root.get("col_dups").and_then(SimpleJson::as_str) {
        coll.col_dups = s.to_string();
    }
    coll.col_delimiter = root.get("col_delimiter").and_then(SimpleJson::as_str).map(String::from);
    coll.col_binder = root.get("col_binder").and_then(SimpleJson::as_str).map(String::from);
    coll.col_extraspace = root.get("col_extraspace").and_then(SimpleJson::as_f64).map(|n| n.max(0.0) as usize).unwrap_or(0);
    coll.html_useth = root.get("html_useth").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.html_bcollapse = root.get("html_bcollapse").and_then(SimpleJson::as_bool).unwrap_or(true);
    coll.tex_centering = root.get("tex_centering").and_then(SimpleJson::as_bool).unwrap_or(true);
    coll.tex_begintable = root.get("tex_begintable").and_then(SimpleJson::as_bool).unwrap_or(true);
    coll.smcl_wrapnotes = root.get("smcl_wrapnotes").and_then(SimpleJson::as_bool).unwrap_or(true);
    coll.txt_wrapnotes = root.get("txt_wrapnotes").and_then(SimpleJson::as_bool).unwrap_or(true);
    if let Some(s) = root.get("putdocx_width").and_then(SimpleJson::as_str) {
        coll.putdocx_width = s.to_string();
    }
    if let Some(s) = root.get("putdocx_halign").and_then(SimpleJson::as_str) {
        coll.putdocx_halign = s.to_string();
    }
    if let Some(s) = root.get("putdocx_layout").and_then(SimpleJson::as_str) {
        coll.putdocx_layout = s.to_string();
    }
    if let Some(s) = root.get("putpdf_width").and_then(SimpleJson::as_str) {
        coll.putpdf_width = s.to_string();
    }
    if let Some(s) = root.get("putpdf_halign").and_then(SimpleJson::as_str) {
        coll.putpdf_halign = s.to_string();
    }
    coll.notes_bold = root.get("notes_bold").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.notes_latex = root.get("notes_latex").and_then(SimpleJson::as_str).map(String::from);
    coll.title_bold = root.get("title_bold").and_then(SimpleJson::as_bool).unwrap_or(false);
    coll.title_latex = root.get("title_latex").and_then(SimpleJson::as_str).map(String::from);
    if let Some(SimpleJson::Obj(entries)) = root.get("dim_order") {
        for (dim, val) in entries {
            if let SimpleJson::Arr(arr) = val {
                for lv in arr.iter().filter_map(SimpleJson::as_str) {
                    coll.ensure_dim_level(dim, lv);
                }
            }
        }
    }
    if let Some(SimpleJson::Obj(entries)) = root.get("dim_labels") {
        for (k, v) in entries {
            if let Some(s) = v.as_str() {
                coll.dim_labels.insert(k.clone(), s.to_string());
            }
        }
    }
    if let Some(SimpleJson::Arr(arr)) = root.get("level_labels") {
        for entry in arr {
            if let SimpleJson::Arr(triple) = entry {
                if triple.len() == 3 {
                    if let (Some(d), Some(l), Some(lbl)) =
                        (triple[0].as_str(), triple[1].as_str(), triple[2].as_str())
                    {
                        coll.set_level_label(d, l, lbl.to_string());
                    }
                }
            }
        }
    }
    if let Some(SimpleJson::Arr(arr)) = root.get("items") {
        for obj in arr {
            let mut tags = BTreeMap::new();
            if let Some(SimpleJson::Obj(tentries)) = obj.get("tags") {
                for (k, v) in tentries {
                    if let Some(s) = v.as_str() {
                        tags.insert(k.clone(), s.to_string());
                    }
                }
            }
            let value = obj.get("value").and_then(SimpleJson::as_f64).unwrap_or(f64::NAN);
            let str_value = obj.get("str_value").and_then(SimpleJson::as_str).map(String::from);
            let result_kind = obj
                .get("result_kind")
                .and_then(SimpleJson::as_str)
                .unwrap_or("")
                .to_string();
            let is_zero_count = obj
                .get("is_zero_count")
                .and_then(SimpleJson::as_bool)
                .unwrap_or(false);
            coll.items.push(CollectionItem {
                tags,
                value,
                str_value,
                is_zero_count,
                result_kind,
            });
        }
    }
    let max_item_cmdset = coll
        .items
        .iter()
        .filter_map(|it| it.tags.get("cmdset").and_then(|s| s.parse::<usize>().ok()))
        .max()
        .unwrap_or(0);
    coll.cmdset_counter = saved_cmdset_counter.max(max_item_cmdset);
    if let Some(SimpleJson::Arr(arr)) = root.get("notes") {
        for n in arr {
            if let Some(s) = n.as_str() {
                coll.notes.push(NoteEntry {
                    text: s.to_string(),
                    fortags: None,
                });
            } else if let Some(s) = n.get("text").and_then(SimpleJson::as_str) {
                let fortags = match n.get("fortags") {
                    Some(SimpleJson::Arr(farr)) => {
                        let mut ft = Vec::new();
                        for fe in farr {
                            if let SimpleJson::Arr(pair) = fe {
                                if pair.len() == 2 {
                                    if let (Some(d), SimpleJson::Arr(larr)) = (pair[0].as_str(), &pair[1]) {
                                        let lvs = larr.iter().filter_map(SimpleJson::as_str).map(String::from).collect();
                                        ft.push((d.to_string(), lvs));
                                    }
                                }
                            }
                        }
                        if ft.is_empty() { None } else { Some(ft) }
                    }
                    _ => None,
                };
                coll.notes.push(NoteEntry {
                    text: s.to_string(),
                    fortags,
                });
            }
        }
    }
    Ok(coll)
}
