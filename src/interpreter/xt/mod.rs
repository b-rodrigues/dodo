//! Interpreter handlers for Stata 19 `[XT]` panel-data commands.

pub mod count_cens;
pub mod dynamic;
pub mod explore;
pub mod linear;
pub mod mlogit;
pub mod nonlinear;
pub mod surv_heckman;
pub mod tests_ur_coint;

use super::*;
use std::collections::BTreeMap;
use crate::output::println;
use crate::regression::DesignTerm;
use crate::xt::parse_delta_spec;

/// Evaluate a `DesignTerm` with simultaneous multi-column overrides (later entries win).
pub(super) fn eval_term_with_ovs(
    term: &DesignTerm,
    cells: &[Cell],
    ovs: &[(usize, f64)],
) -> Option<f64> {
    match term {
        DesignTerm::Continuous(c) => {
            if let Some(&(_, v)) = ovs.iter().rev().find(|&&(oc, _)| oc == *c) {
                Some(v)
            } else {
                cells.get(*c).and_then(Cell::as_number)
            }
        }
        DesignTerm::Indicator { col, level } => {
            let v = if let Some(&(_, val)) = ovs.iter().rev().find(|&&(oc, _)| oc == *col) {
                val
            } else {
                cells.get(*col).and_then(Cell::as_number)?
            };
            Some(if (v - *level).abs() < 1e-9 { 1.0 } else { 0.0 })
        }
        DesignTerm::Product(parts) => {
            let mut p = 1.0;
            for pt in parts {
                p *= eval_term_with_ovs(pt, cells, ovs)?;
            }
            Some(p)
        }
    }
}

pub(super) fn fmt_margin_num(v: f64) -> String {
    if v.is_finite() && v.fract() == 0.0 && v.abs() < 1e15 {
        format!("{v:.0}")
    } else {
        coef_table::fmt_g(v, 9)
    }
}

/// Parse and validate Stata's `level(#)` option (`10.0 <= # <= 99.99`).
pub(in crate::interpreter) fn parse_level_option(raw: &str) -> Result<f64, String> {
    let trimmed = raw.trim();
    let lv = trimmed
        .parse::<f64>()
        .map_err(|_| rc_err(198, format!("invalid level({trimmed})")))?;
    if !lv.is_finite() || !(10.0..=99.99).contains(&lv) {
        return Err(rc_err(198, "level() must be between 10 and 99.99"));
    }
    Ok(lv)
}

impl Interpreter {
    /// Run `f` with `self.level` temporarily overridden when `level_opt` is `Some`,
    /// restoring session `c(level)` unconditionally afterward.
    pub(in crate::interpreter) fn with_display_level<T>(
        &mut self,
        level_opt: Option<f64>,
        f: impl FnOnce(&mut Self) -> T,
    ) -> T {
        let saved = self.level;
        if let Some(lv) = level_opt {
            self.level = lv;
        }
        let out = f(self);
        self.level = saved;
        out
    }

    /// Clear row-indexed `[XT]` masks/scores when row positions are invalidated.
    pub(super) fn clear_xt_sample_masks(&mut self) {
        if let Some(ref mut m) = self.last_quadchk {
            m.mask.clear();
        }
        if let Some(ref mut m) = self.last_xt_nonlinear {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtmlogit {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xt_count_cens {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtstreg {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtheckman {
            m.sample_mask.clear();
            m.row_scores.clear();
        }
        if let Some(ref mut m) = self.last_dpd {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xtvar {
            m.sample_mask.clear();
        }
        if let Some(ref mut m) = self.last_xt_absorb {
            m.obs_d.clear();
        }
    }

    /// Bounds-safe row selection for custom `[XT]` `margins` handlers that respects
    /// `noesample` and cleared `e(sample)` after `estimates use`.
    pub(super) fn select_xt_margins_rows(
        &self,
        ds: &Dataset,
        qualifiers: &Qualifiers,
        meta_mask: &[bool],
        noesample: bool,
    ) -> Result<Vec<usize>, String> {
        let qual_mask = self.selected_mask(ds, qualifiers)?;
        if noesample {
            let rows: Vec<usize> = (0..ds.row_count())
                .filter(|&r| qual_mask.get(r).copied().unwrap_or(false))
                .collect();
            if rows.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            return Ok(rows);
        }
        if self.e_sample.is_none() && meta_mask.is_empty() {
            return Err(rc_err(
                301,
                "e(sample) does not identify the estimation sample",
            ));
        }
        let active_mask: &[bool] = self.e_sample.as_deref().unwrap_or(meta_mask);
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| {
                active_mask.get(r).copied().unwrap_or(false)
                    && qual_mask.get(r).copied().unwrap_or(false)
            })
            .collect();
        if rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        Ok(rows)
    }
}

/// Guard against silently discarding `[weight=exp]` clauses in unweighted `[XT]` estimators.
pub(super) fn check_xt_weights<T>(
    cmd: &str,
    stata_allows_weights: bool,
    weight_clause: &Option<T>,
) -> Result<(), String> {
    if weight_clause.is_some() {
        if stata_allows_weights {
            return Err(rc_err(198, format!("weights not yet supported in {cmd}")));
        }
        return Err(rc_err(101, "weights not allowed"));
    }
    Ok(())
}

/// Parse `[type] newvarlist` for `[XT]` `predict` commands, rejecting `str*` storage types.
pub(super) fn parse_xt_predict_vars(vars_raw: &str) -> Result<(VariableType, Vec<String>), String> {
    let toks = split_names(vars_raw.trim());
    if toks.is_empty() {
        return Err(rc_err(102, "too few variables specified"));
    }
    let first_low = toks[0].to_ascii_lowercase();
    if first_low == "strl"
        || (first_low.starts_with("str")
            && first_low.len() > 3
            && first_low[3..].chars().all(|c| c.is_ascii_digit()))
    {
        return Err(rc_err(198, "string storage type not allowed in predict"));
    }
    let (vtype, start) = match first_low.as_str() {
        "byte" => (VariableType::Byte, 1),
        "int" => (VariableType::Int, 1),
        "long" => (VariableType::Long, 1),
        "float" => (VariableType::Float, 1),
        "double" => (VariableType::Double, 1),
        _ => (VariableType::Double, 0),
    };
    let names = toks[start..].to_vec();
    if names.is_empty() {
        return Err(rc_err(102, "too few variables specified"));
    }
    Ok((vtype, names))
}

pub(super) fn parse_xt_single_predict_var(vars_raw: &str) -> Result<(VariableType, String), String> {
    let (vtype, mut names) = parse_xt_predict_vars(vars_raw)?;
    if names.len() > 1 {
        return Err(rc_err(103, "too many variables specified"));
    }
    Ok((vtype, names.remove(0)))
}

/// Parsed options shared across custom `[XT]` `margins` handlers.
#[derive(Debug, Default)]
pub(super) struct XtMarginsOpts {
    pub dydx_raw: Option<String>,
    pub at_clauses: Vec<String>,
    pub predict_raw: Option<String>,
    pub outcome_raw: Option<String>,
    pub atmeans: bool,
    pub post: bool,
    pub nose: bool,
    pub nooffset: bool,
    pub noesample: bool,
    pub level: Option<f64>,
}

/// Parse and strictly validate options for custom `[XT]` `margins` handlers.
pub(super) fn parse_xt_margins_opts(
    options: &str,
    allow_outcome: bool,
    allow_nooffset: bool,
) -> Result<XtMarginsOpts, String> {
    let mut out = XtMarginsOpts::default();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
            let trimmed = inner.trim();
            if trimmed.is_empty() {
                return Err(rc_err(198, "option dydx() requires a varlist"));
            }
            match out.dydx_raw {
                Some(ref mut prev) => {
                    prev.push(' ');
                    prev.push_str(trimmed);
                }
                None => out.dydx_raw = Some(trimmed.to_string()),
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
            out.at_clauses.push(inner);
        } else if let Some(inner) = parse_paren_option(&opt, &["predict", "pr"]) {
            out.predict_raw = Some(inner);
        } else if allow_outcome && parse_paren_option(&opt, &["outcome", "out"]).is_some() {
            out.outcome_raw = parse_paren_option(&opt, &["outcome", "out"]);
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
            out.level = Some(parse_level_option(&inner)?);
        } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
            let v = inner.trim().to_ascii_lowercase();
            if v != "delta" {
                return Err(rc_err(
                    198,
                    format!("vce({inner}) not supported with margins"),
                ));
            }
        } else if matches!(low.as_str(), "atmeans" | "atm") {
            out.atmeans = true;
        } else if low == "post" {
            out.post = true;
        } else if low == "nose" {
            out.nose = true;
        } else if allow_nooffset && matches!(low.as_str(), "nooffset" | "nooff") {
            out.nooffset = true;
        } else if matches!(low.as_str(), "noesample" | "asobserved" | "force") {
            out.noesample = true;
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    Ok(out)
}

/// Enumerate sorted unique observed values of a factor column and select `(base, non_base)`.
/// Honors an explicit `<num>b.<var>` base marker in `term_names` if present in the sample.
pub(super) fn factor_levels_for_dydx(
    ds: &Dataset,
    col: usize,
    rows: &[usize],
    term_names: &[String],
    var_name: &str,
) -> (f64, Vec<f64>) {
    let mut levels: Vec<f64> = rows
        .iter()
        .filter_map(|&r| ds.rows[r][col].as_number())
        .filter(|v| v.is_finite())
        .collect();
    levels.sort_by(|a, b| a.total_cmp(b));
    levels.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    if levels.len() < 2 {
        return (levels.first().copied().unwrap_or(0.0), Vec::new());
    }
    let vl = var_name.to_ascii_lowercase();
    let explicit_base = term_names.iter().find_map(|tn| {
        tn.split('#').find_map(|pt| {
            let (pfx, vn) = pt.split_once('.')?;
            if !vn.eq_ignore_ascii_case(&vl) {
                return None;
            }
            let num_s = pfx
                .strip_suffix('b')
                .or_else(|| pfx.strip_suffix('B'))?;
            num_s.parse::<f64>().ok()
        })
    });
    let base = explicit_base
        .filter(|b| levels.iter().any(|&u| (u - *b).abs() < 1e-9))
        .unwrap_or(levels[0]);
    let non_base = levels
        .into_iter()
        .filter(|&u| (u - base).abs() > 1e-9)
        .collect();
    (base, non_base)
}

/// Precomputed covariate means for `margins, atmeans`.
#[derive(Debug, Clone)]
pub(super) struct AtmeansCtx {
    col_means: HashMap<usize, f64>,
    ind_means: HashMap<(usize, u64), f64>,
    #[allow(dead_code)]
    term_means: Vec<f64>,
}

impl AtmeansCtx {
    fn collect_term_cols(term: &DesignTerm, cols: &mut Vec<usize>, inds: &mut Vec<(usize, f64)>) {
        match term {
            DesignTerm::Continuous(c) => {
                if !cols.contains(c) {
                    cols.push(*c);
                }
            }
            DesignTerm::Indicator { col, level } => {
                if !cols.contains(col) {
                    cols.push(*col);
                }
                let lvl = if *level == 0.0 { 0.0 } else { *level };
                if !inds.iter().any(|&(c, l)| c == *col && (l - lvl).abs() < 1e-9) {
                    inds.push((*col, lvl));
                }
            }
            DesignTerm::Product(parts) => {
                for p in parts {
                    Self::collect_term_cols(p, cols, inds);
                }
            }
        }
    }

    #[allow(dead_code)]
    fn term_uses_any_ov(term: &DesignTerm, ovs: &[(usize, f64)]) -> bool {
        match term {
            DesignTerm::Continuous(c) => ovs.iter().any(|&(oc, _)| oc == *c),
            DesignTerm::Indicator { col, .. } => ovs.iter().any(|&(oc, _)| oc == *col),
            DesignTerm::Product(parts) => parts.iter().any(|p| Self::term_uses_any_ov(p, ovs)),
        }
    }

    pub(super) fn build(ds: &Dataset, terms: &[DesignTerm], rows: &[usize]) -> Self {
        let mut cols = Vec::new();
        let mut inds = Vec::new();
        for t in terms {
            Self::collect_term_cols(t, &mut cols, &mut inds);
        }
        let mut col_means = HashMap::new();
        for c in cols {
            let mut s = 0.0;
            let mut cnt = 0usize;
            for &r in rows {
                if let Some(v) = ds.rows[r][c].as_number() {
                    s += v;
                    cnt += 1;
                }
            }
            if cnt > 0 {
                col_means.insert(c, s / (cnt as f64));
            }
        }
        let mut ind_means = HashMap::new();
        for (c, lvl) in inds {
            let mut s = 0.0;
            let mut cnt = 0usize;
            for &r in rows {
                if let Some(v) = ds.rows[r][c].as_number() {
                    if (v - lvl).abs() < 1e-9 {
                        s += 1.0;
                    }
                    cnt += 1;
                }
            }
            if cnt > 0 {
                let key_lvl = if lvl == 0.0 { 0.0 } else { lvl };
                ind_means.insert((c, key_lvl.to_bits()), s / (cnt as f64));
            }
        }
        let mut term_means = Vec::with_capacity(terms.len());
        for t in terms {
            let mut s = 0.0;
            let mut cnt = 0usize;
            for &r in rows {
                if let Some(v) = t.eval(&ds.rows[r]) {
                    s += v;
                    cnt += 1;
                }
            }
            term_means.push(if cnt > 0 { s / (cnt as f64) } else { 0.0 });
        }
        Self {
            col_means,
            ind_means,
            term_means,
        }
    }

    pub(super) fn col_mean(&self, col: usize) -> f64 {
        self.col_means.get(&col).copied().unwrap_or(0.0)
    }

    fn eval_inner(&self, term: &DesignTerm, ovs: &[(usize, f64)]) -> f64 {
        match term {
            DesignTerm::Continuous(c) => ovs
                .iter()
                .rev()
                .find(|&&(oc, _)| oc == *c)
                .map(|&(_, v)| v)
                .unwrap_or_else(|| self.col_means.get(c).copied().unwrap_or(0.0)),
            DesignTerm::Indicator { col, level } => {
                if let Some(&(_, v)) = ovs.iter().rev().find(|&&(oc, _)| oc == *col) {
                    if (v - *level).abs() < 1e-9 { 1.0 } else { 0.0 }
                } else {
                    let key_lvl = if *level == 0.0 { 0.0 } else { *level };
                    self.ind_means
                        .get(&(*col, key_lvl.to_bits()))
                        .copied()
                        .unwrap_or(0.0)
                }
            }
            DesignTerm::Product(parts) => parts.iter().map(|p| self.eval_inner(p, ovs)).product(),
        }
    }

    pub(super) fn eval_term(&self, _idx: usize, term: &DesignTerm, ovs: &[(usize, f64)]) -> f64 {
        self.eval_inner(term, ovs)
    }
}

pub(super) fn eval_x_atmeans(
    ctx: &AtmeansCtx,
    terms: &[DesignTerm],
    has_cons: bool,
    ovs: &[(usize, f64)],
) -> Vec<f64> {
    let mut x = Vec::with_capacity(terms.len() + usize::from(has_cons));
    for (j, t) in terms.iter().enumerate() {
        x.push(ctx.eval_term(j, t, ovs));
    }
    if has_cons {
        x.push(1.0);
    }
    x
}

/// Expand `at(age=(30(5)70) tenure =(0 5))` into Cartesian list of `(overrides, label)`.
#[allow(clippy::type_complexity)]
pub(super) fn expand_at_grid(
    ds: &Dataset,
    raw: &str,
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    if raw.trim().is_empty() {
        return Err(rc_err(198, "option at() requires a specification"));
    }
    // Normalize `= (` to `=(`
    let cleaned = raw.replace("= (", "=(").replace(" =(", "=(").replace("= ", "=");
    let mut axes: Vec<(String, usize, Vec<f64>)> = Vec::new();
    let mut rest = cleaned.trim();
    while !rest.is_empty() {
        let Some(eq_pos) = rest.find('=') else {
            return Err(rc_err(
                198,
                format!("invalid at() specification: '{rest}'"),
            ));
        };
        let vname = rest[..eq_pos].trim().to_string();
        if vname.is_empty()
            || vname.chars().any(|c| c.is_whitespace() || c == '(' || c == ')')
        {
            return Err(rc_err(
                198,
                format!("invalid at() specification: '{raw}'"),
            ));
        }
        let after = rest[eq_pos + 1..].trim();
        let (val_spec, tail) = if let Some(stripped) = after.strip_prefix('(') {
            let mut depth = 1usize;
            let mut close_pos = None;
            for (idx, ch) in stripped.char_indices() {
                if ch == '(' {
                    depth += 1;
                } else if ch == ')' {
                    depth -= 1;
                    if depth == 0 {
                        close_pos = Some(idx);
                        break;
                    }
                }
            }
            let Some(rp) = close_pos else {
                return Err(rc_err(198, "unbalanced parentheses in at()"));
            };
            (&stripped[..rp], stripped[rp + 1..].trim())
        } else {
            let (tok, tl) = split_word(after);
            (tok, tl.trim())
        };
        let val_spec_trim = val_spec.trim();
        if val_spec_trim.is_empty() {
            return Err(rc_err(
                198,
                format!("invalid at() specification: '{raw}'"),
            ));
        }
        let col = ds.column_index(&vname)?;
        let raw_vals = parse_numlist(val_spec_trim)?;
        let mut vals: Vec<f64> = Vec::with_capacity(raw_vals.len());
        for s in raw_vals {
            let v = s.parse::<f64>().map_err(|_| {
                rc_err(198, format!("invalid numlist '{val_spec_trim}' in at()"))
            })?;
            vals.push(v);
        }
        if vals.is_empty() {
            return Err(rc_err(
                198,
                format!("invalid numlist '{val_spec_trim}' in at()"),
            ));
        }
        axes.push((vname, col, vals));
        rest = tail;
    }
    if axes.is_empty() {
        return Err(rc_err(
            198,
            format!("invalid at() specification: '{raw}'"),
        ));
    }
    let mut combos: Vec<(Vec<(usize, f64)>, String)> = vec![(Vec::new(), String::new())];
    for (vname, col, vals) in axes {
        let mut next = Vec::with_capacity(combos.len() * vals.len());
        for (ovs, lbl) in &combos {
            for &v in &vals {
                let mut nov = ovs.clone();
                nov.push((col, v));
                let nlbl = if lbl.is_empty() {
                    format!("{vname}={}", fmt_margin_num(v))
                } else {
                    format!("{lbl} {vname}={}", fmt_margin_num(v))
                };
                next.push((nov, nlbl));
            }
        }
        combos = next;
    }
    Ok(combos)
}

/// Expand multiple `at(...)` clauses into a flat list of `(overrides, label)` scenarios.
#[allow(clippy::type_complexity)]
pub(super) fn expand_at_clauses(
    ds: &Dataset,
    at_clauses: &[String],
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    if at_clauses.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for cl in at_clauses {
        out.extend(expand_at_grid(ds, cl)?);
    }
    Ok(out)
}

/// Strip `i.` / `ib#.` prefixes and reject `c.` continuous prefixes in a marginlist token.
pub(super) fn strip_marginlist_factor_prefix(tok: &str) -> Result<&str, String> {
    let t = tok.trim();
    if let Some((pfx, rest)) = t.split_once('.') {
        let pl = pfx.trim().to_ascii_lowercase();
        if pl == "c" || pl == "co" {
            return Err(rc_err(
                322,
                format!("{t}: continuous variables not allowed in marginlist"),
            ));
        }
        if pl == "i" || pl.starts_with("ib") || pl.starts_with("in") {
            let v = rest.trim();
            if v.is_empty() {
                return Err(rc_err(198, format!("invalid factor specification '{t}'")));
            }
            return Ok(v);
        }
    }
    Ok(t)
}

/// Expand factor `marginlist` variables into Cartesian `(overrides, label)` cells.
#[allow(clippy::type_complexity)]
pub(super) fn expand_marginlist_levels(
    ds: &Dataset,
    main_vars: &[String],
    rows: &[usize],
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    if main_vars.is_empty() {
        return Ok(Vec::new());
    }
    let mut grids: Vec<Vec<(usize, f64, String)>> = Vec::with_capacity(main_vars.len());
    for raw_mv in main_vars {
        let mv = strip_marginlist_factor_prefix(raw_mv)?;
        let col = ds.column_index(mv)?;
        let mut lvls: Vec<f64> = rows
            .iter()
            .filter_map(|&r| ds.rows[r][col].as_number())
            .filter(|v| v.is_finite())
            .collect();
        lvls.sort_by(|a, b| a.total_cmp(b));
        lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        grids.push(
            lvls.into_iter()
                .map(|v| (col, v, format!("{}.{mv}", fmt_margin_num(v))))
                .collect(),
        );
    }
    let mut combos: Vec<(Vec<(usize, f64)>, String)> = vec![(Vec::new(), String::new())];
    for g in grids {
        let mut nxt = Vec::with_capacity(combos.len() * g.len());
        for (ovs, lbl) in &combos {
            for (c, v, l) in &g {
                let mut no = ovs.clone();
                no.push((*c, *v));
                let nl = if lbl.is_empty() {
                    l.clone()
                } else {
                    format!("{lbl}#{l}")
                };
                nxt.push((no, nl));
            }
        }
        combos = nxt;
    }
    Ok(combos)
}

impl Interpreter {
    pub(super) fn resolve_xt_panel_var(&self, override_opt: Option<&str>) -> Result<String, String> {
        if let Some(ov) = override_opt {
            let trimmed = ov.trim();
            if !trimmed.is_empty() {
                return Ok(trimmed.to_string());
            }
        }
        if let Some(ref pv) = self.panel_var {
            return Ok(pv.clone());
        }
        if let Some(ds) = self.dataset.as_ref() {
            for ch in &ds.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(ch.name(), "_TSpanel" | "iis")
                    && !ch.value().trim().is_empty()
                {
                    return Ok(ch.value().trim().to_string());
                }
            }
        }
        Err(rc_err(459, "panel variable not set; use xtset varname"))
    }

    pub(super) fn resolve_xt_time_var(&self, override_opt: Option<&str>) -> Option<String> {
        if let Some(ov) = override_opt {
            let trimmed = ov.trim();
            if !trimmed.is_empty() {
                return Some(trimmed.to_string());
            }
        }
        if let Some(ref tv) = self.time_var {
            return Some(tv.clone());
        }
        if let Some(ds) = self.dataset.as_ref() {
            for ch in &ds.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(ch.name(), "_TStvar" | "tis")
                    && !ch.value().trim().is_empty()
                {
                    return Some(ch.value().trim().to_string());
                }
            }
        }
        None
    }

    pub(super) fn resolve_xt_delta(&self) -> f64 {
        if let Some(ds) = self.dataset.as_ref() {
            for ch in &ds.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && ch.name() == "_TSdelta"
                {
                    let raw = ch.value().trim();
                    let parsed = raw
                        .parse::<f64>()
                        .ok()
                        .or_else(|| parse_stata_hex_float(raw));
                    if let Some(d) = parsed {
                        if d.is_finite() && d > 0.0 {
                            return d;
                        }
                    }
                }
            }
        }
        1.0
    }

    /// Store `xt*` panel group summary scalars (`N_g`, `g_min`, `g_avg`, `g_max`, `ivar`, `tvar`).
    pub(super) fn compute_group_stats_from_mask(
        ds: &Dataset,
        panel_col: usize,
        sample_mask: &[bool],
    ) -> (usize, usize, f64, usize) {
        let mut counts: HashMap<crate::xt::PanelKey, usize> = HashMap::new();
        for (r, &s) in sample_mask.iter().enumerate() {
            if !s {
                continue;
            }
            if let Some(pk) = crate::xt::PanelKey::from_cell(&ds.rows[r][panel_col]) {
                *counts.entry(pk).or_insert(0) += 1;
            }
        }
        let n_g = counts.len();
        if n_g == 0 {
            return (0, 0, 0.0, 0);
        }
        let mut g_min = usize::MAX;
        let mut g_max = 0usize;
        let mut sum = 0usize;
        for c in counts.values() {
            g_min = g_min.min(*c);
            g_max = g_max.max(*c);
            sum += *c;
        }
        (n_g, g_min, sum as f64 / n_g as f64, g_max)
    }

    /// Format a `quadchk` Difference / Relative difference value in Stata `%10.0g` style
    /// (no leading zero before `.` for `1e-5 <= |v| < 1`, scientific `e-06` for smaller values).
    fn fmt_quadchk_g(v: f64) -> String {
        if !v.is_finite() {
            return ".".to_string();
        }
        if v == 0.0 {
            return "0".to_string();
        }
        let av = v.abs();
        if !(1e-5..1e8).contains(&av) {
            let s = format!("{v:.3e}");
            if let Some((mant, exp_s)) = s.split_once('e') {
                let exp: i32 = exp_s.parse().unwrap_or(0);
                format!("{mant}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
            } else {
                s
            }
        } else if av < 1.0 {
            let s = format!("{v:.8}");
            let trimmed = s.trim_end_matches('0').trim_end_matches('.');
            if let Some(rest) = trimmed.strip_prefix("-0.") {
                format!("-.{rest}")
            } else if let Some(rest) = trimmed.strip_prefix("0.") {
                format!(".{rest}")
            } else {
                trimmed.to_string()
            }
        } else {
            let int_digits = (av.log10().floor() as i32 + 1).max(1) as usize;
            let dec = 8usize.saturating_sub(int_digits);
            let s = format!("{v:.dec$}");
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        }
    }

    /// `quadchk` sensitivity check for quadrature-based RE panel estimators.
    pub(super) fn exec_quadchk(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(spec) = self.last_quadchk.clone() else {
            return Err(rc_err(
                301,
                "last estimates not found or do not support quadchk",
            ));
        };
        let active_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let active_cmd2 = self
            .e_results
            .get("cmd2")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let active_model = self
            .e_results
            .get("model")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        if (active_cmd != spec.cmd && active_cmd2 != spec.cmd)
            || matches!(active_model, "fe" | "pa")
        {
            self.last_quadchk = None;
            return Err(rc_err(
                301,
                "quadchk is not applicable to the active estimation results",
            ));
        }
        let (main, options) = split_comma(rest);
        let mut nooutput = false;
        let mut nofrom = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nooutput") || opt.eq_ignore_ascii_case("noout") {
                nooutput = true;
            } else if opt.eq_ignore_ascii_case("nofrom") {
                nofrom = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let raw_toks = split_names(main);
        if raw_toks.len() == 1 || raw_toks.len() > 2 {
            return Err(rc_err(
                198,
                "quadchk takes either zero or two integer quadrature point counts",
            ));
        }
        let mut pts_toks: Vec<usize> = Vec::with_capacity(raw_toks.len());
        for s in raw_toks {
            let n = s
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid quadrature points '{s}'")))?;
            if n < 2 {
                return Err(rc_err(198, "quadrature points must be at least 2"));
            }
            pts_toks.push(n);
        }
        let def_p1 = ((2 * spec.intpoints + 1) / 3).max(4);
        let def_p2 = (4 * spec.intpoints + 1) / 3;
        let (p1, p2) = match pts_toks.as_slice() {
            [] => (def_p1, def_p2),
            [a, b] => (*a, *b),
            _ => unreachable!(),
        };
        let saved_e = self.e_results.clone();
        let saved_em = self.e_matrices.clone();
        let saved_b = self.b_coefs.clone();
        let saved_se = self.se_coefs.clone();
        let saved_reg = self.last_regression.clone();
        let saved_es = self.e_sample.clone();
        let saved_xt = self.snapshot_xt_est_state();
        let saved_rm = self.r_matrices.clone();
        let saved_dc = self.data_changed;

        let sample_var = if let Some(ds) = self.dataset.as_mut() {
            let active_mask = self
                .e_sample
                .as_deref()
                .filter(|m| m.len() == ds.row_count())
                .or_else(|| {
                    if spec.mask.len() == ds.row_count() {
                        Some(spec.mask.as_slice())
                    } else {
                        None
                    }
                });
            let Some(mask_slice) = active_mask else {
                return Err(rc_err(
                    459,
                    "estimation sample does not match current dataset; cannot run quadchk",
                ));
            };
            if !mask_slice.iter().any(|&k| k) {
                return Err(rc_err(2000, "no observations"));
            }
            if mask_slice.iter().any(|&k| !k) {
                let vname = format!("__quadchk_s_{}", self.temp_counter);
                self.temp_counter += 1;
                let col: Vec<Cell> = mask_slice
                    .iter()
                    .map(|&k| Cell::Number(if k { 1.0 } else { 0.0 }))
                    .collect();
                ds.add_variable(vname.clone(), VariableType::Byte, col)?;
                Some(vname)
            } else {
                None
            }
        } else {
            return Err(rc_err(3, "no variables defined"));
        };

        let refit = |interp: &mut Interpreter, nq: usize, svar: Option<&str>| -> Result<(f64, Vec<f64>), String> {
            let mut cmd = format!(
                "{} {} {}",
                spec.cmd,
                spec.depvar,
                spec.rhs_tokens.join(" ")
            );
            if let Some(sv) = svar {
                cmd.push_str(&format!(" if {sv} == 1"));
            }
            let mut opts_parts: Vec<String> = Vec::new();
            opts_parts.push(format!("i({})", spec.panel_var));
            opts_parts.push(format!("intmethod({})", spec.intmethod.as_str()));
            opts_parts.push(format!("intpoints({nq})"));
            if nooutput {
                opts_parts.push("nolog".to_string());
            }
            if spec.noconstant {
                opts_parts.push("noconstant".to_string());
            }
            if let Some(ref ov) = spec.offset_var {
                if spec.offset_is_log {
                    opts_parts.push(format!("exposure({ov})"));
                } else {
                    opts_parts.push(format!("offset({ov})"));
                }
            }
            for (k, v) in &spec.extra_opts {
                if k.eq_ignore_ascii_case("intmethod")
                    || k.eq_ignore_ascii_case("intpoints")
                    || k.eq_ignore_ascii_case("vce")
                    || k.eq_ignore_ascii_case("or")
                    || k.eq_ignore_ascii_case("irr")
                    || k.eq_ignore_ascii_case("i")
                {
                    continue;
                }
                if v.is_empty() {
                    opts_parts.push(k.clone());
                } else {
                    opts_parts.push(format!("{k}({v})"));
                }
            }
            if !opts_parts.is_empty() {
                cmd.push_str(", ");
                cmd.push_str(&opts_parts.join(" "));
            }
            if !quiet {
                println!("Refitting model intpoints() = {nq}");
            }
            if !nofrom && !spec.orig_raw_theta.is_empty() {
                interp.quadchk_init_override = Some(spec.orig_raw_theta.clone());
            } else {
                interp.quadchk_init_override = None;
            }
            let exec_res = interp.exec_command(&cmd, quiet || nooutput);
            interp.quadchk_init_override = None;
            exec_res?;
            let ll = interp
                .e_results
                .get("ll")
                .and_then(Cell::as_number)
                .unwrap_or(f64::NAN);
            let coefs = interp
                .e_matrices
                .get("b")
                .map(|m| m.data.clone())
                .or_else(|| interp.last_regression.as_ref().map(|r| r.coefs.clone()))
                .unwrap_or_default();
            Ok((ll, coefs))
        };

        let r1 = refit(self, p1, sample_var.as_deref());
        let r2 = if r1.is_ok() {
            refit(self, p2, sample_var.as_deref())
        } else {
            Ok((f64::NAN, Vec::new()))
        };

        if let (Some(sv), Some(ds)) = (&sample_var, self.dataset.as_mut()) {
            let _ = ds.drop_variable(sv);
        }
        self.data_changed = saved_dc;
        // Restore original estimation results
        self.e_results = saved_e;
        self.e_matrices = saved_em;
        self.b_coefs = saved_b;
        self.se_coefs = saved_se;
        self.last_regression = saved_reg;
        self.e_sample = saved_es;
        self.restore_xt_est_state(saved_xt);
        self.r_matrices = saved_rm;
        self.quadchk_init_override = None;

        let (ll1, b1) = r1?;
        let (ll2, b2) = r2?;

        if !quiet {
            println!();
            println!("{:^72}", "Quadrature check");
            println!();
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}",
                "", "Fitted", "Comparison", "Comparison"
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}",
                "", "quadrature", "quadrature", "quadrature"
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}",
                "",
                format!("{} points", spec.intpoints),
                format!("{p1} points"),
                format!("{p2} points")
            );
            println!("{:-<76}", "");
            let rel = |orig: f64, diff: f64| {
                if orig.abs() > 1e-30 {
                    diff / orig
                } else {
                    0.0
                }
            };
            let d1_ll = ll1 - spec.orig_ll;
            let d2_ll = ll2 - spec.orig_ll;
            println!(
                "{:<14}{:>15.4}  {:>15.4}  {:>15.4}",
                "Log", spec.orig_ll, ll1, ll2
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}  Difference",
                "likelihood",
                "",
                Self::fmt_quadchk_g(d1_ll),
                Self::fmt_quadchk_g(d2_ll)
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}  Relative difference",
                "",
                "",
                Self::fmt_quadchk_g(rel(spec.orig_ll, d1_ll)),
                Self::fmt_quadchk_g(rel(spec.orig_ll, d2_ll))
            );
            let dep = &spec.depvar;
            for (i, pname) in spec.orig_param_names.iter().enumerate() {
                println!();
                let v0 = spec.orig_coefs.get(i).copied().unwrap_or(f64::NAN);
                let v1 = b1.get(i).copied().unwrap_or(f64::NAN);
                let v2 = b2.get(i).copied().unwrap_or(f64::NAN);
                let d1 = v1 - v0;
                let d2 = v2 - v0;
                let (eq_hdr, bare) = if let Some((eq, nm)) = pname.split_once(':') {
                    (format!("{eq}:"), nm.to_string())
                } else if let Some(rest_p) = pname.strip_prefix('/') {
                    ("/:".to_string(), rest_p.to_string())
                } else {
                    let eq_base = if spec.cmd == "xtintreg" || dep.contains(' ') {
                        "model"
                    } else {
                        dep.as_str()
                    };
                    let eq_trunc = if eq_base.len() > 13 { &eq_base[..13] } else { eq_base };
                    (format!("{eq_trunc}:"), pname.clone())
                };
                println!(
                    "{eq_hdr:<14}{:>15}  {:>15}  {:>15}",
                    Self::fmt_quadchk_g(v0),
                    Self::fmt_quadchk_g(v1),
                    Self::fmt_quadchk_g(v2)
                );
                println!(
                    "{bare:>14}{:>15}  {:>15}  {:>15}  Difference",
                    "",
                    Self::fmt_quadchk_g(d1),
                    Self::fmt_quadchk_g(d2)
                );
                println!(
                    "{:<14}{:>15}  {:>15}  {:>15}  Relative difference",
                    "",
                    "",
                    Self::fmt_quadchk_g(rel(v0, d1)),
                    Self::fmt_quadchk_g(rel(v0, d2))
                );
            }
            println!("{:-<76}", "");
        }
        Ok(())
    }

    /// Post custom `[XT]` `margins` results into `e()` (for `margins, post`).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn post_xt_margins_to_eclass(
        &mut self,
        names: &[String],
        vals: &[f64],
        ses: &[f64],
        v_out: &[Vec<f64>],
        n_obs: usize,
        level: f64,
    ) {
        let est_cmd = self
            .e_results
            .get("cmd2")
            .or_else(|| self.e_results.get("cmd"))
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let saved_sample = self
            .e_sample
            .clone()
            .or_else(|| self.last_regression.as_ref().map(|r| r.sample_mask.clone()))
            .unwrap_or_default();
        let k = names.len();
        let mut b_mat = StataMatrix::new(1, k, vals.to_vec());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = names.to_vec();
        let mut v_flat = Vec::with_capacity(k * k);
        for row in v_out {
            v_flat.extend_from_slice(row);
        }
        let mut v_mat = StataMatrix::new(k, k, v_flat);
        v_mat.row_names = names.to_vec();
        v_mat.col_names = names.to_vec();
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for j in 0..k {
            b_map.insert(names[j].clone(), vals[j]);
            se_map.insert(names[j].clone(), ses[j]);
        }
        let posted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: 0,
            depvar_name: String::new(),
            term_names: names.to_vec(),
            terms: Vec::new(),
            coefs: vals.to_vec(),
            ses: ses.to_vec(),
            vcov: v_out.to_vec(),
            noconstant: true,
            sample_mask: saved_sample.clone(),
            n_obs,
            df_m: k,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: k,
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.e_results
            .insert("est_cmd".to_string(), Cell::String(est_cmd));
        self.e_results
            .insert("N".to_string(), Cell::Number(n_obs as f64));
        self.e_results
            .insert("level".to_string(), Cell::Number(level));
        self.e_results
            .insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(saved_sample);
        self.last_regression = Some(posted);
    }

    /// Build panel-to-cluster integer IDs while enforcing that every panel is nested
    /// within a single non-missing cluster (`r(498)` otherwise).
    pub(super) fn build_nested_panel_clusters(
        ds: &Dataset,
        pmap: &BTreeMap<crate::xt::PanelKey, Vec<usize>>,
        cl_col: Option<usize>,
    ) -> Result<(Vec<usize>, usize), String> {
        let mut cl_map: HashMap<crate::xt::PanelKey, usize> = HashMap::new();
        let mut cl_ids = Vec::with_capacity(pmap.len());
        for (pk, grp) in pmap {
            let ck = if let Some(cc) = cl_col {
                let first = ds
                    .rows
                    .get(grp[0])
                    .and_then(|r| r.get(cc))
                    .and_then(crate::xt::PanelKey::from_cell)
                    .ok_or_else(|| rc_err(498, "missing cluster value"))?;
                for &ri in &grp[1..] {
                    let cur = ds
                        .rows
                        .get(ri)
                        .and_then(|r| r.get(cc))
                        .and_then(crate::xt::PanelKey::from_cell)
                        .ok_or_else(|| rc_err(498, "missing cluster value"))?;
                    if cur != first {
                        return Err(rc_err(498, "panels are not nested within clusters"));
                    }
                }
                first
            } else {
                pk.clone()
            };
            let next_id = cl_map.len();
            cl_ids.push(*cl_map.entry(ck).or_insert(next_id));
        }
        Ok((cl_ids, cl_map.len()))
    }

    /// Re-export helper for delta parsing inside `xt/explore.rs`.
    pub(super) fn parse_xt_delta(raw: &str, unit: &str) -> Result<f64, String> {
        parse_delta_spec(raw, unit)
    }
}
