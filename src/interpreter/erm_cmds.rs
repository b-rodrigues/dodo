//! Interpreter handlers for Stata 19 Extended Regression Models (`[ERM]`):
//! `eregress`, `xteregress`, `eintreg`, `xteintreg`, `eprobit`, `xteprobit`,
//! `eoprobit`, `xteoprobit`, plus `erm_estat` (`estat teffects`), ERM `predict`,
//! and ERM `margins`.

use std::collections::HashMap;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::erm::{
    fit_erm, triangularize_equations, BoundSpec, ErmAsfMode, ErmBuildInput, ErmCmdKind, ErmEqKind,
    ErmEqRole, ErmEqSpec, ErmFitOptions, ErmFittedModel, ErmLinearConstraint,
    ErmMarginItem,
    ErmParamDisplay, ErmPoFactor, ErmPredStat, ErmPredictSpec, ErmTerm, ErmTreatmentInfo,
    ErmVceSpec,
};
use crate::errors::rc_err;
use crate::expression::evaluate;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::{
    chi2_sf, normal_cdf, normal_inv_cdf, FittedRegression, ModelKind, VceMode,
};

use super::coef_table;
use super::parser::{expand_varlist_columns, parse_in_range, parse_paren_option, split_comma, split_qualifiers};
use super::{split_names, Interpreter};

// ---------------------------------------------------------------------------
// Parsing helpers
// ---------------------------------------------------------------------------

/// Format a numeric level compactly (e.g. `1.0` -> `"1"`, `2.5` -> `"2.5"`).
fn fmt_lv(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

/// Format Stata-style comma-separated integer (`1528` -> `"1,528"`).
fn fmt_int_comma(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// Format coefficient/SE matching Stata `%9.0g` / `%10.7f` compact style (no leading zero on `|x| < 1`).
fn fmt_stata_num(v: f64, decimals: usize) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v.abs() < 1e-12 {
        return "0".to_string();
    }
    if v.abs() >= 1e7 || (v.abs() < 1e-4 && v.abs() > 0.0) {
        return coef_table::fmt_g(v, 9);
    }
    let s = format!("{v:.decimals$}");
    let trimmed = if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    };
    if let Some(rest) = trimmed.strip_prefix("0.") {
        format!(".{rest}")
    } else if let Some(rest) = trimmed.strip_prefix("-0.") {
        format!("-.{rest}")
    } else {
        trimmed
    }
}

/// Format coefficient width matching Stata 7 significant digits.
fn fmt_coef(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let av = v.abs();
    if av >= 1e7 {
        return coef_table::fmt_g(v, 9);
    }
    if av < 1e-5 {
        return format!("{v:.7}");
    }
    let dec = if av >= 100.0 {
        5
    } else if av >= 10.0 {
        6
    } else {
        7
    };
    fmt_stata_num(v, dec)
}

/// Extract value label map for a variable in `ds`.
fn var_value_label_map(ds: &Dataset, col: usize) -> HashMap<i64, String> {
    let mut out = HashMap::new();
    let Some(vm) = ds.variables.get(col) else {
        return out;
    };
    if vm.value_label.is_empty() {
        return out;
    }
    let lbl_name = &vm.value_label;
    if let Some(set) = ds.value_labels.iter().find(|s| s.name() == lbl_name) {
        for entry in set.entries() {
            out.insert(entry.value() as i64, entry.label().to_string());
        }
    }
    out
}

/// Sorted unique finite numeric values of column `col` over `rows`.
fn sorted_unique_levels(ds: &Dataset, col: usize, rows: &[usize]) -> Vec<f64> {
    let mut vals: Vec<f64> = rows
        .iter()
        .filter_map(|&r| ds.rows.get(r)?.get(col)?.as_number())
        .filter(|v| v.is_finite())
        .collect();
    vals.sort_by(|a, b| a.total_cmp(b));
    vals.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    vals
}

/// Resolve a level token (numeric literal, `#k`, or value label string) to a numeric level.
fn resolve_level_token(
    tok: &str,
    levels: &[f64],
    lbl_map: Option<&HashMap<i64, String>>,
) -> Result<f64, String> {
    let t = tok.trim().trim_matches('"');
    if let Some(idx_s) = t.strip_prefix('#') {
        let k: usize = idx_s
            .parse()
            .map_err(|_| rc_err(198, format!("invalid level index {t}")))?;
        if k == 0 || k > levels.len() {
            return Err(rc_err(198, format!("level #{k} out of range (1..={})", levels.len())));
        }
        return Ok(levels[k - 1]);
    }
    if let Ok(v) = t.parse::<f64>() {
        if levels.iter().any(|&lv| (lv - v).abs() < 1e-9) {
            return Ok(v);
        }
        return Err(rc_err(198, format!("level {v} not found")));
    }
    if let Some(m) = lbl_map {
        for (&k, lbl) in m {
            if lbl.eq_ignore_ascii_case(t) {
                let kv = k as f64;
                if levels.iter().any(|&lv| (lv - kv).abs() < 1e-9) {
                    return Ok(kv);
                }
            }
        }
    }
    Err(rc_err(198, format!("invalid level specification '{t}'")))
}

/// Parse an option token whose value may contain nested parentheses (e.g., `endogenous(...)`).
fn split_erm_option_tokens(opts: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    let mut in_quote = false;
    for ch in opts.chars() {
        match ch {
            '"' => {
                in_quote = !in_quote;
                cur.push(ch);
            }
            '(' if !in_quote => {
                depth += 1;
                cur.push(ch);
            }
            ')' if !in_quote => {
                depth = depth.saturating_sub(1);
                cur.push(ch);
            }
            ' ' | '\t' if !in_quote && depth == 0 => {
                if !cur.trim().is_empty() {
                    out.push(cur.trim().to_string());
                    cur.clear();
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.trim().is_empty() {
        out.push(cur.trim().to_string());
    }
    out
}

/// Split `lhs = rhs [, subopts]` inside an ERM extension option.
fn split_eq_and_subopts(inner: &str) -> (String, String, String) {
    let (main, subopts) = split_comma(inner);
    if let Some(eq_pos) = main.find('=') {
        (
            main[..eq_pos].trim().to_string(),
            main[eq_pos + 1..].trim().to_string(),
            subopts.trim().to_string(),
        )
    } else {
        (main.trim().to_string(), String::new(), subopts.trim().to_string())
    }
}

/// Represents a parsed atomic factor/continuous token in an ERM RHS.
#[derive(Debug, Clone)]
enum RhsAtom {
    Cont { col: usize, name: String },
    FactorAll { col: usize, name: String, levels: Vec<f64>, base: f64, omit_base: bool },
    FactorSingle { col: usize, name: String, level: f64 },
}

/// Parse a single Stata factor-variable expression atom like `age`, `c.age`, `i.hscomp`, `2.race`, `ibn.college`.
fn parse_rhs_atom(ds: &Dataset, tok: &str, rows: &[usize]) -> Result<RhsAtom, String> {
    let t = tok.trim();
    if let Some((prefix, vname)) = t.split_once('.') {
        let p_low = prefix.to_ascii_lowercase();
        let col = ds
            .column_index(vname)
            .map_err(|_| rc_err(111, format!("variable {vname} not found")))?;
        let canon = ds.variables[col].name.clone();
        if p_low == "c" {
            return Ok(RhsAtom::Cont { col, name: canon });
        }
        if p_low == "i" || p_low == "ib" || p_low == "ibfirst" || p_low == "ib(first)" {
            let levels = sorted_unique_levels(ds, col, rows);
            let base = levels.first().copied().unwrap_or(0.0);
            return Ok(RhsAtom::FactorAll { col, name: canon, levels, base, omit_base: true });
        }
        if p_low == "ibn" || p_low == "bn" || p_low == "ibnone" || p_low == "ib(none)" {
            let levels = sorted_unique_levels(ds, col, rows);
            let base = levels.first().copied().unwrap_or(0.0);
            return Ok(RhsAtom::FactorAll { col, name: canon, levels, base, omit_base: false });
        }
        if p_low == "iblast" || p_low == "ib(last)" {
            let levels = sorted_unique_levels(ds, col, rows);
            let base = levels.last().copied().unwrap_or(0.0);
            return Ok(RhsAtom::FactorAll { col, name: canon, levels, base, omit_base: true });
        }
        if let Some(num_s) = p_low.strip_prefix("ib") {
            let levels = sorted_unique_levels(ds, col, rows);
            let base = num_s
                .trim_matches(|c| c == '(' || c == ')')
                .parse::<f64>()
                .unwrap_or_else(|_| levels.first().copied().unwrap_or(0.0));
            return Ok(RhsAtom::FactorAll { col, name: canon, levels, base, omit_base: true });
        }
        if let Ok(lv) = prefix.parse::<f64>() {
            return Ok(RhsAtom::FactorSingle { col, name: canon, level: lv });
        }
        // Fallback: check if `ib#` or `o.`
        return Err(rc_err(198, format!("unsupported factor term '{t}'")));
    }
    let col = ds
        .column_index(t)
        .map_err(|_| rc_err(111, format!("variable {t} not found")))?;
    let canon = ds.variables[col].name.clone();
    Ok(RhsAtom::Cont { col, name: canon })
}

/// A parsed single RHS product element (before expanding factor levels).
#[derive(Debug, Clone)]
struct RhsFactorTerm {
    atoms: Vec<RhsAtom>,
}

/// Expand a Stata RHS varlist (supporting `c.a##c.b`, `i.a#c.b`, `i.a`, `2.race`, plain vars)
/// into concrete `(Vec<RhsFactorTerm>, Vec<usize> raw_cols)`.
fn parse_rhs_varlist(ds: &Dataset, rhs: &str, rows: &[usize]) -> Result<(Vec<RhsFactorTerm>, Vec<usize>), String> {
    let mut out = Vec::new();
    let mut raw_cols = Vec::new();
    let tokens: Vec<&str> = rhs.split_whitespace().collect();
    for tok in tokens {
        if tok.contains("##") {
            let parts: Vec<&str> = tok.split("##").collect();
            let mut parsed_parts = Vec::with_capacity(parts.len());
            for p in parts {
                let a = parse_rhs_atom(ds, p, rows)?;
                let c = match &a {
                    RhsAtom::Cont { col, .. }
                    | RhsAtom::FactorAll { col, .. }
                    | RhsAtom::FactorSingle { col, .. } => *col,
                };
                if !raw_cols.contains(&c) {
                    raw_cols.push(c);
                }
                parsed_parts.push(a);
            }
            // Generate all non-empty subsets in Stata order: main effects then interactions
            // Deduplicate terms (e.g. `c.age##c.age` yields `[c.age, c.age#c.age]`).
            let atom_key = |a: &RhsAtom| -> (u8, usize, i64) {
                match a {
                    RhsAtom::Cont { col, .. } => (0, *col, 0),
                    RhsAtom::FactorAll { col, .. } => (1, *col, 0),
                    RhsAtom::FactorSingle { col, level, .. } => (2, *col, (*level * 1e6).round() as i64),
                }
            };
            let mut seen_keys: Vec<Vec<(u8, usize, i64)>> = Vec::new();
            let m = parsed_parts.len();
            for sz in 1..=m {
                let mut idx: Vec<usize> = (0..sz).collect();
                loop {
                    let atoms: Vec<RhsAtom> = idx.iter().map(|&i| parsed_parts[i].clone()).collect();
                    let mut key: Vec<(u8, usize, i64)> = atoms.iter().map(&atom_key).collect();
                    key.sort();
                    if !seen_keys.contains(&key) {
                        seen_keys.push(key);
                        out.push(RhsFactorTerm { atoms });
                    }
                    // next combination
                    let mut pos = sz;
                    while pos > 0 {
                        pos -= 1;
                        if idx[pos] != pos + m - sz {
                            break;
                        }
                    }
                    if pos == 0 && idx[0] == m - sz {
                        break;
                    }
                    idx[pos] += 1;
                    for j in (pos + 1)..sz {
                        idx[j] = idx[j - 1] + 1;
                    }
                }
            }
        } else if tok.contains('#') {
            let parts: Vec<&str> = tok.split('#').collect();
            let mut atoms = Vec::with_capacity(parts.len());
            for p in parts {
                let a = parse_rhs_atom(ds, p, rows)?;
                let c = match &a {
                    RhsAtom::Cont { col, .. }
                    | RhsAtom::FactorAll { col, .. }
                    | RhsAtom::FactorSingle { col, .. } => *col,
                };
                if !raw_cols.contains(&c) {
                    raw_cols.push(c);
                }
                atoms.push(a);
            }
            out.push(RhsFactorTerm { atoms });
        } else if !tok.contains('.')
            && (tok.contains('*')
                || tok.contains('?')
                || tok.contains('-')
                || tok.eq_ignore_ascii_case("_all"))
        {
            let cols = expand_varlist_columns(ds, tok)
                .map_err(|e| rc_err(111, e))?;
            for c in cols {
                if !raw_cols.contains(&c) {
                    raw_cols.push(c);
                }
                let canon = ds.variables[c].name.clone();
                out.push(RhsFactorTerm {
                    atoms: vec![RhsAtom::Cont { col: c, name: canon }],
                });
            }
        } else if tok.split_once('.').is_some_and(|(_, pat)| {
            pat.contains('*')
                || pat.contains('?')
                || pat.contains('-')
                || pat.eq_ignore_ascii_case("_all")
        }) {
            let (prefix, pat) = tok.split_once('.').unwrap();
            let cols = expand_varlist_columns(ds, pat)
                .map_err(|e| rc_err(111, e))?;
            for c in cols {
                let a = parse_rhs_atom(ds, &format!("{prefix}.{}", ds.variables[c].name), rows)?;
                if !raw_cols.contains(&c) {
                    raw_cols.push(c);
                }
                out.push(RhsFactorTerm { atoms: vec![a] });
            }
        } else {
            let a = parse_rhs_atom(ds, tok, rows)?;
            let c = match &a {
                RhsAtom::Cont { col, .. }
                | RhsAtom::FactorAll { col, .. }
                | RhsAtom::FactorSingle { col, .. } => *col,
            };
            if !raw_cols.contains(&c) {
                raw_cols.push(c);
            }
            out.push(RhsFactorTerm { atoms: vec![a] });
        }
    }
    Ok((out, raw_cols))
}

/// Expand a list of `RhsFactorTerm`s into concrete `(terms, displays)`, optionally crossing
/// every term with treatment `t` (`ibn.t` with no constant) for ERM treatment models.
fn expand_terms_to_design(
    _ds: &Dataset,
    eq_name: &str,
    rhs_terms: &[RhsFactorTerm],
    noconstant: bool,
    treat_interact: Option<(usize, &str, &[f64], bool)>,
    value_label_maps: &HashMap<String, HashMap<i64, String>>,
) -> (Vec<ErmTerm>, Vec<ErmParamDisplay>) {
    let mut terms = Vec::new();
    let mut displays = Vec::new();

    let fmt_val = |vname: &str, lv: f64| -> String {
        value_label_maps
            .get(vname)
            .and_then(|m| m.get(&(lv.round() as i64)))
            .cloned()
            .unwrap_or_else(|| fmt_lv(lv))
    };

    let expand_single = |ft: &RhsFactorTerm,
                         extra_treat: Option<(usize, &str, &[f64])>,
                         terms: &mut Vec<ErmTerm>,
                         displays: &mut Vec<ErmParamDisplay>| {
        // Build Cartesian product of non-base levels for each atom
        let mut choices: Vec<Vec<(ErmTerm, String, String, bool)>> = Vec::new();
        for atom in &ft.atoms {
            match atom {
                RhsAtom::Cont { col, name } => {
                    choices.push(vec![(
                        ErmTerm::Var(*col),
                        format!("c.{name}"),
                        format!("c.{name}"),
                        false,
                    )]);
                }
                RhsAtom::FactorSingle { col, name, level } => {
                    let lbl = fmt_val(name, *level);
                    choices.push(vec![(
                        ErmTerm::Ind { col: *col, level: *level },
                        format!("{}.{name}", fmt_lv(*level)),
                        lbl,
                        true,
                    )]);
                }
                RhsAtom::FactorAll { col, name, levels, base, omit_base } => {
                    let mut cvec = Vec::new();
                    for &lv in levels {
                        if *omit_base && (lv - *base).abs() < 1e-9 {
                            continue;
                        }
                        let lbl = fmt_val(name, lv);
                        cvec.push((
                            ErmTerm::Ind { col: *col, level: lv },
                            format!("{}.{name}", fmt_lv(lv)),
                            lbl,
                            true,
                        ));
                    }
                    choices.push(cvec);
                }
            }
        }
        if let Some((tcol, tname, tlevels)) = extra_treat {
            let mut tvec = Vec::new();
            for &lv in tlevels {
                let lbl = fmt_val(tname, lv);
                tvec.push((
                    ErmTerm::Ind { col: tcol, level: lv },
                    format!("{}.{tname}", fmt_lv(lv)),
                    lbl,
                    true,
                ));
            }
            choices.push(tvec);
        }
        if choices.iter().any(|c| c.is_empty()) {
            return;
        }
        // Build group header name
        let has_factor = choices.iter().any(|c| c[0].3);
        let group_hdr = if has_factor {
            let mut parts: Vec<String> = ft
                .atoms
                .iter()
                .map(|a| match a {
                    RhsAtom::Cont { name, .. } => format!("c.{name}"),
                    RhsAtom::FactorAll { name, .. } | RhsAtom::FactorSingle { name, .. } => name.clone(),
                })
                .collect();
            if let Some((_, tname, _)) = extra_treat {
                parts.push(tname.to_string());
            }
            // Match Stata `program#c.income`, `roommate#program`, `college#c.age#c.age`
            if parts.len() == 1 {
                Some(parts[0].clone())
            } else {
                Some(parts.join("#"))
            }
        } else {
            None
        };

        let mut idxs = vec![0usize; choices.len()];
        loop {
            let mut prod_parts = Vec::with_capacity(choices.len());
            let mut cname_parts = Vec::with_capacity(choices.len());
            let mut rlbl_parts = Vec::new();
            for (d, &ci) in idxs.iter().enumerate() {
                let (ref et, ref cn, ref rl, is_fac) = choices[d][ci];
                prod_parts.push(et.clone());
                cname_parts.push(cn.clone());
                if is_fac {
                    rlbl_parts.push(rl.clone());
                }
            }
            let term = if prod_parts.len() == 1 {
                prod_parts.pop().unwrap()
            } else {
                ErmTerm::Prod(prod_parts)
            };
            let coef_name = if cname_parts.len() == 1 {
                cname_parts[0]
                    .strip_prefix("c.")
                    .unwrap_or(&cname_parts[0])
                    .to_string()
            } else {
                cname_parts.join("#")
            };
            let row_label = if rlbl_parts.is_empty() {
                coef_name.clone()
            } else {
                rlbl_parts.join("#")
            };
            terms.push(term);
            displays.push(ErmParamDisplay {
                eq_name: eq_name.to_string(),
                coef_name,
                group_header: group_hdr.clone(),
                row_label,
                is_slope: true,
                is_cons: false,
            });
            // Increment Cartesian indices
            let mut pos = choices.len();
            while pos > 0 {
                pos -= 1;
                idxs[pos] += 1;
                if idxs[pos] < choices[pos].len() {
                    break;
                }
                idxs[pos] = 0;
                if pos == 0 {
                    return;
                }
            }
        }
    };

    let extra_treat = treat_interact.map(|(c, n, l, _)| (c, n, l));
    for ft in rhs_terms {
        expand_single(ft, extra_treat, &mut terms, &mut displays);
    }
    if let Some((tcol, tname, tlevels, true)) = treat_interact {
        // Treatment-specific intercepts `ibn.t`
        for &lv in tlevels {
            let lbl = fmt_val(tname, lv);
            terms.push(ErmTerm::Ind { col: tcol, level: lv });
            displays.push(ErmParamDisplay {
                eq_name: eq_name.to_string(),
                coef_name: format!("{}.{tname}", fmt_lv(lv)),
                group_header: Some(tname.to_string()),
                row_label: lbl,
                is_slope: true,
                is_cons: true,
            });
        }
    } else if !noconstant {
        terms.push(ErmTerm::Const);
        displays.push(ErmParamDisplay {
            eq_name: eq_name.to_string(),
            coef_name: "_cons".to_string(),
            group_header: None,
            row_label: "_cons".to_string(),
            is_slope: false,
            is_cons: true,
        });
    }
    (terms, displays)
}

/// Parse a `BoundSpec` from a string token (number or variable name).
fn parse_bound_spec(ds: &Dataset, tok: &str) -> Result<Option<BoundSpec>, String> {
    let t = tok.trim();
    if t.is_empty() || t == "." || (t.starts_with('.') && t.len() == 2 && t.chars().nth(1).is_some_and(|c| c.is_ascii_alphabetic())) {
        return Ok(None);
    }
    if let Ok(v) = t.parse::<f64>() {
        return Ok(Some(BoundSpec::Const(v)));
    }
    let col = ds
        .variable_index(t)
        .ok_or_else(|| rc_err(111, format!("variable {t} not found")))?;
    let canon = ds.variables[col].name.clone();
    Ok(Some(BoundSpec::Col(col, canon)))
}

/// Build a synthetic `FittedRegression` matching an `ErmFittedModel`'s `e(b)` and `e(V)`
/// so existing `test`, `lincom`, `nlcom`, `estimates table`, etc. operate seamlessly.
pub(super) fn build_companion_regression(model: &ErmFittedModel) -> FittedRegression {
    let p = model.b.len();
    let main_name = &model.equations[model.main_idx].name;
    let depvar_col = model.equations[model.main_idx].depvar_col;
    let term_names: Vec<String> = model
        .user_meta
        .iter()
        .map(|m| {
            if m.eq_name == "/" {
                m.coef_name.clone()
            } else {
                format!("{}:{}", m.eq_name, m.coef_name)
            }
        })
        .collect();
    let ses: Vec<f64> = (0..p).map(|i| model.v[i][i].max(0.0).sqrt()).collect();
    let vce = match model.vce_name.as_str() {
        "robust" => VceMode::Robust,
        "cluster" => VceMode::Cluster(model.cluster_name.clone().unwrap_or_default()),
        _ => VceMode::Oim,
    };
    let mut extra_e = HashMap::new();
    extra_e.insert("cmd".to_string(), Cell::String(model.cmd.as_str().to_string()));
    extra_e.insert("estat_cmd".to_string(), Cell::String("erm_estat".to_string()));
    extra_e.insert("cmdline".to_string(), Cell::String(model.cmdline.clone()));
    FittedRegression {
        kind: ModelKind::Mlogit, // preserves exact `eq:name` param names without appending `_cons`
        depvar_col,
        depvar_name: main_name.clone(),
        term_names,
        terms: Vec::new(),
        coefs: model.b.clone(),
        ses,
        vcov: model.v.clone(),
        noconstant: true,
        sample_mask: model.sample_mask.clone(),
        n_obs: model.n_obs,
        df_m: model.df_m,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(model.ll),
        ll_0: None,
        chi2: Some(model.chi2),
        r2_p: None,
        rank: model.rank,
        vce,
        n_clust: model.n_clust,
        offset_col: model.equations[model.main_idx].offset_col,
        offset_is_log: false,
        categories: model.equations[model.main_idx].categories.clone(),
        base_outcome: None,
        extra_e,
    }
}

/// Build `e(b)`, `e(V)`, `e(V_modelbased)`, and `r(table)` matrices for `ErmFittedModel`.
fn build_erm_matrices(model: &ErmFittedModel, level: f64) -> (StataMatrix, StataMatrix, StataMatrix, StataMatrix) {
    let p = model.b.len();
    let col_eqs: Vec<String> = model.user_meta.iter().map(|m| m.eq_name.clone()).collect();
    let col_names: Vec<String> = model.user_meta.iter().map(|m| m.coef_name.clone()).collect();
    let mut b_mat = StataMatrix::new(1, p, model.b.clone());
    b_mat.row_names = vec!["y1".to_string()];
    b_mat.row_eqs = vec![String::new()];
    b_mat.col_names = col_names.clone();
    b_mat.col_eqs = col_eqs.clone();

    let mut v_mat = StataMatrix::new(p, p, model.v.iter().flatten().copied().collect());
    v_mat.row_names = col_names.clone();
    v_mat.row_eqs = col_eqs.clone();
    v_mat.col_names = col_names.clone();
    v_mat.col_eqs = col_eqs.clone();

    let mut vmb_mat = StataMatrix::new(p, p, model.v_modelbased.iter().flatten().copied().collect());
    vmb_mat.row_names = col_names.clone();
    vmb_mat.row_eqs = col_eqs.clone();
    vmb_mat.col_names = col_names.clone();
    vmb_mat.col_eqs = col_eqs.clone();

    let z_crit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
    let mut r_data = vec![0.0; 9 * p];
    for j in 0..p {
        let bv = model.b[j];
        let se = model.v[j][j].max(0.0).sqrt();
        let meta = &model.user_meta[j];
        let (se, zv, pv, ll, ul) = if meta.is_omitted {
            (0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        } else if meta.is_var {
            let ll = if bv > 0.0 && se.is_finite() {
                (bv.ln() - z_crit * se / bv).exp()
            } else {
                f64::NAN
            };
            let ul = if bv > 0.0 && se.is_finite() {
                (bv.ln() + z_crit * se / bv).exp()
            } else {
                f64::NAN
            };
            (se, f64::NAN, f64::NAN, ll, ul)
        } else if meta.is_corr {
            let zv = if se > 0.0 { bv / se } else { f64::NAN };
            let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
            let c_b = bv.clamp(-0.9999999, 0.9999999);
            let at = c_b.atanh();
            let se_at = se / (1.0 - c_b * c_b).max(1e-12);
            (se, zv, pv, (at - z_crit * se_at).tanh(), (at + z_crit * se_at).tanh())
        } else if meta.eq_name.starts_with('/') {
            (se, f64::NAN, f64::NAN, bv - z_crit * se, bv + z_crit * se)
        } else {
            let zv = if se > 0.0 { bv / se } else { f64::NAN };
            let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
            (se, zv, pv, bv - z_crit * se, bv + z_crit * se)
        };
        r_data[j] = bv;
        r_data[p + j] = se;
        r_data[2 * p + j] = zv;
        r_data[3 * p + j] = pv;
        r_data[4 * p + j] = ll;
        r_data[5 * p + j] = ul;
        r_data[6 * p + j] = f64::NAN; // df
        r_data[7 * p + j] = z_crit;
        r_data[8 * p + j] = 0.0; // eform
    }
    let mut r_tbl = StataMatrix::new(9, p, r_data);
    r_tbl.row_names = vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
        .into_iter()
        .map(String::from)
        .collect();
    r_tbl.col_names = col_names;
    r_tbl.col_eqs = col_eqs;
    (b_mat, v_mat, vmb_mat, r_tbl)
}

/// Print formatted Stata 19 ERM estimation table.
fn display_erm_model(model: &ErmFittedModel, level: f64, coeflegend: bool, noomitted: bool) {
    let ll_label = if matches!(model.vce_name.as_str(), "robust" | "cluster") {
        "Log pseudolikelihood"
    } else {
        "Log likelihood"
    };
    let title = model.cmd.title();
    println!("{title:<48} Number of obs    = {:>9}", fmt_int_comma(model.n_obs));
    if let (Some(ns), Some(nn)) = (model.n_selected, model.n_nonselected) {
        println!("{:>59}Selected = {:>9}", "", fmt_int_comma(ns));
        println!("{:>56}Nonselected = {:>9}", "", fmt_int_comma(nn));
    }
    if let (Some(nu), Some(nl), Some(nr), Some(ni)) =
        (model.n_uncens, model.n_left, model.n_right, model.n_int)
    {
        println!("{:>57}Uncensored = {:>9}", "", fmt_int_comma(nu));
        println!("{:>54}Left-censored = {:>9}", "", fmt_int_comma(nl));
        println!("{:>53}Right-censored = {:>9}", "", fmt_int_comma(nr));
        println!("{:>53}Interval-cens. = {:>9}", "", fmt_int_comma(ni));
    }
    if model.cmd.is_xt() {
        let g = model.panels.len();
        let (mut gmin, mut gmax, mut gsum) = (usize::MAX, 0usize, 0usize);
        for pan in &model.panels {
            gmin = gmin.min(pan.len());
            gmax = gmax.max(pan.len());
            gsum += pan.len();
        }
        if gmin == usize::MAX {
            gmin = 0;
        }
        let gavg = if g > 0 { gsum as f64 / g as f64 } else { 0.0 };
        let ivar = model.panel_name.as_deref().unwrap_or("");
        println!("Group variable: {ivar:<32} Number of groups = {:>9}", fmt_int_comma(g));
        println!("{:>52}Obs per group:", "");
        println!("{:>62}min = {:>9}", "", fmt_int_comma(gmin));
        println!("{:>62}avg = {:>9.1}", "", gavg);
        println!("{:>62}max = {:>9}", "", fmt_int_comma(gmax));
        println!(
            "Integration method: {:<28} Integration pts. = {:>9}",
            model.re_method, model.re_pts
        );
    }
    println!("{:>48} Wald chi2({:<})    = {:>9.2}", "", model.df_m, model.chi2);
    let ll_str = fmt_stata_num(model.ll, 5);
    println!("{ll_label:<20} = {ll_str:<25} Prob > chi2      = {:>9.4}", model.p_model);
    if let (Some(g), Some(ref cv)) = (model.n_clust, &model.cluster_name) {
        if model.vce_name == "cluster" {
            println!("{:>24}(Std. err. adjusted for {} clusters in {cv})", "", fmt_int_comma(g));
        }
    }
    println!("{}", "-".repeat(78));
    let lvl_str = fmt_lv(level);
    let z_crit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
    if coeflegend {
        println!("{:>13} | {:>11}   Legend", "", "Coefficient");
        println!("{}+{}", "-".repeat(14), "-".repeat(63));
    } else if !model.vcetype_label.is_empty() {
        println!("{:>13} | {:>11} {:>10} {:>7} {:>7}    [{lvl_str}% conf. interval]", "", "", model.vcetype_label, "", "");
        println!("{:>13} | {:>11} {:>10} {:>7} {:>7}", "", "Coefficient", "std. err.", "z", "P>|z|");
        println!("{}+{}", "-".repeat(14), "-".repeat(63));
    } else {
        println!("{:>13} | {:>11} {:>10} {:>7} {:>7}    [{lvl_str}% conf. interval]", "", "Coefficient", "Std. err.", "z", "P>|z|");
        println!("{}+{}", "-".repeat(14), "-".repeat(63));
    }

    let mut cur_eq = String::new();
    let mut cur_hdr: Option<String> = None;
    let mut in_aux_var_corr = false;

    for (j, meta) in model.user_meta.iter().enumerate() {
        if meta.is_omitted && noomitted {
            continue;
        }
        let bv = model.b[j];
        let se = model.v[j][j].max(0.0).sqrt();
        if meta.is_var || meta.is_corr {
            if !in_aux_var_corr {
                println!("{}+{}", "-".repeat(14), "-".repeat(63));
                in_aux_var_corr = true;
                cur_eq.clear();
                cur_hdr = None;
            }
            if meta.group_header.is_some() {
                if cur_eq != meta.eq_name {
                    println!("{:>13} |", meta.eq_name);
                    cur_eq = meta.eq_name.clone();
                    cur_hdr = None;
                }
                if cur_hdr != meta.group_header {
                    if let Some(ref h) = meta.group_header {
                        println!("{:>13} |", h);
                    }
                    cur_hdr = meta.group_header.clone();
                }
            } else {
                cur_eq.clear();
                cur_hdr = None;
            }
        } else if meta.eq_name != cur_eq {
            if !cur_eq.is_empty() {
                println!("{}+{}", "-".repeat(14), "-".repeat(63));
            }
            println!("{:<13} |", meta.eq_name);
            cur_eq = meta.eq_name.clone();
            cur_hdr = None;
        }
        if !meta.is_var && !meta.is_corr && meta.group_header != cur_hdr {
            if let Some(ref h) = meta.group_header {
                println!("{:>13} |", h);
            }
            cur_hdr = meta.group_header.clone();
        }
        let lbl = if meta.label_lines.len() > 1 {
            for pre in &meta.label_lines[..meta.label_lines.len() - 1] {
                println!("{pre:>13} |");
            }
            let last = &meta.label_lines[meta.label_lines.len() - 1];
            if last.len() > 13 {
                &last[..13]
            } else {
                last.as_str()
            }
        } else if meta.row_label.len() > 13 {
            &meta.row_label[..13]
        } else {
            &meta.row_label
        };
        if coeflegend {
            let legend = if meta.eq_name == "/" {
                format!("_b[/{}]", meta.coef_name)
            } else {
                format!("_b[{}:{}]", meta.eq_name, meta.coef_name)
            };
            println!("{lbl:>13} | {:>11}   {legend}", fmt_coef(bv));
            continue;
        }
        if meta.is_omitted {
            println!("{lbl:>13} | {:>11}  (omitted)", "0");
            continue;
        }
        if meta.is_var {
            let ll = if bv > 0.0 { (bv.ln() - z_crit * se / bv).exp() } else { f64::NAN };
            let ul = if bv > 0.0 { (bv.ln() + z_crit * se / bv).exp() } else { f64::NAN };
            println!(
                "{lbl:>13} | {:>11} {:>10} {:>7} {:>7}   {:>10} {:>10}",
                fmt_coef(bv),
                fmt_coef(se),
                "",
                "",
                fmt_coef(ll),
                fmt_coef(ul)
            );
        } else if meta.is_corr {
            let zv = if se > 0.0 { bv / se } else { f64::NAN };
            let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
            let cb = bv.clamp(-0.9999999, 0.9999999);
            let at = cb.atanh();
            let se_at = se / (1.0 - cb * cb).max(1e-12);
            let ll = (at - z_crit * se_at).tanh();
            let ul = (at + z_crit * se_at).tanh();
            println!(
                "{lbl:>13} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>10} {:>10}",
                fmt_coef(bv),
                fmt_coef(se),
                zv,
                pv,
                fmt_coef(ll),
                fmt_coef(ul)
            );
        } else if meta.eq_name.starts_with('/') {
            let ll = bv - z_crit * se;
            let ul = bv + z_crit * se;
            println!(
                "{lbl:>13} | {:>11} {:>10} {:>7} {:>7}   {:>10} {:>10}",
                fmt_coef(bv),
                fmt_coef(se),
                "",
                "",
                fmt_coef(ll),
                fmt_coef(ul)
            );
        } else {
            let zv = if se > 0.0 { bv / se } else { f64::NAN };
            let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
            let ll = bv - z_crit * se;
            let ul = bv + z_crit * se;
            println!(
                "{lbl:>13} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>10} {:>10}",
                fmt_coef(bv),
                fmt_coef(se),
                zv,
                pv,
                fmt_coef(ll),
                fmt_coef(ul)
            );
        }
    }
    println!("{}", "-".repeat(78));
}

// ---------------------------------------------------------------------------
// 9. Interpreter methods: estimation, replay, predict, estat teffects, margins
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn active_erm(&self) -> Result<ErmFittedModel, String> {
        let model = self
            .last_erm
            .as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let e_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None });
        if e_cmd != Some(model.cmd.as_str()) {
            return Err(rc_err(301, "last estimates not found"));
        }
        Ok(model.clone())
    }

    pub(super) fn exec_erm_cmd(
        &mut self,
        cmd_name: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let cmd = match cmd_name {
            "eregress" => ErmCmdKind::Eregress,
            "xteregress" => ErmCmdKind::XtEregress,
            "eintreg" => ErmCmdKind::Eintreg,
            "xteintreg" => ErmCmdKind::XtEintreg,
            "eprobit" => ErmCmdKind::Eprobit,
            "xteprobit" => ErmCmdKind::XtEprobit,
            "eoprobit" => ErmCmdKind::Eoprobit,
            "xteoprobit" => ErmCmdKind::XtEoprobit,
            _ => return Err(rc_err(199, format!("command {cmd_name} is unrecognized"))),
        };
        let (main_part, opts_part) = split_comma(rest.trim());
        // Replay mode when no varlist given
        if main_part.trim().is_empty() {
            let model = self.active_erm()?;
            if model.cmd != cmd {
                return Err(rc_err(301, format!("last estimates were not fit by {}", cmd.as_str())));
            }
            let mut level = model.level;
            let mut coeflegend = false;
            let mut noomitted = false;
            for tok in split_erm_option_tokens(opts_part) {
                let low = tok.to_ascii_lowercase();
                if low == "coeflegend" || low == "coefl" {
                    coeflegend = true;
                } else if low == "noomitted" {
                    noomitted = true;
                } else if let Some(lv_s) = parse_paren_option(&tok, &["level", "lev", "le"]) {
                    level = lv_s
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid level({lv_s})")))?;
                } else if matches!(
                    low.as_str(),
                    "nocnsreport" | "vsquish" | "noemptycells" | "baselevels"
                        | "allbaselevels" | "nofvlabel" | "noci" | "nopvalues" | "nolstretch"
                ) || parse_paren_option(&tok, &["cformat", "pformat", "sformat", "fvwrap", "fvwrapon"]).is_some()
                {
                    // Accepted display options
                } else {
                    return Err(rc_err(198, format!("option {tok} not allowed")));
                }
            }
            let (_, _, _, r_tbl) = build_erm_matrices(&model, level);
            self.r_matrices.insert("table".to_string(), r_tbl);
            if !quiet {
                display_erm_model(&model, level, coeflegend, noomitted);
            }
            return Ok(());
        }

        // Parse options
        let mut endog_specs: Vec<String> = Vec::new();
        let mut entreat_spec: Option<String> = None;
        let mut extreat_spec: Option<String> = None;
        let mut select_spec: Option<String> = None;
        let mut tobitselect_spec: Option<String> = None;
        let mut main_nocons = false;
        let mut main_offset: Option<String> = None;
        let mut cns_nums: Vec<usize> = Vec::new();
        let mut vce_spec = ErmVceSpec::Oim;
        let mut level = self.default_level;
        let mut tri_pts = 10usize;
        let mut int_pts = 128usize;
        let mut re_pts = 7usize;
        let mut re_method = "mvaghermite".to_string();
        let mut max_iter = 100usize;
        let mut show_log = !quiet;
        let mut coeflegend = false;
        let mut noomitted = false;
        let mut keep_collinear = false;

        for tok in split_erm_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&tok, &["endogenous", "endogenou", "endogeno", "endogen", "endoge", "endog", "endo"]) {
                endog_specs.push(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["entreat", "entrea", "entre", "entr"]) {
                if entreat_spec.is_some() || extreat_spec.is_some() {
                    return Err(rc_err(198, "only one of entreat() or extreat() may be specified"));
                }
                entreat_spec = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["extreat", "extrea", "extre", "extr"]) {
                if entreat_spec.is_some() || extreat_spec.is_some() {
                    return Err(rc_err(198, "only one of entreat() or extreat() may be specified"));
                }
                extreat_spec = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["select", "selec", "sele", "sel"]) {
                if select_spec.is_some() || tobitselect_spec.is_some() {
                    return Err(rc_err(198, "only one of select() or tobitselect() may be specified"));
                }
                select_spec = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["tobitselect", "tobitselec", "tobitsele", "tobitsel"]) {
                if select_spec.is_some() || tobitselect_spec.is_some() {
                    return Err(rc_err(198, "only one of select() or tobitselect() may be specified"));
                }
                tobitselect_spec = Some(inner);
            } else if matches!(low.as_str(), "noconstant" | "noconst" | "nocons" | "noc") {
                main_nocons = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["offset", "off"]) {
                main_offset = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&tok, &["constraints", "const", "cns"]) {
                for p in inner.replace(',', " ").split_whitespace() {
                    if let Ok(k) = p.parse::<usize>() {
                        cns_nums.push(k);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
                let parts: Vec<&str> = inner.split_whitespace().collect();
                match parts.first().map(|s| s.to_ascii_lowercase()).as_deref() {
                    Some("oim") => vce_spec = ErmVceSpec::Oim,
                    Some("opg") => vce_spec = ErmVceSpec::Opg,
                    Some("robust") | Some("rob") | Some("r") => vce_spec = ErmVceSpec::Robust,
                    Some("cluster") | Some("clus") | Some("cl") => {
                        let cv = parts
                            .get(1)
                            .ok_or_else(|| rc_err(198, "vce(cluster) requires a variable name"))?;
                        vce_spec = ErmVceSpec::Cluster((*cv).to_string());
                    }
                    Some(other) => {
                        return Err(rc_err(198, format!("vce({other}) is not supported for {}", cmd.as_str())));
                    }
                    None => return Err(rc_err(198, "empty vce() option")),
                }
            } else if let Some(lv_s) = parse_paren_option(&tok, &["level", "lev", "le"]) {
                level = lv_s
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({lv_s})")))?;
            } else if let Some(s) = parse_paren_option(&tok, &["triintpoints", "triint"]) {
                tri_pts = s.trim().parse::<usize>().unwrap_or(10).clamp(3, 5000);
            } else if let Some(s) = parse_paren_option(&tok, &["intpoints", "intp"]) {
                int_pts = s.trim().parse::<usize>().unwrap_or(128).clamp(3, 5000);
            } else if let Some(s) = parse_paren_option(&tok, &["reintpoints", "reintp"]) {
                re_pts = s.trim().parse::<usize>().unwrap_or(7).clamp(3, 30);
            } else if let Some(s) = parse_paren_option(&tok, &["reintmethod", "reintm"]) {
                let m = s.trim().to_ascii_lowercase();
                if m == "ghermite" || m == "mvaghermite" {
                    re_method = m;
                } else {
                    return Err(rc_err(198, format!("invalid reintmethod({s})")));
                }
            } else if let Some(s) = parse_paren_option(&tok, &["iterate", "iter"]) {
                max_iter = s.trim().parse::<usize>().unwrap_or(100);
            } else if low == "nolog" {
                show_log = false;
            } else if low == "log" {
                show_log = !quiet;
            } else if low == "coeflegend" || low == "coefl" {
                coeflegend = true;
            } else if low == "noomitted" {
                noomitted = true;
            } else if low == "collinear" {
                keep_collinear = true;
            } else if matches!(
                low.as_str(),
                "nocnsreport" | "vsquish" | "noemptycells" | "baselevels"
                    | "allbaselevels" | "nofvlabel" | "noci" | "nopvalues"
                    | "nolstretch" | "difficult"
            ) || parse_paren_option(&tok, &["technique", "tech", "from", "cformat", "pformat", "sformat", "fvwrap", "fvwrapon", "tolerance", "ltolerance", "nrtolerance"]).is_some()
            {
                // Accepted display/maximization options
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed")));
            }
        }

        // Parse qualifiers and optional weights from main_part
        let (var_and_wt, quals) = split_qualifiers(main_part)?;
        let (var_part, wt_spec_opt) = if let Some(b_start) = var_and_wt.find('[') {
            let b_end = var_and_wt
                .find(']')
                .ok_or_else(|| rc_err(198, "unclosed '[' in weight specification"))?;
            let wt_str = var_and_wt[b_start + 1..b_end].trim().to_string();
            let before = var_and_wt[..b_start].trim().to_string();
            let after = var_and_wt[b_end + 1..].trim().to_string();
            (format!("{before} {after}").trim().to_string(), Some(wt_str))
        } else {
            (var_and_wt.trim().to_string(), None)
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_rows = ds.row_count();

        // Check xtset for xt* commands
        let (panel_col, panel_name) = if cmd.is_xt() {
            let pname = self
                .panel_var
                .clone()
                .ok_or_else(|| rc_err(459, "panel variable not set\n    Use xtset varname to declare the panel variable."))?;
            let pcol = ds
                .variable_index(&pname)
                .ok_or_else(|| rc_err(111, format!("variable {pname} not found")))?;
            (Some(pcol), Some(ds.variables[pcol].name.clone()))
        } else {
            (None, None)
        };

        // Parse main depvar(s) and RHS string
        let main_toks: Vec<&str> = var_part.split_whitespace().collect();
        if main_toks.is_empty() {
            return Err(rc_err(102, "varlist required"));
        }
        let main_dep_col = ds
            .variable_index(main_toks[0])
            .ok_or_else(|| rc_err(111, format!("variable {} not found", main_toks[0])))?;
        let main_dep_name = ds.variables[main_dep_col].name.clone();
        let (main_dep_u_col, main_dep_u_name, main_rhs_str) = if cmd.is_intreg() {
            if main_toks.len() < 2 {
                return Err(rc_err(102, "eintreg requires two dependent variables"));
            }
            let ucol = ds
                .variable_index(main_toks[1])
                .ok_or_else(|| rc_err(111, format!("variable {} not found", main_toks[1])))?;
            (
                Some(ucol),
                Some(ds.variables[ucol].name.clone()),
                main_toks[2..].join(" "),
            )
        } else {
            (None, None, main_toks[1..].join(" "))
        };

        // Parse weight expression
        let mut wt_type: Option<String> = None;
        let mut wt_exp: Option<String> = None;
        let mut wt_expr_raw: Option<String> = None;
        if let Some(ref ws) = wt_spec_opt {
            if cmd.is_xt() {
                return Err(rc_err(101, format!("weights not allowed with {}", cmd.as_str())));
            }
            let (wk, wexp) = ws
                .split_once('=')
                .ok_or_else(|| rc_err(198, format!("invalid weight [{ws}]")))?;
            let wk_l = wk.trim().to_ascii_lowercase();
            let norm_wt = if matches!(wk_l.as_str(), "fw" | "fweight" | "fweights" | "frequency") {
                "fweight"
            } else if matches!(wk_l.as_str(), "pw" | "pweight" | "pweights" | "sampling") {
                if matches!(vce_spec, ErmVceSpec::Oim) {
                    vce_spec = ErmVceSpec::Robust;
                }
                "pweight"
            } else if matches!(wk_l.as_str(), "iw" | "iweight" | "iweights" | "importance") {
                "iweight"
            } else {
                return Err(rc_err(101, format!("{wk_l} not allowed")));
            };
            let expr_trimmed = wexp.trim().to_string();
            if expr_trimmed.is_empty() {
                return Err(rc_err(198, format!("invalid weight [{ws}]")));
            }
            wt_type = Some(norm_wt.to_string());
            wt_exp = Some(format!("= {expr_trimmed}"));
            wt_expr_raw = Some(expr_trimmed);
        }

        // Parse auxiliary equations first (before computing sample_rows so we know which cols must be nonmissing)
        struct RawAux {
            dep_col: usize,
            dep_name: String,
            kind: ErmEqKind,
            role: ErmEqRole,
            rhs_str: String,
            noconstant: bool,
            offset_col: Option<usize>,
            offset_name: Option<String>,
            has_re: bool,
        }
        let mut raw_aux: Vec<RawAux> = Vec::new();
        let mut auto_main_additions: Vec<(usize, String, bool)> = Vec::new(); // (col, name, is_factor)
        type RawTreatSpec = (usize, String, bool, bool, bool, bool, bool, bool, Option<usize>);
        let mut treat_raw: Option<RawTreatSpec> = None;
        // (col, name, is_endog, nomain, nointeract, nocutsinteract, povar, pocorr, aux_raw_idx)

        for spec in &endog_specs {
            let (lhs, rhs, sub) = split_eq_and_subopts(spec);
            let mut is_probit = false;
            let mut is_oprobit = false;
            let mut povar = false;
            let mut pocorr = false;
            let mut nomain = false;
            let mut nore = false;
            let mut nocons = false;
            let mut off_col = None;
            let mut off_name = None;
            for st in split_erm_option_tokens(&sub) {
                let sl = st.to_ascii_lowercase();
                if sl == "probit" || sl == "prob" {
                    is_probit = true;
                } else if sl == "oprobit" || sl == "oprob" {
                    is_oprobit = true;
                } else if sl == "povariance" || sl == "povar" {
                    if cmd.is_probit() || cmd.is_oprobit() {
                        return Err(rc_err(198, format!("option povariance not allowed with {}", cmd.as_str())));
                    }
                    povar = true;
                } else if sl == "pocorrelation" || sl == "pocorr" {
                    pocorr = true;
                } else if sl == "nomain" || sl == "noma" {
                    nomain = true;
                } else if sl == "nore" {
                    nore = true;
                } else if matches!(sl.as_str(), "noconstant" | "nocons" | "noc") {
                    nocons = true;
                } else if let Some(ov) = parse_paren_option(&st, &["offset", "off"]) {
                    let c = ds
                        .variable_index(ov.trim())
                        .ok_or_else(|| rc_err(111, format!("variable {} not found", ov.trim())))?;
                    off_col = Some(c);
                    off_name = Some(ds.variables[c].name.clone());
                } else {
                    return Err(rc_err(198, format!("unknown endogenous() suboption {st}")));
                }
            }
            let kind = if is_probit {
                ErmEqKind::Probit
            } else if is_oprobit {
                ErmEqKind::Oprobit
            } else {
                ErmEqKind::Linear
            };
            for dname in split_names(&lhs) {
                let dcol = ds
                    .variable_index(&dname)
                    .ok_or_else(|| rc_err(111, format!("variable {dname} not found")))?;
                let canon = ds.variables[dcol].name.clone();
                if !nomain {
                    auto_main_additions.push((dcol, canon.clone(), is_probit || is_oprobit));
                }
                raw_aux.push(RawAux {
                    dep_col: dcol,
                    dep_name: canon,
                    kind,
                    role: ErmEqRole::Endogenous {
                        nomain,
                        povariance: povar,
                        pocorrelation: pocorr,
                    },
                    rhs_str: rhs.clone(),
                    noconstant: nocons,
                    offset_col: off_col,
                    offset_name: off_name.clone(),
                    has_re: !nore,
                });
            }
        }

        let mut extreat_col: Option<usize> = None;
        if let Some(ref spec) = entreat_spec {
            let (lhs, rhs, sub) = split_eq_and_subopts(spec);
            let tname = lhs.split_whitespace().next().ok_or_else(|| rc_err(198, "entreat() requires a variable"))?;
            let tcol = ds
                .variable_index(tname)
                .ok_or_else(|| rc_err(111, format!("variable {tname} not found")))?;
            let canon = ds.variables[tcol].name.clone();
            let mut povar = false;
            let mut pocorr = false;
            let mut nomain = false;
            let mut nointeract = false;
            let mut nocutsinteract = false;
            let mut nore = false;
            let mut nocons = false;
            let mut off_col = None;
            let mut off_name = None;
            for st in split_erm_option_tokens(&sub) {
                let sl = st.to_ascii_lowercase();
                if sl == "povariance" || sl == "povar" {
                    if cmd.is_probit() || cmd.is_oprobit() {
                        return Err(rc_err(198, format!("option povariance not allowed with {}", cmd.as_str())));
                    }
                    povar = true;
                } else if sl == "pocorrelation" || sl == "pocorr" {
                    pocorr = true;
                } else if sl == "nomain" || sl == "noma" {
                    nomain = true;
                } else if sl == "nointeract" || sl == "nointer" {
                    nointeract = true;
                } else if sl == "nocutsinteract" || sl == "nocuts" {
                    nocutsinteract = true;
                } else if sl == "nore" {
                    nore = true;
                } else if matches!(sl.as_str(), "noconstant" | "nocons" | "noc") {
                    nocons = true;
                } else if let Some(ov) = parse_paren_option(&st, &["offset", "off"]) {
                    let c = ds
                        .variable_index(ov.trim())
                        .ok_or_else(|| rc_err(111, format!("variable {} not found", ov.trim())))?;
                    off_col = Some(c);
                    off_name = Some(ds.variables[c].name.clone());
                } else {
                    return Err(rc_err(198, format!("unknown entreat() suboption {st}")));
                }
            }
            let r_idx = raw_aux.len();
            raw_aux.push(RawAux {
                dep_col: tcol,
                dep_name: canon.clone(),
                kind: ErmEqKind::Probit, // upgraded to Oprobit below if >= 3 levels
                role: ErmEqRole::Entreat {
                    nomain,
                    nointeract,
                    nocutsinteract,
                    povariance: povar,
                    pocorrelation: pocorr,
                },
                rhs_str: rhs,
                noconstant: nocons,
                offset_col: off_col,
                offset_name: off_name,
                has_re: !nore,
            });
            treat_raw = Some((tcol, canon, true, nomain, nointeract, nocutsinteract, povar, pocorr, Some(r_idx)));
        } else if let Some(ref spec) = extreat_spec {
            let (main_t, sub) = split_comma(spec);
            let tname = main_t.trim();
            let tcol = ds
                .variable_index(tname)
                .ok_or_else(|| rc_err(111, format!("variable {tname} not found")))?;
            let canon = ds.variables[tcol].name.clone();
            let mut povar = false;
            let mut pocorr = false;
            let mut nomain = false;
            let mut nointeract = false;
            let mut nocutsinteract = false;
            for st in split_erm_option_tokens(sub) {
                let sl = st.to_ascii_lowercase();
                if sl == "povariance" || sl == "povar" {
                    if cmd.is_probit() || cmd.is_oprobit() {
                        return Err(rc_err(198, format!("option povariance not allowed with {}", cmd.as_str())));
                    }
                    povar = true;
                } else if sl == "pocorrelation" || sl == "pocorr" {
                    pocorr = true;
                } else if sl == "nomain" || sl == "noma" {
                    nomain = true;
                } else if sl == "nointeract" || sl == "nointer" {
                    nointeract = true;
                } else if sl == "nocutsinteract" || sl == "nocuts" {
                    nocutsinteract = true;
                } else {
                    return Err(rc_err(198, format!("unknown extreat() suboption {st}")));
                }
            }
            extreat_col = Some(tcol);
            treat_raw = Some((tcol, canon, false, nomain, nointeract, nocutsinteract, povar, pocorr, None));
        }

        let mut select_raw_idx: Option<usize> = None;
        let mut tsel_ll_str: Option<String> = None;
        let mut tsel_ul_str: Option<String> = None;
        if let Some(ref spec) = select_spec {
            let (lhs, rhs, sub) = split_eq_and_subopts(spec);
            let sname = lhs.split_whitespace().next().ok_or_else(|| rc_err(198, "select() requires a variable"))?;
            let scol = ds
                .variable_index(sname)
                .ok_or_else(|| rc_err(111, format!("variable {sname} not found")))?;
            let canon = ds.variables[scol].name.clone();
            let mut nore = false;
            let mut nocons = false;
            let mut off_col = None;
            let mut off_name = None;
            for st in split_erm_option_tokens(&sub) {
                let sl = st.to_ascii_lowercase();
                if sl == "nore" {
                    nore = true;
                } else if matches!(sl.as_str(), "noconstant" | "nocons" | "noc") {
                    nocons = true;
                } else if let Some(ov) = parse_paren_option(&st, &["offset", "off"]) {
                    let c = ds
                        .variable_index(ov.trim())
                        .ok_or_else(|| rc_err(111, format!("variable {} not found", ov.trim())))?;
                    off_col = Some(c);
                    off_name = Some(ds.variables[c].name.clone());
                } else {
                    return Err(rc_err(198, format!("unknown select() suboption {st}")));
                }
            }
            select_raw_idx = Some(raw_aux.len());
            raw_aux.push(RawAux {
                dep_col: scol,
                dep_name: canon,
                kind: ErmEqKind::Probit,
                role: ErmEqRole::Select,
                rhs_str: rhs,
                noconstant: nocons,
                offset_col: off_col,
                offset_name: off_name,
                has_re: !nore,
            });
        } else if let Some(ref spec) = tobitselect_spec {
            let (lhs, rhs, sub) = split_eq_and_subopts(spec);
            let sname = lhs.split_whitespace().next().ok_or_else(|| rc_err(198, "tobitselect() requires a variable"))?;
            let scol = ds
                .variable_index(sname)
                .ok_or_else(|| rc_err(111, format!("variable {sname} not found")))?;
            let canon = ds.variables[scol].name.clone();
            let mut ll: Option<BoundSpec> = None;
            let mut ul: Option<BoundSpec> = None;
            let mut add_main = false;
            let mut nore = false;
            let mut nocons = false;
            let mut off_col = None;
            let mut off_name = None;
            for st in split_erm_option_tokens(&sub) {
                let sl = st.to_ascii_lowercase();
                if let Some(v) = parse_paren_option(&st, &["ll"]) {
                    ll = parse_bound_spec(ds, &v)?;
                    tsel_ll_str = Some(v.trim().to_string());
                } else if let Some(v) = parse_paren_option(&st, &["ul"]) {
                    ul = parse_bound_spec(ds, &v)?;
                    tsel_ul_str = Some(v.trim().to_string());
                } else if sl == "main" {
                    add_main = true;
                } else if sl == "nore" {
                    nore = true;
                } else if matches!(sl.as_str(), "noconstant" | "nocons" | "noc") {
                    nocons = true;
                } else if let Some(ov) = parse_paren_option(&st, &["offset", "off"]) {
                    let c = ds
                        .variable_index(ov.trim())
                        .ok_or_else(|| rc_err(111, format!("variable {} not found", ov.trim())))?;
                    off_col = Some(c);
                    off_name = Some(ds.variables[c].name.clone());
                } else {
                    return Err(rc_err(198, format!("unknown tobitselect() suboption {st}")));
                }
            }
            if ll.is_none() && ul.is_none() {
                return Err(rc_err(198, "tobitselect() requires ll() or ul()"));
            }
            if add_main {
                auto_main_additions.push((scol, canon.clone(), false));
            }
            select_raw_idx = Some(raw_aux.len());
            raw_aux.push(RawAux {
                dep_col: scol,
                dep_name: canon,
                kind: ErmEqKind::TobitSelect,
                role: ErmEqRole::TobitSelect { ll, ul, main: add_main },
                rhs_str: rhs,
                noconstant: nocons,
                offset_col: off_col,
                offset_name: off_name,
                has_re: !nore,
            });
        }

        // First pass: parse raw RHS column sets so we can triangularize and determine sample mask.
        let all_rows_tmp: Vec<usize> = (0..n_rows).collect();
        let mut aux_rhs_cols = Vec::with_capacity(raw_aux.len());
        let mut aux_dep_cols = Vec::with_capacity(raw_aux.len());
        for a in &raw_aux {
            let (_, rcols) = parse_rhs_varlist(ds, &a.rhs_str, &all_rows_tmp)?;
            aux_rhs_cols.push(rcols);
            aux_dep_cols.push(a.dep_col);
        }
        let (_, main_rhs_cols_init) = parse_rhs_varlist(ds, &main_rhs_str, &all_rows_tmp)?;

        // Check triangular system (fails with r(459) on cycles, duplicates, or main outcome in aux equation)
        let main_dep_cols: Vec<usize> = if let Some(ucol) = main_dep_u_col {
            vec![main_dep_col, ucol]
        } else {
            vec![main_dep_col]
        };
        let topo_order = triangularize_equations(
            &aux_dep_cols,
            &aux_rhs_cols,
            &main_dep_cols,
        )?;

        // Resolve cluster column
        let (cluster_col, cluster_name) = match &vce_spec {
            ErmVceSpec::Cluster(cn) => {
                let cc = ds
                    .variable_index(cn)
                    .ok_or_else(|| rc_err(111, format!("variable {cn} not found")))?;
                (Some(cc), Some(ds.variables[cc].name.clone()))
            }
            _ => (None, None),
        };

        // Main offset column
        let (main_off_col, main_off_name) = if let Some(ref on) = main_offset {
            let c = ds
                .variable_index(on)
                .ok_or_else(|| rc_err(111, format!("variable {on} not found")))?;
            (Some(c), Some(ds.variables[c].name.clone()))
        } else {
            (None, None)
        };

        // Determine estimation sample rows (`if`/`in` + non-missing across required variables)
        let mut sample_mask = vec![false; n_rows];
        let mut sample_rows = Vec::new();
        let mut weights = Vec::new();
        let (r_lo, r_hi) = if let Some(ref range) = quals.in_range {
            let (s, e) = parse_in_range(range, n_rows)?;
            (s, (e + 1).min(n_rows))
        } else {
            (0, n_rows)
        };
        for (row, mask_slot) in sample_mask.iter_mut().enumerate().take(r_hi).skip(r_lo) {
            if let Some(ref cond) = quals.condition {
                let env = self.row_env(ds, row);
                if !evaluate(cond, &env)?.truthy() {
                    continue;
                }
            }
            // Check panel/cluster/weight nonmissing
            if let Some(pc) = panel_col {
                if ds.rows[row][pc].as_number().is_none() {
                    continue;
                }
            }
            if let Some(cc) = cluster_col {
                if ds.rows[row][cc].as_number().is_none() && !matches!(ds.rows[row][cc], Cell::String(_)) {
                    continue;
                }
            }
            let w = if let Some(ref wexpr) = wt_expr_raw {
                let env = self.row_env(ds, row);
                match evaluate(wexpr, &env)? {
                    Cell::Number(v) if v.is_finite() => {
                        if wt_type.as_deref() == Some("fweight") {
                            if v < 0.0 || (v - v.round()).abs() > 1e-9 {
                                return Err(rc_err(401, "may not use noninteger frequency weights"));
                            }
                            if v < 1.0 {
                                continue;
                            }
                            v.round()
                        } else if v > 0.0 {
                            v
                        } else {
                            continue;
                        }
                    }
                    _ => continue,
                }
            } else {
                1.0
            };
            // Check selection indicator first
            let mut is_sel = true;
            if let Some(sri) = select_raw_idx {
                let sa = &raw_aux[sri];
                let Some(sv) = ds.rows[row][sa.dep_col].as_number() else {
                    continue;
                };
                match &sa.role {
                    ErmEqRole::Select => {
                        is_sel = sv != 0.0;
                    }
                    ErmEqRole::TobitSelect { ll, ul, .. } => {
                        if let Some(lv) = ll.as_ref().and_then(|b| b.eval(ds, row, None)) {
                            if sv <= lv + 1e-12 {
                                is_sel = false;
                            }
                        }
                        if is_sel {
                            if let Some(uv) = ul.as_ref().and_then(|b| b.eval(ds, row, None)) {
                                if sv >= uv - 1e-12 {
                                    is_sel = false;
                                }
                            }
                        }
                    }
                    _ => {}
                }
                if sa.rhs_str.split_whitespace().count() > 0
                    && aux_rhs_cols[sri].iter().any(|&c| ds.rows[row][c].as_number().is_none())
                {
                    continue;
                }
                if let Some(oc) = sa.offset_col {
                    if ds.rows[row][oc].as_number().is_none() {
                        continue;
                    }
                }
            }
            // Check all auxiliary equations nonmissing
            let mut ok = true;
            for (ai, a) in raw_aux.iter().enumerate() {
                if Some(ai) == select_raw_idx {
                    continue;
                }
                if ds.rows[row][a.dep_col].as_number().is_none() {
                    ok = false;
                    break;
                }
                if aux_rhs_cols[ai].iter().any(|&c| ds.rows[row][c].as_number().is_none()) {
                    ok = false;
                    break;
                }
                if let Some(oc) = a.offset_col {
                    if ds.rows[row][oc].as_number().is_none() {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            // Check treatment variable nonmissing
            if let Some(ecol) = extreat_col {
                if ds.rows[row][ecol].as_number().is_none() {
                    continue;
                }
            }
            // Check main equation covariates & outcome (outcome only required when selected!)
            if main_rhs_cols_init.iter().any(|&c| ds.rows[row][c].as_number().is_none()) {
                continue;
            }
            if let Some(oc) = main_off_col {
                if ds.rows[row][oc].as_number().is_none() {
                    continue;
                }
            }
            if is_sel {
                if cmd.is_intreg() {
                    let yl = ds.rows[row][main_dep_col].as_number();
                    let yu = main_dep_u_col.and_then(|c| ds.rows[row][c].as_number());
                    if yl.is_none() && yu.is_none() {
                        continue;
                    }
                } else if ds.rows[row][main_dep_col].as_number().is_none() {
                    continue;
                }
            }
            *mask_slot = true;
            sample_rows.push(row);
            weights.push(w);
        }
        if sample_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        // Collect value labels for all involved variables
        let mut value_label_maps: HashMap<String, HashMap<i64, String>> = HashMap::new();
        for c in 0..ds.variables.len() {
            let m = var_value_label_map(ds, c);
            if !m.is_empty() {
                value_label_maps.insert(ds.variables[c].name.clone(), m);
            }
        }

        // Determine treatment levels & PO factors
        let mut treatment: Option<ErmTreatmentInfo> = None;
        let mut main_treat_interact: Option<(usize, String, Vec<f64>, bool)> = None;
        let mut main_cut_treat: Option<(usize, String, Vec<f64>)> = None;
        let mut po_factors: Vec<ErmPoFactor> = Vec::new();
        if let Some((tcol, tname, _is_endog, nomain, nointeract, nocutsinteract, povar, pocorr, _)) = treat_raw.clone() {
            let levels = sorted_unique_levels(ds, tcol, &sample_rows);
            if povar || pocorr {
                po_factors.push(ErmPoFactor {
                    col: tcol,
                    name: tname.clone(),
                    levels: levels.clone(),
                    varies_var: povar && (cmd.is_linear() || cmd.is_intreg()),
                    varies_corr: pocorr,
                });
            }
            if !nointeract {
                main_treat_interact = Some((tcol, tname.clone(), levels.clone(), !nomain));
                if cmd.is_oprobit() && !nomain && !nocutsinteract {
                    main_cut_treat = Some((tcol, tname.clone(), levels.clone()));
                }
            } else if !nomain && nointeract {
                // Add i.t to main equation
                auto_main_additions.push((tcol, tname.clone(), true));
            }
            treatment = Some(ErmTreatmentInfo {
                name: tname,
                col: tcol,
                levels,
                eq_idx: None, // filled after topo sort
            });
        }
        // Check endogenous() PO factors
        for a in &raw_aux {
            if let ErmEqRole::Endogenous { povariance, pocorrelation, .. } = a.role {
                if povariance || pocorrelation {
                    let levels = sorted_unique_levels(ds, a.dep_col, &sample_rows);
                    po_factors.push(ErmPoFactor {
                        col: a.dep_col,
                        name: a.dep_name.clone(),
                        levels,
                        varies_var: povariance && (cmd.is_linear() || cmd.is_intreg()),
                        varies_corr: pocorrelation,
                    });
                }
            }
        }

        // Cartesian combos for PO variance and correlation regimes
        let make_combos = |facs: &[&ErmPoFactor]| -> Vec<Vec<f64>> {
            if facs.is_empty() {
                return vec![vec![]];
            }
            let mut res = vec![vec![]];
            for f in facs {
                let mut next = Vec::new();
                for r in &res {
                    for &lv in &f.levels {
                        let mut c = r.clone();
                        c.push(lv);
                        next.push(c);
                    }
                }
                res = next;
            }
            res
        };
        let vf: Vec<&ErmPoFactor> = po_factors.iter().filter(|f| f.varies_var).collect();
        let cf: Vec<&ErmPoFactor> = po_factors.iter().filter(|f| f.varies_corr).collect();
        let po_var_combos = make_combos(&vf);
        let po_corr_combos = make_combos(&cf);

        // Build final sorted equations: aux in topo_order, then main last.
        let mut equations: Vec<ErmEqSpec> = Vec::with_capacity(topo_order.len() + 1);
        let mut final_select_idx: Option<usize> = None;
        for &raw_i in &topo_order {
            let a = &raw_aux[raw_i];
            let cats = sorted_unique_levels(ds, a.dep_col, &sample_rows);
            let mut kind = a.kind;
            if matches!(a.role, ErmEqRole::Entreat { .. }) && cats.len() >= 3 {
                kind = ErmEqKind::Oprobit;
            }
            let is_ord = kind == ErmEqKind::Oprobit;
            let (rhs_terms, rcols) = parse_rhs_varlist(ds, &a.rhs_str, &sample_rows)?;
            let eff_nocons = a.noconstant || is_ord;
            let (terms, term_displays) = expand_terms_to_design(
                ds,
                &a.dep_name,
                &rhs_terms,
                eff_nocons,
                None,
                &value_label_maps,
            );
            let eq_idx = equations.len();
            if Some(raw_i) == select_raw_idx {
                final_select_idx = Some(eq_idx);
            }
            if matches!(a.role, ErmEqRole::Entreat { .. }) {
                if let Some(ref mut trt) = treatment {
                    trt.eq_idx = Some(eq_idx);
                }
            }
            equations.push(ErmEqSpec {
                name: a.dep_name.clone(),
                depvar_col: a.dep_col,
                depvar_u_col: None,
                depvar_u_name: None,
                kind,
                role: a.role.clone(),
                terms,
                term_displays,
                offset_col: a.offset_col,
                offset_name: a.offset_name.clone(),
                has_re: a.has_re,
                categories: cats,
                cut_treat_col: None,
                cut_treat_levels: Vec::new(),
                cut_treat_name: None,
                coef_start: 0,
                coef_len: 0,
                cut_start: 0,
                cut_len: 0,
                n_cuts_per_regime: 0,
                rhs_cols: rcols,
                direct_cuts: false,
            });
        }

        // Build main equation
        let main_kind = if cmd.is_intreg() {
            ErmEqKind::Interval
        } else if cmd.is_probit() {
            ErmEqKind::Probit
        } else if cmd.is_oprobit() {
            ErmEqKind::Oprobit
        } else {
            ErmEqKind::Linear
        };
        let sel_rows: Vec<usize> = if let Some(sri) = select_raw_idx {
            let sa = &raw_aux[sri];
            sample_rows
                .iter()
                .copied()
                .filter(|&r| {
                    let Some(sv) = ds.rows[r][sa.dep_col].as_number() else {
                        return false;
                    };
                    match &sa.role {
                        ErmEqRole::Select => sv != 0.0,
                        ErmEqRole::TobitSelect { ll, ul, .. } => {
                            let ok_l = ll.as_ref().and_then(|b| b.eval(ds, r, None)).is_none_or(|lv| sv > lv + 1e-12);
                            let ok_u = ul.as_ref().and_then(|b| b.eval(ds, r, None)).is_none_or(|uv| sv < uv - 1e-12);
                            ok_l && ok_u
                        }
                        _ => true,
                    }
                })
                .collect()
        } else {
            sample_rows.clone()
        };
        let main_cats = if matches!(main_kind, ErmEqKind::Probit | ErmEqKind::Oprobit) {
            sorted_unique_levels(ds, main_dep_col, &sel_rows)
        } else {
            Vec::new()
        };
        let (mut main_rhs_terms, mut main_rhs_cols) = parse_rhs_varlist(ds, &main_rhs_str, &sample_rows)?;
        for (acol, aname, is_fac) in &auto_main_additions {
            let already_in_terms = main_rhs_terms.iter().any(|ft| {
                ft.atoms.len() == 1
                    && match &ft.atoms[0] {
                        RhsAtom::Cont { col, .. }
                        | RhsAtom::FactorAll { col, .. }
                        | RhsAtom::FactorSingle { col, .. } => col == acol,
                    }
            });
            if !main_rhs_cols.contains(acol) {
                main_rhs_cols.push(*acol);
            }
            if !already_in_terms {
                let atom = if *is_fac {
                    let levels = sorted_unique_levels(ds, *acol, &sample_rows);
                    let base = levels.first().copied().unwrap_or(0.0);
                    RhsAtom::FactorAll { col: *acol, name: aname.clone(), levels, base, omit_base: true }
                } else {
                    RhsAtom::Cont { col: *acol, name: aname.clone() }
                };
                main_rhs_terms.push(RhsFactorTerm { atoms: vec![atom] });
            }
        }
        let ti_ref = main_treat_interact
            .as_ref()
            .map(|(c, n, l, emit_ic)| (*c, n.as_str(), l.as_slice(), *emit_ic));
        let main_eff_nocons =
            main_nocons || main_kind == ErmEqKind::Oprobit || main_treat_interact.as_ref().is_some_and(|x| x.3);
        let (mut main_terms, mut main_displays) = expand_terms_to_design(
            ds,
            &main_dep_name,
            &main_rhs_terms,
            main_eff_nocons,
            ti_ref,
            &value_label_maps,
        );
        // For eoprobit with treatment interactions:
        // - with treatment-specific cutpoints, drop all `ibn.t` intercepts;
        // - with `nocutsinteract`, drop only the base treatment intercept (`i.t`) so shared cuts identify the model.
        if main_kind == ErmEqKind::Oprobit && main_treat_interact.as_ref().is_some_and(|x| x.3) {
            let drop_all_cons = main_cut_treat.is_some();
            let mut dropped_first_cons = false;
            let keep: Vec<bool> = main_displays
                .iter()
                .map(|d| {
                    if !d.is_cons {
                        true
                    } else if drop_all_cons {
                        false
                    } else if !dropped_first_cons {
                        dropped_first_cons = true;
                        false
                    } else {
                        true
                    }
                })
                .collect();
            main_terms = main_terms
                .into_iter()
                .zip(keep.iter())
                .filter_map(|(t, &k)| if k { Some(t) } else { None })
                .collect();
            main_displays = main_displays
                .into_iter()
                .zip(keep.iter())
                .filter_map(|(d, &k)| if k { Some(d) } else { None })
                .collect();
        }
        equations.push(ErmEqSpec {
            name: main_dep_name.clone(),
            depvar_col: main_dep_col,
            depvar_u_col: main_dep_u_col,
            depvar_u_name: main_dep_u_name,
            kind: main_kind,
            role: ErmEqRole::Main,
            terms: main_terms,
            term_displays: main_displays,
            offset_col: main_off_col,
            offset_name: main_off_name,
            has_re: true,
            categories: main_cats,
            cut_treat_col: main_cut_treat.as_ref().map(|x| x.0),
            cut_treat_levels: main_cut_treat.as_ref().map(|x| x.2.clone()).unwrap_or_default(),
            cut_treat_name: main_cut_treat.as_ref().map(|x| x.1.clone()),
            coef_start: 0,
            coef_len: 0,
            cut_start: 0,
            cut_len: 0,
            n_cuts_per_regime: 0,
            rhs_cols: main_rhs_cols,
            direct_cuts: false,
        });

        // Parse general linear constraints (cross-equation, multi-term, regression coeffs, and cutpoints)
        let mut constraints = Vec::new();
        if !cns_nums.is_empty() {
            let n_eq_tot = equations.len();
            let emit_order: Vec<usize> = std::iter::once(n_eq_tot - 1)
                .chain((0..(n_eq_tot - 1)).rev())
                .collect();
            let mut param_lookup: Vec<(String, String)> = Vec::new();
            for &ei in &emit_order {
                for disp in &equations[ei].term_displays {
                    param_lookup.push((disp.eq_name.clone(), disp.coef_name.clone()));
                }
            }
            for &ei in &emit_order {
                let eq = &equations[ei];
                if eq.kind == ErmEqKind::Oprobit {
                    let is_main_treat = ei == n_eq_tot - 1 && eq.cut_treat_col.is_some();
                    let t_name = eq.cut_treat_name.as_deref().unwrap_or("");
                    let nc = eq.categories.len().saturating_sub(1);
                    for c_idx in 0..nc {
                        let cut_name = format!("cut{}", c_idx + 1);
                        if is_main_treat {
                            for &lv in &eq.cut_treat_levels {
                                param_lookup.push((
                                    format!("/{}", eq.name),
                                    format!("{lv}.{t_name}#c.{cut_name}"),
                                ));
                            }
                        } else {
                            param_lookup.push((format!("/{}", eq.name), cut_name));
                        }
                    }
                }
            }
            for k in cns_nums {
                let def = self
                    .constraints
                    .get(&k)
                    .ok_or_else(|| rc_err(111, format!("constraint {k} not found")))?;
                constraints.push(parse_erm_constraint(def, &param_lookup)?);
            }
        }

        let cmdline = format!("{cmd_name} {}", rest.trim());
        let opts = ErmFitOptions {
            vce: vce_spec,
            level,
            tri_pts,
            int_pts,
            re_pts,
            re_method,
            max_iter,
            log: show_log,
            constraints,
            panel_col,
            panel_name,
            collinear: keep_collinear,
            cmdline,
        };
        let input = ErmBuildInput {
            cmd,
            equations,
            select_idx: final_select_idx,
            treatment,
            po_factors,
            po_var_combos,
            po_corr_combos,
            sample_rows,
            sample_mask,
            weights,
            wtype: wt_type,
            wexp: wt_exp,
            cluster_col,
            cluster_name,
            opts,
            value_label_maps,
            tsel_ll: tsel_ll_str,
            tsel_ul: tsel_ul_str,
        };
        let model = fit_erm(ds, input)?;
        let (b_mat, v_mat, vmb_mat, r_tbl) = build_erm_matrices(&model, level);
        let companion = build_companion_regression(&model);

        // Populate e() and r(table)
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String(model.cmd.as_str().to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(model.cmdline.clone()));
        let depvars_str = {
            let main_e = &model.equations[model.main_idx];
            let mut names = vec![main_e.name.clone()];
            if let Some(ref un) = main_e.depvar_u_name {
                names.push(un.clone());
            }
            for ei in (0..model.main_idx).rev() {
                names.push(model.equations[ei].name.clone());
            }
            names.join(" ")
        };
        self.e_results.insert("depvar".to_string(), Cell::String(depvars_str));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        self.e_results.insert("estat_cmd".to_string(), Cell::String("erm_estat".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("erm_p".to_string()));
        self.e_results.insert("opt".to_string(), Cell::String("moptimize".to_string()));
        self.e_results.insert("which".to_string(), Cell::String("max".to_string()));
        self.e_results.insert("vce".to_string(), Cell::String(model.vce_name.clone()));
        if !model.vcetype_label.is_empty() {
            self.e_results.insert("vcetype".to_string(), Cell::String(model.vcetype_label.clone()));
        }
        if let Some(ref cv) = model.cluster_name {
            self.e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        if let Some(nc) = model.n_clust {
            self.e_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        self.e_results.insert("N".to_string(), Cell::Number(model.n_obs as f64));
        if let Some(ns) = model.n_selected {
            self.e_results.insert("N_selected".to_string(), Cell::Number(ns as f64));
        }
        if let Some(nn) = model.n_nonselected {
            self.e_results.insert("N_nonselected".to_string(), Cell::Number(nn as f64));
        }
        if let Some(ref ll) = model.tsel_ll {
            self.e_results.insert("tsel_ll".to_string(), Cell::String(ll.clone()));
        }
        if let Some(ref ul) = model.tsel_ul {
            self.e_results.insert("tsel_ul".to_string(), Cell::String(ul.clone()));
        }
        for (ei, eq) in model.equations.iter().enumerate() {
            if let Some(ref on) = eq.offset_name {
                let ord = if ei == model.main_idx { 1 } else { model.main_idx - ei + 1 };
                self.e_results.insert(format!("offset{ord}"), Cell::String(on.clone()));
            }
            if eq.kind == ErmEqKind::Oprobit {
                let ord = if ei == model.main_idx { 1 } else { model.main_idx - ei + 1 };
                self.e_results.insert(format!("k_cat{ord}"), Cell::Number(eq.categories.len() as f64));
                let mut cm = StataMatrix::new(1, eq.categories.len(), eq.categories.clone());
                cm.row_names = vec!["r1".to_string()];
                self.e_matrices.insert(format!("cat{ord}"), cm);
            }
        }
        let mut distinct_eqs: Vec<&str> = Vec::new();
        for m in &model.user_meta {
            if !distinct_eqs.contains(&m.eq_name.as_str()) {
                distinct_eqs.push(m.eq_name.as_str());
            }
        }
        let k_aux = model
            .user_meta
            .iter()
            .filter(|m| m.eq_name.starts_with('/') || m.is_var || m.is_corr)
            .count();
        self.e_results.insert("k".to_string(), Cell::Number(model.b.len() as f64));
        self.e_results.insert("k_eq".to_string(), Cell::Number(distinct_eqs.len() as f64));
        self.e_results.insert("k_eq_model".to_string(), Cell::Number(model.equations.len() as f64));
        self.e_results.insert("k_dv".to_string(), Cell::Number(model.equations.len() as f64));
        self.e_results.insert("k_aux".to_string(), Cell::Number(k_aux as f64));
        self.e_results.insert("title".to_string(), Cell::String(model.cmd.title().to_string()));
        self.e_results.insert("ml_method".to_string(), Cell::String("gf0".to_string()));
        self.e_results.insert("technique".to_string(), Cell::String("bfgs".to_string()));
        self.e_results.insert("marginsok".to_string(), Cell::String("default Pr Mean XB E YStar EXPMean POMean TE TET".to_string()));
        self.e_results.insert("marginsnotok".to_string(), Cell::String("SCores".to_string()));
        if let Some(ref wt) = model.wtype {
            self.e_results.insert("wtype".to_string(), Cell::String(wt.clone()));
        }
        if let Some(ref we) = model.wexp {
            self.e_results.insert("wexp".to_string(), Cell::String(we.clone()));
        }
        self.e_results.insert("df_m".to_string(), Cell::Number(model.df_m as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(model.ll));
        self.e_results.insert("chi2".to_string(), Cell::Number(model.chi2));
        self.e_results.insert("p".to_string(), Cell::Number(model.p_model));
        self.e_results.insert("rank".to_string(), Cell::Number(model.rank as f64));
        self.e_results.insert("ic".to_string(), Cell::Number(model.ic as f64));
        self.e_results.insert("rc".to_string(), Cell::Number(0.0));
        self.e_results.insert("converged".to_string(), Cell::Number(if model.converged { 1.0 } else { 0.0 }));
        self.e_results.insert("n_quad".to_string(), Cell::Number(model.int_pts as f64));
        self.e_results.insert("n_quad3".to_string(), Cell::Number(model.tri_pts as f64));
        if model.cmd.is_xt() {
            if let Some(ref pn) = model.panel_name {
                self.e_results.insert("ivar".to_string(), Cell::String(pn.clone()));
            }
            self.e_results.insert("reintmethod".to_string(), Cell::String(model.re_method.clone()));
            self.e_results.insert("n_requad".to_string(), Cell::Number(model.re_pts as f64));
            let g_cnt = model.panels.len();
            self.e_results.insert("N_g".to_string(), Cell::Number(g_cnt as f64));
            if g_cnt > 0 {
                let g_min = model.panels.iter().map(|p| p.len()).min().unwrap_or(0);
                let g_max = model.panels.iter().map(|p| p.len()).max().unwrap_or(0);
                let g_sum: usize = model.panels.iter().map(|p| p.len()).sum();
                self.e_results.insert("g_min".to_string(), Cell::Number(g_min as f64));
                self.e_results.insert("g_max".to_string(), Cell::Number(g_max as f64));
                self.e_results.insert("g_avg".to_string(), Cell::Number(g_sum as f64 / g_cnt as f64));
            }
        }
        if !model.ilog.is_empty() {
            let mut il_mat = StataMatrix::new(1, model.ilog.len(), model.ilog.clone());
            il_mat.row_names = vec!["iteration".to_string()];
            il_mat.col_names = (1..=model.ilog.len()).map(|i| format!("c{i}")).collect();
            self.e_matrices.insert("ilog".to_string(), il_mat);
        }
        if !model.grad_user.is_empty() {
            let mut g_mat = StataMatrix::new(1, model.grad_user.len(), model.grad_user.clone());
            g_mat.row_names = vec!["r1".to_string()];
            g_mat.col_names = b_mat.col_names.clone();
            g_mat.col_eqs = b_mat.col_eqs.clone();
            self.e_matrices.insert("gradient".to_string(), g_mat);
        }
        if let Some((nr, nc, ref cdata)) = model.cns_mat {
            let mut c_mat = StataMatrix::new(nr, nc, cdata.clone());
            c_mat.row_names = (1..=nr).map(|i| format!("r{i}")).collect();
            let mut cns_cols = b_mat.col_names.clone();
            let mut cns_eqs = b_mat.col_eqs.clone();
            cns_cols.push("_r".to_string());
            cns_eqs.push("_Cns".to_string());
            c_mat.col_names = cns_cols;
            c_mat.col_eqs = cns_eqs;
            self.e_matrices.insert("Cns".to_string(), c_mat);
        }
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("V_modelbased".to_string(), vmb_mat);
        self.r_matrices.insert("table".to_string(), r_tbl);
        self.e_sample = Some(model.sample_mask.clone());
        self.b_coefs = Some(companion.coef_map());
        self.se_coefs = Some(companion.se_map());
        self.last_regression = Some(companion);
        self.last_erm = Some(model.clone());
        self.last_bma = None;
        self.last_bayes = None;
        self.last_choice_model = None;
        self.last_dsge = None;

        if !quiet {
            for note in &model.collin_notes {
                println!("{note}");
            }
            display_erm_model(&model, level, coeflegend, noomitted);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Predict after ERM
    // -----------------------------------------------------------------------

    fn parse_erm_predict_opts(
        &self,
        model: &ErmFittedModel,
        ds: &Dataset,
        opts_str: &str,
    ) -> Result<(ErmPredictSpec, bool), String> {
        let mut stat = ErmPredStat::Default;
        let mut asf = ErmAsfMode::Asf;
        let mut eq_idx = model.main_idx;
        let mut target_exprs: Vec<(usize, String)> = Vec::new();
        let mut base_exprs: Vec<(usize, String)> = Vec::new();
        let mut fix_cols: Vec<usize> = Vec::new();
        let mut tlevel: Option<f64> = None;
        let mut outlevel: Option<f64> = None;
        let mut nooffset = false;
        let mut scores = false;
        let mut has_target = false;
        let mut has_fix_or_base = false;
        let mut has_eq = false;
        let mut is_treat_stat = false;

        for tok in split_erm_option_tokens(opts_str) {
            let low = tok.to_ascii_lowercase();
            if low == "mean" {
                stat = ErmPredStat::Mean;
            } else if low == "pr" {
                stat = ErmPredStat::Pr;
            } else if low == "xb" {
                stat = ErmPredStat::Xb;
            } else if low == "expmean" {
                stat = ErmPredStat::ExpMean;
            } else if low == "pomean" {
                stat = ErmPredStat::PoMean;
                is_treat_stat = true;
            } else if low == "te" {
                stat = ErmPredStat::Te;
                is_treat_stat = true;
            } else if low == "tet" {
                stat = ErmPredStat::Tet;
                is_treat_stat = true;
            } else if low == "asf" {
                asf = ErmAsfMode::Asf;
            } else if low == "fixedasf" || low == "noasf" {
                asf = ErmAsfMode::FixedAsf;
            } else if low == "nooffset" {
                nooffset = true;
            } else if low == "scores" || low == "score" {
                scores = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["ystar"]) {
                let (a, b) = inner.split_once(',').ok_or_else(|| rc_err(198, "ystar(a,b) requires two bounds"))?;
                stat = ErmPredStat::Ystar {
                    lo: parse_bound_spec(ds, a)?,
                    hi: parse_bound_spec(ds, b)?,
                };
            } else if let Some(inner) = parse_paren_option(&tok, &["e"]) {
                let (a, b) = inner.split_once(',').ok_or_else(|| rc_err(198, "e(a,b) requires two bounds"))?;
                stat = ErmPredStat::E {
                    lo: parse_bound_spec(ds, a)?,
                    hi: parse_bound_spec(ds, b)?,
                };
            } else if let Some(inner) = parse_paren_option(&tok, &["pr"]) {
                let (a, b) = inner.split_once(',').ok_or_else(|| rc_err(198, "pr(a,b) requires two bounds"))?;
                stat = ErmPredStat::PrRange {
                    lo: parse_bound_spec(ds, a)?,
                    hi: parse_bound_spec(ds, b)?,
                };
            } else if let Some(inner) = parse_paren_option(&tok, &["equation", "eq"]) {
                has_eq = true;
                let en = inner.trim();
                eq_idx = model
                    .equations
                    .iter()
                    .position(|e| e.name.eq_ignore_ascii_case(en))
                    .ok_or_else(|| rc_err(303, format!("equation {en} not found")))?;
            } else if let Some(inner) = parse_paren_option(&tok, &["tlevel", "tlev"]) {
                let trt = model
                    .treatment
                    .as_ref()
                    .ok_or_else(|| rc_err(198, "tlevel() requires a treatment model"))?;
                tlevel = Some(resolve_level_token(
                    &inner,
                    &trt.levels,
                    model.value_label_maps.get(&trt.name),
                )?);
            } else if let Some(inner) = parse_paren_option(&tok, &["outlevel", "outlev"]) {
                let eq = &model.equations[eq_idx];
                outlevel = Some(resolve_level_token(
                    &inner,
                    &eq.categories,
                    model.value_label_maps.get(&eq.name),
                )?);
            } else if let Some(inner) = parse_paren_option(&tok, &["target"]) {
                has_target = true;
                for spec in split_valspecs(&inner) {
                    let (vn, expr) = spec
                        .split_once('=')
                        .ok_or_else(|| rc_err(198, format!("invalid target() spec '{spec}'")))?;
                    let col = ds
                        .variable_index(vn.trim())
                        .ok_or_else(|| rc_err(111, format!("variable {} not found", vn.trim())))?;
                    target_exprs.push((col, expr.trim().to_string()));
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["fix"]) {
                has_fix_or_base = true;
                for vn in split_names(&inner) {
                    let col = ds
                        .column_index(&vn)
                        .map_err(|_| rc_err(111, format!("variable {vn} not found")))?;
                    if !fix_cols.contains(&col) {
                        fix_cols.push(col);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["base"]) {
                has_fix_or_base = true;
                for spec in split_valspecs(&inner) {
                    let (vn, expr) = spec
                        .split_once('=')
                        .ok_or_else(|| rc_err(198, format!("invalid base() spec '{spec}'")))?;
                    let col = ds
                        .column_index(vn.trim())
                        .map_err(|_| rc_err(111, format!("variable {} not found", vn.trim())))?;
                    base_exprs.push((col, strip_outer_parens(expr.trim()).to_string()));
                }
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in ERM predict")));
            }
        }
        if has_eq && eq_idx != model.main_idx && (has_target || has_fix_or_base || is_treat_stat) {
            return Err(rc_err(
                198,
                "equation() may not be combined with target(), fix(), base(), pomean, te, or tet",
            ));
        }
        Ok((
            ErmPredictSpec {
                stat,
                asf,
                eq_idx,
                target_overrides: HashMap::new(),
                target_exprs,
                base_overrides: HashMap::new(),
                base_exprs,
                fix_cols,
                tlevel,
                outlevel,
                nooffset,
            },
            scores,
        ))
    }

    pub(super) fn exec_predict_erm(&mut self, rest: &str) -> Result<(), String> {
        let model = self.active_erm()?;
        let (main, options) = split_comma(rest.trim());
        let (var_part, quals) = split_qualifiers(main)?;
        let raw_tokens: Vec<&str> = var_part.split_whitespace().collect();
        if raw_tokens.is_empty() {
            return Err(rc_err(102, "predict requires a new variable name"));
        }
        let (vtype, var_tokens) = match raw_tokens[0].to_ascii_lowercase().as_str() {
            "byte" => (VariableType::Byte, &raw_tokens[1..]),
            "int" => (VariableType::Int, &raw_tokens[1..]),
            "long" => (VariableType::Long, &raw_tokens[1..]),
            "float" => (VariableType::Float, &raw_tokens[1..]),
            "double" => (VariableType::Double, &raw_tokens[1..]),
            _ => (self.default_type, &raw_tokens[..]),
        };

        let ds_ref = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_rows = ds_ref.row_count();
        let (r_lo, r_hi) = if let Some(ref range) = quals.in_range {
            let (s, e) = parse_in_range(range, n_rows)?;
            (s, (e + 1).min(n_rows))
        } else {
            (0, n_rows)
        };
        let is_scores_req = split_erm_option_tokens(options)
            .iter()
            .any(|t| matches!(t.to_ascii_lowercase().as_str(), "scores" | "score"));
        let model = if is_scores_req {
            model
        } else {
            model.rebind_to_dataset(ds_ref)?
        };
        let (spec, scores) = self.parse_erm_predict_opts(&model, ds_ref, options)?;

        if scores {
            if model.sample_mask.is_empty() || model.sample_rows.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let p_dim = model.theta.len();
            let stub = var_tokens[0].trim_end_matches('*');
            let new_names: Vec<String> = if var_tokens.len() == 1 && var_tokens[0].ends_with('*') {
                (1..=p_dim).map(|k| format!("{stub}{k}")).collect()
            } else {
                if var_tokens.len() < p_dim {
                    return Err(rc_err(
                        102,
                        format!("too few variables specified; {p_dim} required for scores"),
                    ));
                }
                if var_tokens.len() > p_dim {
                    return Err(rc_err(
                        103,
                        format!("too many variables specified; {p_dim} allowed for scores"),
                    ));
                }
                var_tokens.iter().map(|s| (*s).to_string()).collect()
            };
            let mut cols_data = vec![vec![Cell::Missing; n_rows]; p_dim];
            if model.obs_scores_theta.len() == model.sample_rows.len() {
                for (s_idx, &r) in model.sample_rows.iter().enumerate() {
                    if r < r_lo || r >= r_hi || r >= n_rows {
                        continue;
                    }
                    if let Some(ref cond) = quals.condition {
                        let env = self.row_env(ds_ref, r);
                        if !evaluate(cond, &env)?.truthy() {
                            continue;
                        }
                    }
                    for (j, col) in cols_data.iter_mut().enumerate().take(p_dim) {
                        let v = model.obs_scores_theta[s_idx][j];
                        col[r] = if v.is_finite() { Cell::Number(v) } else { Cell::Missing };
                    }
                }
            } else if !model.panel_scores_theta.is_empty() {
                for (p_idx, pan) in model.panels.iter().enumerate() {
                    let r = model.sample_rows[pan[0]];
                    if r < r_lo || r >= r_hi || r >= n_rows {
                        continue;
                    }
                    if let Some(ref cond) = quals.condition {
                        let env = self.row_env(ds_ref, r);
                        if !evaluate(cond, &env)?.truthy() {
                            continue;
                        }
                    }
                    for (j, col) in cols_data.iter_mut().enumerate().take(p_dim) {
                        let v = model.panel_scores_theta[p_idx][j];
                        col[r] = if v.is_finite() { Cell::Number(v) } else { Cell::Missing };
                    }
                }
            }
            let ds = self.dataset.as_mut().unwrap();
            for (nm, data) in new_names.into_iter().take(p_dim).zip(cols_data) {
                if let Some(c) = ds.variable_index(&nm) {
                    return Err(rc_err(110, format!("variable {nm} already defined (col {c})")));
                }
                ds.add_variable(nm, vtype, data)?;
            }
            return Ok(());
        }

        // Determine multi-variable expansion (pomean, te, tet, or oprobit pr)
        let mut specs: Vec<ErmPredictSpec> = Vec::new();
        let mut var_names: Vec<String> = Vec::new();
        if matches!(spec.stat, ErmPredStat::PoMean) && spec.tlevel.is_none() && var_tokens.len() > 1 {
            let trt = model.treatment.as_ref().ok_or_else(|| rc_err(198, "pomean requires a treatment model"))?;
            for (k, &lv) in trt.levels.iter().enumerate() {
                if k >= var_tokens.len() {
                    break;
                }
                let mut sp = spec.clone();
                sp.tlevel = Some(lv);
                specs.push(sp);
                var_names.push(var_tokens[k].to_string());
            }
        } else if matches!(spec.stat, ErmPredStat::Te | ErmPredStat::Tet) && spec.tlevel.is_none() && var_tokens.len() > 1 {
            let trt = model.treatment.as_ref().ok_or_else(|| rc_err(198, "te/tet requires a treatment model"))?;
            for (k, &lv) in trt.levels.iter().skip(1).enumerate() {
                if k >= var_tokens.len() {
                    break;
                }
                let mut sp = spec.clone();
                sp.tlevel = Some(lv);
                specs.push(sp);
                var_names.push(var_tokens[k].to_string());
            }
        } else if model.equations[spec.eq_idx].kind == ErmEqKind::Oprobit
            && matches!(spec.stat, ErmPredStat::Default | ErmPredStat::Pr)
            && spec.outlevel.is_none()
            && (var_tokens.len() > 1 || var_tokens[0].ends_with('*'))
        {
            let cats = &model.equations[spec.eq_idx].categories;
            let names: Vec<String> = if var_tokens.len() == 1 && var_tokens[0].ends_with('*') {
                let stub = var_tokens[0].trim_end_matches('*');
                (1..=cats.len()).map(|k| format!("{stub}{k}")).collect()
            } else {
                var_tokens.iter().map(|s| (*s).to_string()).collect()
            };
            for (k, &lv) in cats.iter().enumerate() {
                if k >= names.len() {
                    break;
                }
                let mut sp = spec.clone();
                sp.outlevel = Some(lv);
                specs.push(sp);
                var_names.push(names[k].clone());
            }
        } else {
            specs.push(spec.clone());
            var_names.push(var_tokens[0].to_string());
        }

        let mut results: Vec<Vec<Cell>> = vec![vec![Cell::Missing; n_rows]; specs.len()];
        for (row, _) in ds_ref.rows.iter().enumerate().take(r_hi).skip(r_lo) {
            if let Some(ref cond) = quals.condition {
                let env = self.row_env(ds_ref, row);
                if !evaluate(cond, &env)?.truthy() {
                    continue;
                }
            }
            // Evaluate per-row `target(var=expr)` and `base(var=expr)` expressions
            let mut row_target_ov = HashMap::new();
            let mut row_base_ov = HashMap::new();
            let mut expr_missing = false;
            let env = self.row_env(ds_ref, row);
            for (col, expr) in &spec.target_exprs {
                match evaluate(strip_outer_parens(expr), &env)? {
                    Cell::Number(v) if v.is_finite() => {
                        row_target_ov.insert(*col, v);
                    }
                    _ => {
                        expr_missing = true;
                        break;
                    }
                }
            }
            if expr_missing {
                continue;
            }
            for (col, expr) in &spec.base_exprs {
                match evaluate(strip_outer_parens(expr), &env)? {
                    Cell::Number(v) if v.is_finite() => {
                        row_base_ov.insert(*col, v);
                    }
                    _ => {
                        expr_missing = true;
                        break;
                    }
                }
            }
            if expr_missing {
                continue;
            }
            for (si, sp) in specs.iter().enumerate() {
                let mut sp_row = sp.clone();
                sp_row.target_overrides.extend(row_target_ov.iter().map(|(&k, &v)| (k, v)));
                sp_row.base_overrides.extend(row_base_ov.iter().map(|(&k, &v)| (k, v)));
                if let Some(val) = model.eval_pred_for_row(ds_ref, row, &sp_row, &model.theta) {
                    if val.is_finite() {
                        results[si][row] = Cell::Number(val);
                    }
                }
            }
        }

        let ds = self.dataset.as_mut().unwrap();
        for (nm, data) in var_names.into_iter().zip(results) {
            if ds.variable_index(&nm).is_some() {
                return Err(rc_err(110, format!("variable {nm} already defined")));
            }
            ds.add_variable(nm, vtype, data)?;
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // estat teffects (and forwarding standard estat subcommands)
    // -----------------------------------------------------------------------

    pub(super) fn exec_erm_estat(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest.trim());
        let (sub, _) = super::split_word(main_part.trim());
        match sub.to_ascii_lowercase().as_str() {
            "teffects" | "teffect" | "teffec" | "teffe" | "teff" | "tef" | "te" => {
                self.exec_estat_teffects_erm(opts_part, quiet)
            }
            "ic" => self.exec_estat_ic(opts_part, quiet),
            "summarize" | "sum" | "su" => self.exec_estat_summarize_erm(opts_part, quiet),
            "vce" => self.exec_estat_vce(opts_part, quiet),
            other => Err(rc_err(198, format!("estat {other} is not valid after ERM estimation"))),
        }
    }

    fn exec_estat_summarize_erm(&mut self, _opts_part: &str, quiet: bool) -> Result<(), String> {
        let model = self.active_erm()?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        if model.sample_mask.is_empty() || model.sample_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let model = model.rebind_to_dataset(ds)?;
        let n_obs = model.n_obs;
        let is_fw = model.wtype.as_deref().is_some_and(|w| w.eq_ignore_ascii_case("fweight"))
            && model.obs_weights.len() == model.sample_rows.len();
        if !quiet {
            println!("Estimation sample {}                Number of obs = {n_obs}", model.cmd.as_str());
            println!("    Variable        Mean    Std. dev.       Min        Max");
        }
        let mut seen = std::collections::HashSet::new();
        let mut cols = Vec::new();
        let mut push_col = |c: usize| {
            if c < ds.variables.len() && seen.insert(c) {
                cols.push(c);
            }
        };
        let main_eq = &model.equations[model.main_idx];
        push_col(main_eq.depvar_col);
        if let Some(uc) = main_eq.depvar_u_col {
            push_col(uc);
        }
        for eq in &model.equations {
            push_col(eq.depvar_col);
            for t in &eq.terms {
                for ci in 0..ds.variables.len() {
                    if t.references_col(ci) {
                        push_col(ci);
                    }
                }
            }
        }
        if !quiet {
            for col in cols {
                let name = &ds.variables[col].name;
                let pairs: Vec<(f64, f64)> = model
                    .sample_rows
                    .iter()
                    .enumerate()
                    .filter_map(|(si, &r)| {
                        if r >= ds.rows.len() {
                            return None;
                        }
                        let v = ds.rows[r][col].as_number()?;
                        let w = if is_fw { model.obs_weights[si] } else { 1.0 };
                        Some((v, w))
                    })
                    .collect();
                if pairs.is_empty() {
                    continue;
                }
                let wsum: f64 = pairs.iter().map(|&(_, w)| w).sum();
                let mean = pairs.iter().map(|&(v, w)| w * v).sum::<f64>() / wsum;
                let sd = if wsum > 1.0 {
                    (pairs.iter().map(|&(v, w)| w * (v - mean).powi(2)).sum::<f64>() / (wsum - 1.0)).sqrt()
                } else {
                    0.0
                };
                let min = pairs.iter().map(|&(v, _)| v).fold(f64::INFINITY, f64::min);
                let max = pairs.iter().map(|&(v, _)| v).fold(f64::NEG_INFINITY, f64::max);
                println!(
                    "{:>12}  {:>10}  {:>10} {:>10} {:>10}",
                    name,
                    coef_table::fmt_g(mean, 9),
                    coef_table::fmt_g(sd, 9),
                    coef_table::fmt_g(min, 9),
                    coef_table::fmt_g(max, 9)
                );
            }
        }
        Ok(())
    }

    fn exec_estat_teffects_erm(&mut self, opts_part: &str, quiet: bool) -> Result<(), String> {
        let model = self.active_erm()?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        if model.sample_mask.is_empty()
            || model.sample_rows.is_empty()
            || model.sample_rows.iter().any(|&r| r >= ds.rows.len())
        {
            return Err(rc_err(2000, "no observations"));
        }
        let model = model.rebind_to_dataset(ds)?;
        let trt = model
            .treatment
            .clone()
            .ok_or_else(|| rc_err(198, "estat teffects requires a model fit with entreat() or extreat()"))?;

        let mut mode = "ate";
        let mut tlevels_req: Option<Vec<f64>> = None;
        let mut outlevels_req: Option<Vec<f64>> = None;
        let mut subpop_str: Option<String> = None;
        let mut level = model.level;
        for tok in split_erm_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if low == "ate" {
                mode = "ate";
            } else if low == "atet" {
                mode = "atet";
            } else if low == "pomean" || low == "pomeans" {
                mode = "pomean";
            } else if let Some(inner) = parse_paren_option(&tok, &["tlevel", "tlev"]) {
                let mut vs = Vec::new();
                for p in inner.split_whitespace() {
                    vs.push(resolve_level_token(p, &trt.levels, model.value_label_maps.get(&trt.name))?);
                }
                tlevels_req = Some(vs);
            } else if let Some(inner) = parse_paren_option(&tok, &["outlevel", "outlev"]) {
                let eq = &model.equations[model.main_idx];
                let mut vs = Vec::new();
                for p in inner.split_whitespace() {
                    vs.push(resolve_level_token(p, &eq.categories, model.value_label_maps.get(&eq.name))?);
                }
                outlevels_req = Some(vs);
            } else if let Some(inner) = parse_paren_option(&tok, &["subpop", "sub"]) {
                subpop_str = Some(inner);
            } else if let Some(lv_s) = parse_paren_option(&tok, &["level", "lev", "le"]) {
                level = lv_s
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({lv_s})")))?;
            } else if matches!(
                low.as_str(),
                "coeflegend" | "coefl" | "noomitted" | "vsquish" | "noemptycells"
                    | "baselevels" | "allbaselevels" | "nofvlabel" | "noci"
                    | "nopvalues" | "nolstretch"
            ) || parse_paren_option(&tok, &["cformat", "pformat", "sformat"]).is_some()
            {
                // Accepted display options
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in estat teffects")));
            }
        }

        let is_uncond = matches!(model.vce_name.as_str(), "robust" | "cluster");
        let n_s = model.sample_rows.len();
        let mut assumed_msg = false;

        // Build subpopulation mask aligned with `model.sample_rows`
        let sub_mask: Vec<bool> = if let Some(ref sp) = subpop_str {
            self.eval_subpop_mask(ds, &model.sample_rows, sp)?
        } else if mode == "atet" {
            let target_t = if trt.levels.len() > 1 {
                if trt.levels.len() > 2 && !quiet {
                    assumed_msg = true;
                }
                trt.levels[1]
            } else {
                trt.levels[0]
            };
            model
                .sample_rows
                .iter()
                .map(|&r| {
                    ds.rows[r][trt.col]
                        .as_number()
                        .is_some_and(|v| (v - target_t).abs() < 1e-9)
                })
                .collect()
        } else {
            vec![true; n_s]
        };
        let is_fw = model.wtype.as_deref().is_some_and(|w| w.eq_ignore_ascii_case("fweight"))
            && model.obs_weights.len() == n_s;
        let n_sub: usize = if is_fw {
            sub_mask
                .iter()
                .enumerate()
                .filter_map(|(si, &b)| if b { Some(model.obs_weights[si]) } else { None })
                .sum::<f64>()
                .round() as usize
        } else {
            sub_mask.iter().filter(|&&b| b).count()
        };
        if n_sub == 0 {
            return Err(rc_err(2000, "subpopulation is empty"));
        }
        let sub_rows: Vec<usize> = model
            .sample_rows
            .iter()
            .zip(sub_mask.iter())
            .filter_map(|(&r, &b)| if b { Some(r) } else { None })
            .collect();

        let base_lv = trt.levels[0];
        let fmt_t_lbl = |lv: f64| -> String {
            model
                .value_label_maps
                .get(&trt.name)
                .and_then(|m| m.get(&(lv.round() as i64)))
                .cloned()
                .unwrap_or_else(|| fmt_lv(lv))
        };
        let base_lbl = fmt_t_lbl(base_lv);
        let target_tlevels: Vec<f64> = if let Some(req) = tlevels_req {
            req
        } else if mode == "pomean" {
            trt.levels.clone()
        } else {
            trt.levels.iter().skip(1).copied().collect()
        };

        let is_op = model.cmd.is_oprobit();
        let out_levels: Vec<(usize, f64)> = if is_op {
            let cats = &model.equations[model.main_idx].categories;
            if let Some(req) = outlevels_req {
                req.into_iter()
                    .filter_map(|lv| cats.iter().position(|&c| (c - lv).abs() < 1e-9).map(|idx| (idx, lv)))
                    .collect()
            } else {
                cats.iter().copied().enumerate().collect()
            }
        } else {
            vec![(0, 0.0)]
        };

        let pred_stat = match mode {
            "pomean" => ErmPredStat::PoMean,
            "atet" => ErmPredStat::Tet,
            _ => ErmPredStat::Te,
        };
        let eq_prefix = match mode {
            "pomean" => "POmean",
            "atet" => "ATET",
            _ => "ATE",
        };

        let sub_weights: Option<Vec<f64>> = if model.wtype.is_some() && model.obs_weights.len() == n_s {
            Some(
                sub_mask
                    .iter()
                    .enumerate()
                    .filter_map(|(si, &b)| if b { Some(model.obs_weights[si]) } else { None })
                    .collect(),
            )
        } else {
            None
        };
        let empty_maps: Vec<HashMap<usize, f64>> = vec![HashMap::new(); sub_rows.len()];
        let mut cell_specs: Vec<ErmPredictSpec> = Vec::new();
        let mut eq_names: Vec<String> = Vec::new();
        let mut col_names: Vec<String> = Vec::new();
        let mut row_labels: Vec<String> = Vec::new();
        let mut legend_lines: Vec<String> = Vec::new();

        for &(oi, olv) in &out_levels {
            let eq_lbl = if is_op {
                let dep = &model.equations[model.main_idx].name;
                let olbl = model
                    .value_label_maps
                    .get(dep)
                    .and_then(|m| m.get(&(olv.round() as i64)))
                    .cloned();
                let en = format!("{eq_prefix}_Pr{}", oi + 1);
                if let Some(lbl) = olbl {
                    legend_lines.push(format!("{en}: Pr({dep}={}={lbl})", fmt_lv(olv)));
                } else {
                    legend_lines.push(format!("{en}: Pr({dep}={})", fmt_lv(olv)));
                }
                en
            } else {
                eq_prefix.to_string()
            };
            for &tlv in &target_tlevels {
                cell_specs.push(ErmPredictSpec {
                    stat: pred_stat.clone(),
                    asf: ErmAsfMode::Asf,
                    eq_idx: model.main_idx,
                    target_overrides: HashMap::new(),
                    target_exprs: Vec::new(),
                    base_overrides: HashMap::new(),
                    base_exprs: Vec::new(),
                    fix_cols: Vec::new(),
                    tlevel: Some(tlv),
                    outlevel: if is_op { Some(olv) } else { None },
                    nooffset: false,
                });
                eq_names.push(eq_lbl.clone());
                let tlbl = fmt_t_lbl(tlv);
                if mode == "pomean" {
                    col_names.push(format!("{}.{}", fmt_lv(tlv), trt.name));
                    row_labels.push(tlbl);
                } else {
                    col_names.push(format!("r{}vs{}.{}", fmt_lv(tlv), fmt_lv(base_lv), trt.name));
                    row_labels.push(format!("({tlbl} vs {base_lbl})"));
                }
            }
        }

        let eval_cells: Vec<ErmEvalCell<'_>> = cell_specs
            .iter()
            .map(|sp| ErmEvalCell {
                spec: sp,
                rows: &sub_rows,
                ov_maps: &empty_maps,
                base_maps: &empty_maps,
                weights: sub_weights.as_deref(),
                dydx_col: None,
            })
            .collect();
        let eval_out = eval_cells_means_and_grads(&model, ds, &eval_cells);
        let mut items: Vec<ErmMarginItem> = Vec::with_capacity(eval_out.len());
        for (mean, grad, sub_preds) in eval_out {
            let mut full_preds = vec![f64::NAN; n_s];
            let mut sp_i = 0usize;
            for (s_idx, fp_slot) in full_preds.iter_mut().enumerate().take(n_s) {
                if sub_mask[s_idx] {
                    *fp_slot = sub_preds[sp_i];
                    sp_i += 1;
                }
            }
            items.push((mean, grad, full_preds, sub_mask.clone()));
        }

        let v_mat = model.compute_margins_vce(&items, is_uncond);
        let m = items.len();
        let b_vec: Vec<f64> = items.iter().map(|it| it.0).collect();
        let z_crit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);

        let mut rb = StataMatrix::new(1, m, b_vec.clone());
        rb.row_names = vec!["y1".to_string()];
        rb.col_names = col_names.clone();
        rb.col_eqs = eq_names.clone();

        let mut rv = StataMatrix::new(m, m, v_mat.iter().flatten().copied().collect());
        rv.row_names = col_names.clone();
        rv.row_eqs = eq_names.clone();
        rv.col_names = col_names.clone();
        rv.col_eqs = eq_names.clone();

        let mut rt_data = vec![0.0; 9 * m];
        for j in 0..m {
            let bv = b_vec[j];
            let se = v_mat[j][j].max(0.0).sqrt();
            let zv = if se > 0.0 { bv / se } else { f64::NAN };
            let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
            rt_data[j] = bv;
            rt_data[m + j] = se;
            rt_data[2 * m + j] = zv;
            rt_data[3 * m + j] = pv;
            rt_data[4 * m + j] = bv - z_crit * se;
            rt_data[5 * m + j] = bv + z_crit * se;
            rt_data[6 * m + j] = f64::NAN;
            rt_data[7 * m + j] = z_crit;
            rt_data[8 * m + j] = 0.0;
        }
        let mut r_tbl = StataMatrix::new(9, m, rt_data);
        r_tbl.row_names = vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
            .into_iter()
            .map(String::from)
            .collect();
        r_tbl.col_names = col_names;
        r_tbl.col_eqs = eq_names.clone();

        let r_vce = if is_uncond { "unconditional" } else { "delta" };
        let r_vcetype = if is_uncond { "Unconditional" } else { "Delta-method" };
        self.r_results.insert("vce".to_string(), Cell::String(r_vce.to_string()));
        self.r_results.insert("vcetype".to_string(), Cell::String(r_vcetype.to_string()));
        if let Some(ref cv) = model.cluster_name {
            self.r_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        self.r_matrices.insert("b".to_string(), rb);
        self.r_matrices.insert("V".to_string(), rv);
        self.r_matrices.insert("table".to_string(), r_tbl);

        if !quiet {
            if assumed_msg {
                println!("(subpopulation of first non-control treatment level assumed)");
            }
            println!("Predictive margins                                        Number of obs   = {:>9}", fmt_int_comma(model.n_obs));
            if mode == "atet" || subpop_str.is_some() {
                println!("{:>58}Subpop. no. obs = {:>9}", "", fmt_int_comma(n_sub));
            }
            for ln in &legend_lines {
                println!("{ln}");
            }
            if let (Some(g), Some(ref cv)) = (model.n_clust, &model.cluster_name) {
                if model.vce_name == "cluster" {
                    println!("{:>24}(Std. err. adjusted for {} clusters in {cv})", "", fmt_int_comma(g));
                }
            }
            println!("{}", "-".repeat(78));
            let lvl_str = fmt_lv(level);
            println!("{:>13} | {:>11} {:>10} {:>7} {:>7}    [{lvl_str}% conf. interval]", "", "", r_vcetype, "", "");
            println!("{:>13} | {:>11} {:>10} {:>7} {:>7}", "", "Margin", "std. err.", "z", "P>|z|");
            println!("{}+{}", "-".repeat(14), "-".repeat(63));
            let mut cur_eq = String::new();
            for j in 0..m {
                if eq_names[j] != cur_eq {
                    if !cur_eq.is_empty() {
                        println!("{:>13} |", "");
                    }
                    println!("{:<13} |", eq_names[j]);
                    println!("{:>13} |", trt.name);
                    cur_eq = eq_names[j].clone();
                }
                let bv = b_vec[j];
                let se = v_mat[j][j].max(0.0).sqrt();
                let zv = if se > 0.0 { bv / se } else { f64::NAN };
                let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
                let ll = bv - z_crit * se;
                let ul = bv + z_crit * se;
                println!(
                    "{:>13} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>10} {:>10}",
                    row_labels[j],
                    fmt_coef(bv),
                    fmt_coef(se),
                    zv,
                    pv,
                    fmt_coef(ll),
                    fmt_coef(ul)
                );
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    fn eval_subpop_mask(
        &self,
        ds: &Dataset,
        sample_rows: &[usize],
        subpop_str: &str,
    ) -> Result<Vec<bool>, String> {
        let s = subpop_str.trim();
        let (var_opt, cond_opt) = if let Some(rest_if) = s.strip_prefix("if ") {
            (None, Some(rest_if.trim()))
        } else if let Some(pos) = s.find(" if ") {
            (Some(s[..pos].trim()), Some(s[pos + 4..].trim()))
        } else {
            (Some(s), None)
        };
        let vcol_opt = if let Some(vn) = var_opt {
            Some(
                ds.variable_index(vn)
                    .ok_or_else(|| rc_err(111, format!("variable {vn} not found")))?,
            )
        } else {
            None
        };
        let mut mask = Vec::with_capacity(sample_rows.len());
        for &r in sample_rows {
            let mut inc = true;
            if let Some(vc) = vcol_opt {
                inc = ds.rows[r][vc].as_number().is_some_and(|v| v != 0.0);
            }
            if inc {
                if let Some(cond) = cond_opt {
                    let env = self.row_env(ds, r);
                    inc = evaluate(cond, &env)?.truthy();
                }
            }
            mask.push(inc);
        }
        Ok(mask)
    }

    // -----------------------------------------------------------------------
    // ERM margins handler (supports all manual ERM margins patterns)
    // -----------------------------------------------------------------------

    pub(super) fn exec_margins_erm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let model = self.active_erm()?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let model = model.rebind_to_dataset(ds)?;
        let (main_part, opts_part) = split_comma(rest.trim());
        let (mlist_str, quals) = split_qualifiers(main_part)?;

        // Parse options
        let mut at_specs: Vec<Vec<(usize, String, String)>> = Vec::new();
        let mut predict_specs_raw: Vec<String> = Vec::new();
        let mut over_vars: Vec<(usize, String)> = Vec::new();
        let mut dydx_raw: Vec<String> = Vec::new();
        let mut subpop_str: Option<String> = None;
        let mut is_uncond = false;
        let mut noesample = false;
        let mut contrast_at_r = false;
        let mut contrast_pred_r = false;
        let mut contrast_nowald = false;
        let mut contrast_effects = false;
        let mut has_contrast = false;
        let mut level = model.level;

        for tok in split_erm_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&tok, &["at"]) {
                let mut pairs = Vec::new();
                for sp in split_valspecs(&inner) {
                    if let Some((vn, rhs)) = sp.split_once('=') {
                        let vn = vn.trim();
                        let rhs = rhs.trim();
                        let col = ds
                            .column_index(vn)
                            .map_err(|_| rc_err(111, format!("variable {vn} not found")))?;
                        let canon = ds.variables[col].name.clone();
                        // Handle `var=(2 3)` expansion into multiple at_specs
                        if rhs.starts_with('(') && rhs.ends_with(')') && !rhs.to_ascii_lowercase().starts_with("generate(") {
                            let inside = rhs[1..rhs.len() - 1].trim();
                            let vals: Vec<&str> = inside.split_whitespace().collect();
                            if vals.len() > 1 {
                                for v in vals {
                                    at_specs.push(vec![(col, canon.clone(), v.to_string())]);
                                }
                                continue;
                            }
                        }
                        pairs.push((col, canon, rhs.to_string()));
                    }
                }
                if !pairs.is_empty() {
                    at_specs.push(pairs);
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["dydx"]) {
                for raw_v in split_names(&inner) {
                    dydx_raw.push(raw_v);
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["predict", "pred"]) {
                predict_specs_raw.push(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["over"]) {
                for vn in split_names(&inner) {
                    let col = ds
                        .column_index(&vn)
                        .map_err(|_| rc_err(111, format!("variable {vn} not found")))?;
                    over_vars.push((col, ds.variables[col].name.clone()));
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["subpop", "sub"]) {
                subpop_str = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
                let vl = inner.trim().to_ascii_lowercase();
                if vl == "unconditional" || vl == "uncond" {
                    is_uncond = true;
                } else if vl == "delta" || vl == "deltamethod" {
                    is_uncond = false;
                } else {
                    return Err(rc_err(198, format!("vce({inner}) not allowed in ERM margins")));
                }
            } else if low == "noesample" {
                noesample = true;
            } else if low == "contrast" {
                has_contrast = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["contrast"]) {
                has_contrast = true;
                let il = inner.to_ascii_lowercase();
                if il.contains("at(r") {
                    contrast_at_r = true;
                }
                if il.contains("predict(r") {
                    contrast_pred_r = true;
                }
                if il.contains("nowald") {
                    contrast_nowald = true;
                }
                if il.contains("effect") {
                    contrast_effects = true;
                }
            } else if let Some(lv_s) = parse_paren_option(&tok, &["level", "lev", "le"]) {
                level = lv_s
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({lv_s})")))?;
            } else if matches!(
                low.as_str(),
                "noatlegend" | "coeflegend" | "coefl" | "noomitted" | "vsquish" | "noemptycells"
                    | "baselevels" | "allbaselevels" | "nofvlabel" | "noci"
                    | "nopvalues" | "nolstretch"
            ) || parse_paren_option(&tok, &["cformat", "pformat", "sformat", "fvwrap", "fvwrapon"]).is_some()
            {
                // Accepted display options
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in ERM margins")));
            }
        }

        // Parse predict() specs before resolving margin_vars / dydx_raw
        let pred_specs: Vec<ErmPredictSpec> = if predict_specs_raw.is_empty() {
            vec![ErmPredictSpec {
                stat: ErmPredStat::Default,
                asf: ErmAsfMode::Asf,
                eq_idx: model.main_idx,
                target_overrides: HashMap::new(),
                target_exprs: Vec::new(),
                base_overrides: HashMap::new(),
                base_exprs: Vec::new(),
                fix_cols: Vec::new(),
                tlevel: None,
                outlevel: None,
                nooffset: false,
            }]
        } else {
            let mut ps = Vec::new();
            for raw in &predict_specs_raw {
                let (sp, _) = self.parse_erm_predict_opts(&model, ds, raw)?;
                ps.push(sp);
            }
            ps
        };

        // Determine base evaluation rows
        let n_rows = ds.row_count();
        let (r_lo, r_hi) = if let Some(ref range) = quals.in_range {
            let (s, e) = parse_in_range(range, n_rows)?;
            (s, (e + 1).min(n_rows))
        } else {
            (0, n_rows)
        };
        let mut base_rows: Vec<usize> = Vec::new();
        for r in r_lo..r_hi {
            if !noesample && !model.sample_mask.get(r).copied().unwrap_or(false) {
                continue;
            }
            if let Some(ref cond) = quals.condition {
                let env = self.row_env(ds, r);
                if !evaluate(cond, &env)?.truthy() {
                    continue;
                }
            }
            base_rows.push(r);
        }
        if base_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        if noesample && is_uncond {
            return Err(rc_err(
                198,
                "option noesample not allowed with vce(unconditional)",
            ));
        }
        let sample_row_to_sidx: HashMap<usize, usize> = model
            .sample_rows
            .iter()
            .enumerate()
            .map(|(i, &r)| (r, i))
            .collect();

        let sub_base_mask_rows: Vec<bool> = if let Some(ref sp) = subpop_str {
            self.eval_subpop_mask(ds, &base_rows, sp)?
        } else {
            vec![true; base_rows.len()]
        };
        let n_sub_total: usize = sub_base_mask_rows.iter().filter(|&&b| b).count();
        if n_sub_total == 0 {
            return Err(rc_err(2000, "subpopulation is empty"));
        }
        let is_fw = model.wtype.as_deref().is_some_and(|w| w.eq_ignore_ascii_case("fweight"))
            && !noesample
            && model.obs_weights.len() == model.sample_rows.len();
        let n_obs_disp: usize = if is_fw {
            base_rows
                .iter()
                .filter_map(|r| sample_row_to_sidx.get(r).map(|&si| model.obs_weights[si]))
                .sum::<f64>()
                .round() as usize
        } else {
            base_rows.len()
        };
        let n_sub_disp: usize = if is_fw {
            base_rows
                .iter()
                .zip(sub_base_mask_rows.iter())
                .filter_map(|(r, &b)| {
                    if b {
                        sample_row_to_sidx.get(r).map(|&si| model.obs_weights[si])
                    } else {
                        None
                    }
                })
                .sum::<f64>()
                .round() as usize
        } else {
            n_sub_total
        };

        let level_rows: &[usize] = if noesample || model.sample_mask.is_empty() {
            &base_rows
        } else {
            &model.sample_rows
        };

        // Parse marginlist: one or more space-separated `r.var`, `r(0 1).var`, `i(0 1).var`, `var`
        let mut margin_vars: Vec<(usize, String, Vec<f64>, bool)> = Vec::new();
        for mtok in split_erm_option_tokens(mlist_str.trim()) {
            if let Some((op, vn)) = mtok.split_once('.') {
                let col = ds
                    .column_index(vn.trim())
                    .map_err(|_| rc_err(111, format!("variable {} not found", vn.trim())))?;
                let canon = ds.variables[col].name.clone();
                let op_low = op.trim().to_ascii_lowercase();
                let is_r = op_low.starts_with('r');
                if is_r {
                    has_contrast = true;
                }
                let levels = if let Some(l_pos) = op_low.find('(') {
                    let r_pos = op_low.find(')').unwrap_or(op_low.len());
                    op_low[l_pos + 1..r_pos]
                        .split_whitespace()
                        .map(|s| s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid level '{s}' in {mtok}"))))
                        .collect::<Result<Vec<f64>, String>>()?
                } else {
                    sorted_unique_levels(ds, col, level_rows)
                };
                if levels.is_empty() {
                    return Err(rc_err(2000, format!("no levels found for {canon}")));
                }
                margin_vars.push((col, canon, levels, is_r));
            } else {
                let col = ds
                    .column_index(&mtok)
                    .map_err(|_| rc_err(111, format!("variable {mtok} not found")))?;
                let canon = ds.variables[col].name.clone();
                let levels = sorted_unique_levels(ds, col, level_rows);
                if levels.is_empty() {
                    return Err(rc_err(2000, format!("no levels found for {canon}")));
                }
                margin_vars.push((col, canon, levels, false));
            }
        }

        // Resolve dydx() tokens (supporting `*`, `_all`, wildcards/ranges, and treatment/PO factor detection)
        let targets_main = pred_specs.iter().any(|sp| sp.eq_idx == model.main_idx);
        let classify_dydx_col = |col: usize, explicit_fac: bool, explicit_cont: bool| -> bool {
            if explicit_fac {
                return true;
            }
            if explicit_cont {
                return false;
            }
            let is_treat_or_po = targets_main
                && (model.treatment.as_ref().is_some_and(|t| t.col == col)
                    || model.po_factors.iter().any(|pf| pf.col == col));
            if is_treat_or_po {
                return true;
            }
            let scan_eq = |eq_i: usize, saw_ind: &mut bool, saw_var: &mut bool| {
                for t in &model.equations[eq_i].terms {
                    match t {
                        ErmTerm::Ind { col: tc, .. } if *tc == col => *saw_ind = true,
                        ErmTerm::Var(tc) if *tc == col => *saw_var = true,
                        ErmTerm::Prod(ps) => {
                            for p in ps {
                                match p {
                                    ErmTerm::Ind { col: tc, .. } if *tc == col => *saw_ind = true,
                                    ErmTerm::Var(tc) if *tc == col => *saw_var = true,
                                    _ => {}
                                }
                            }
                        }
                        _ => {}
                    }
                }
            };
            let mut saw_ind = false;
            let mut saw_var = false;
            for sp in &pred_specs {
                scan_eq(sp.eq_idx, &mut saw_ind, &mut saw_var);
            }
            if !saw_ind && !saw_var {
                for eq_i in 0..model.equations.len() {
                    scan_eq(eq_i, &mut saw_ind, &mut saw_var);
                }
            }
            saw_ind && !saw_var
        };
        let mut dydx_vars: Vec<(usize, String, bool)> = Vec::new();
        for raw_v in &dydx_raw {
            let (explicit_fac, explicit_cont, vn) = if let Some((pref, v)) = raw_v.split_once('.') {
                let pl = pref.to_ascii_lowercase();
                if pl == "c" {
                    (false, true, v.trim())
                } else if pl == "i" || pl.starts_with('r') || pl.starts_with("ib") {
                    (true, false, v.trim())
                } else {
                    return Err(rc_err(198, format!("unsupported dydx() term '{raw_v}'")));
                }
            } else {
                (false, false, raw_v.trim())
            };
            if vn == "*" || vn.eq_ignore_ascii_case("_all") {
                let mut model_cols: Vec<usize> = Vec::new();
                for sp in &pred_specs {
                    for t in &model.equations[sp.eq_idx].terms {
                        t.collect_cols(&mut model_cols);
                    }
                }
                if targets_main {
                    if let Some(ref trt) = model.treatment {
                        if !model_cols.contains(&trt.col) {
                            model_cols.push(trt.col);
                        }
                    }
                    for pf in &model.po_factors {
                        if !model_cols.contains(&pf.col) {
                            model_cols.push(pf.col);
                        }
                    }
                }
                let emit_eq_order: Vec<usize> = std::iter::once(model.main_idx)
                    .chain((0..model.main_idx).rev())
                    .collect();
                for ei in emit_eq_order {
                    for t in &model.equations[ei].terms {
                        t.collect_cols(&mut model_cols);
                    }
                }
                for col in model_cols {
                    if col >= ds.variables.len() {
                        continue;
                    }
                    let canon = ds.variables[col].name.clone();
                    let is_fac = classify_dydx_col(col, explicit_fac, explicit_cont);
                    if !dydx_vars.iter().any(|x| x.0 == col && x.2 == is_fac) {
                        dydx_vars.push((col, canon, is_fac));
                    }
                }
            } else if vn.contains('*') || vn.contains('?') || vn.contains('-') {
                let cols = expand_varlist_columns(ds, vn)
                    .map_err(|e| rc_err(111, e))?;
                for col in cols {
                    let canon = ds.variables[col].name.clone();
                    let is_fac = classify_dydx_col(col, explicit_fac, explicit_cont);
                    if !dydx_vars.iter().any(|x| x.0 == col && x.2 == is_fac) {
                        dydx_vars.push((col, canon, is_fac));
                    }
                }
            } else {
                let col = ds
                    .column_index(vn)
                    .map_err(|_| rc_err(111, format!("variable {vn} not found")))?;
                let canon = ds.variables[col].name.clone();
                let is_fac = classify_dydx_col(col, explicit_fac, explicit_cont);
                dydx_vars.push((col, canon, is_fac));
            }
        }

        // Build over() combinations
        let over_combos: Vec<Vec<f64>> = if over_vars.is_empty() {
            vec![vec![]]
        } else {
            let mut combos = vec![vec![]];
            for &(oc, _) in &over_vars {
                let lvs = sorted_unique_levels(
                    ds,
                    oc,
                    &base_rows
                        .iter()
                        .zip(sub_base_mask_rows.iter())
                        .filter_map(|(&r, &b)| if b { Some(r) } else { None })
                        .collect::<Vec<_>>(),
                );
                let mut next = Vec::new();
                for c in &combos {
                    for &lv in &lvs {
                        let mut nc = c.clone();
                        nc.push(lv);
                        next.push(nc);
                    }
                }
                combos = next;
            }
            combos
        };

        let n_at = at_specs.len().max(1);
        let n_pred = pred_specs.len();
        let r_mvars: Vec<usize> = margin_vars
            .iter()
            .enumerate()
            .filter_map(|(i, x)| if x.3 { Some(i) } else { None })
            .collect();
        if r_mvars.len() > 1 {
            return Err(rc_err(198, "multiple contrast margin variables are not supported"));
        }
        let has_r_mvar = r_mvars.len() == 1;
        let has_any_contrast = (contrast_at_r && n_at >= 2) || (contrast_pred_r && n_pred >= 2) || has_r_mvar;
        if has_any_contrast && dydx_vars.iter().any(|x| x.2) {
            return Err(rc_err(198, "factor dydx() cannot be combined with contrasts"));
        }

        // Build Cartesian combinations for non-`r.` margin variables
        let margin_combos: Vec<Vec<(usize, String, f64)>> = {
            let non_r: Vec<_> = margin_vars.iter().filter(|x| !x.3).collect();
            if non_r.is_empty() {
                vec![vec![]]
            } else {
                let mut combos = vec![vec![]];
                for (mc, mn, lvs, _) in non_r {
                    let mut next = Vec::new();
                    for c in &combos {
                        for &lv in lvs {
                            let mut nc = c.clone();
                            nc.push((*mc, mn.clone(), lv));
                            next.push(nc);
                        }
                    }
                    combos = next;
                }
                combos
            }
        };

        // Pre-build raw cell specs for one batched parallel evaluation pass
        struct RawCellData {
            pred_i: usize,
            rows_out: Vec<usize>,
            full_mask: Vec<bool>,
            ov_maps: Vec<HashMap<usize, f64>>,
            base_maps: Vec<HashMap<usize, f64>>,
            weights: Option<Vec<f64>>,
            dydx_col: Option<usize>,
            omitted: bool,
        }
        let use_weights = !noesample && model.wtype.is_some() && model.obs_weights.len() == model.sample_rows.len();
        let mut raw_cells: Vec<RawCellData> = Vec::new();

        let build_raw_cell = |pred_i: usize,
                              at_i: usize,
                              m_combo: &[(usize, String, f64)],
                              over_combo: &[f64],
                              dydx_col: Option<usize>|
         -> Result<RawCellData, String> {
            let spec = &pred_specs[pred_i];
            let mut rows_out = Vec::new();
            let mut full_mask = vec![false; model.sample_rows.len()];
            let mut ov_maps = Vec::new();
            let mut base_maps = Vec::new();
            let mut w_vec = Vec::new();
            for (bi, &r) in base_rows.iter().enumerate() {
                if !sub_base_mask_rows[bi] {
                    continue;
                }
                let mut match_ov = true;
                for (oi, &(oc, _)) in over_vars.iter().enumerate() {
                    match ds.rows[r][oc].as_number() {
                        Some(v) if (v - over_combo[oi]).abs() < 1e-9 => {}
                        _ => {
                            match_ov = false;
                            break;
                        }
                    }
                }
                if !match_ov {
                    continue;
                }
                let mut ov = spec.target_overrides.clone();
                let mut bv = spec.base_overrides.clone();
                let mut row_ok = true;
                if !spec.target_exprs.is_empty() || !spec.base_exprs.is_empty() || at_i < at_specs.len() {
                    let env = self.row_env(ds, r);
                    for (col, expr) in &spec.target_exprs {
                        match evaluate(strip_outer_parens(expr), &env)? {
                            Cell::Number(v) if v.is_finite() => {
                                ov.insert(*col, v);
                            }
                            _ => {
                                row_ok = false;
                                break;
                            }
                        }
                    }
                    if row_ok {
                        for (col, expr) in &spec.base_exprs {
                            match evaluate(strip_outer_parens(expr), &env)? {
                                Cell::Number(v) if v.is_finite() => {
                                    bv.insert(*col, v);
                                }
                                _ => {
                                    row_ok = false;
                                    break;
                                }
                            }
                        }
                    }
                    if row_ok && at_i < at_specs.len() {
                        for (col, _, rhs) in &at_specs[at_i] {
                            let expr_s = if rhs.to_ascii_lowercase().starts_with("generate(") && rhs.ends_with(')') {
                                let lp = rhs.find('(').unwrap();
                                rhs[lp + 1..rhs.len() - 1].trim()
                            } else {
                                rhs.as_str()
                            };
                            match evaluate(strip_outer_parens(expr_s), &env)? {
                                Cell::Number(v) if v.is_finite() => {
                                    ov.insert(*col, v);
                                }
                                _ => {
                                    row_ok = false;
                                    break;
                                }
                            }
                        }
                    }
                }
                if !row_ok {
                    continue;
                }
                for &(mc, _, mv) in m_combo {
                    ov.insert(mc, mv);
                }
                rows_out.push(r);
                ov_maps.push(ov);
                base_maps.push(bv);
                if let Some(&si) = sample_row_to_sidx.get(&r) {
                    full_mask[si] = true;
                    if use_weights {
                        w_vec.push(model.obs_weights[si]);
                    }
                } else if use_weights {
                    w_vec.push(1.0);
                }
            }
            let omitted = rows_out.is_empty();
            Ok(RawCellData {
                pred_i,
                rows_out,
                full_mask,
                ov_maps,
                base_maps,
                weights: if use_weights { Some(w_vec) } else { None },
                dydx_col,
                omitted,
            })
        };

        let fmt_val_lbl = |vname: &str, lv: f64| -> String {
            model
                .value_label_maps
                .get(vname)
                .and_then(|m| m.get(&(lv.round() as i64)))
                .cloned()
                .unwrap_or_else(|| fmt_lv(lv))
        };
        let fmt_over_lbl = |combo: &[f64]| -> String {
            combo
                .iter()
                .enumerate()
                .map(|(oi, &lv)| fmt_val_lbl(&over_vars[oi].1, lv))
                .collect::<Vec<_>>()
                .join(" ")
        };
        let fmt_over_cn = |combo: &[f64]| -> String {
            combo
                .iter()
                .enumerate()
                .map(|(oi, &lv)| format!("{}.{}", fmt_lv(lv), over_vars[oi].1))
                .collect::<Vec<_>>()
                .join("#")
        };
        let fmt_mc_lbl = |mc: &[(usize, String, f64)]| -> String {
            mc.iter()
                .map(|(_, mn, lv)| fmt_val_lbl(mn, *lv))
                .collect::<Vec<_>>()
                .join(" ")
        };
        let fmt_mc_cn = |mc: &[(usize, String, f64)]| -> String {
            mc.iter()
                .map(|(_, mn, lv)| format!("{}.{mn}", fmt_lv(*lv)))
                .collect::<Vec<_>>()
                .join("#")
        };

        enum CellAssembly {
            Direct { idx: usize },
            Diff { idx0: usize, idx1: usize },
        }
        let mut assemblies: Vec<CellAssembly> = Vec::new();
        let mut labels: Vec<String> = Vec::new();
        let mut col_names: Vec<String> = Vec::new();
        let mut col_eqs: Vec<String> = Vec::new();

        let dydx_contrast_list: Vec<(Option<usize>, Option<&str>)> = if dydx_vars.is_empty() {
            vec![(None, None)]
        } else {
            dydx_vars.iter().map(|(c, n, _)| (Some(*c), Some(n.as_str()))).collect()
        };

        if contrast_at_r && n_at >= 2 {
            for &(dcol_opt, dname_opt) in &dydx_contrast_list {
                for pi in 0..n_pred {
                    for mc in &margin_combos {
                        for oc in &over_combos {
                            let idx0 = raw_cells.len();
                            raw_cells.push(build_raw_cell(pi, 0, mc, oc, dcol_opt)?);
                            for ai in 1..n_at {
                                let idx1 = raw_cells.len();
                                raw_cells.push(build_raw_cell(pi, ai, mc, oc, dcol_opt)?);
                                assemblies.push(CellAssembly::Diff { idx0, idx1 });
                                let mut lbl_parts = vec![format!("({} vs 1)", ai + 1)];
                                let mut cn_parts = vec![format!("r{}vs1._at", ai + 1)];
                                if let Some(dn) = dname_opt {
                                    lbl_parts.insert(0, dn.to_string());
                                    if dydx_contrast_list.len() > 1 {
                                        cn_parts.insert(0, dn.to_string());
                                    }
                                }
                                if n_pred > 1 {
                                    lbl_parts.push(format!("p{}", pi + 1));
                                    cn_parts.push(format!("{}._predict", pi + 1));
                                }
                                if !mc.is_empty() {
                                    lbl_parts.push(fmt_mc_lbl(mc));
                                    cn_parts.push(fmt_mc_cn(mc));
                                }
                                if !oc.is_empty() {
                                    lbl_parts.push(fmt_over_lbl(oc));
                                    cn_parts.push(fmt_over_cn(oc));
                                }
                                labels.push(lbl_parts.join(" "));
                                col_names.push(cn_parts.join("#"));
                                col_eqs.push(dname_opt.unwrap_or("_at").to_string());
                            }
                        }
                    }
                }
            }
        } else if contrast_pred_r && n_pred >= 2 {
            for &(dcol_opt, dname_opt) in &dydx_contrast_list {
                for ai in 0..n_at {
                    for mc in &margin_combos {
                        for oc in &over_combos {
                            let idx0 = raw_cells.len();
                            raw_cells.push(build_raw_cell(0, ai, mc, oc, dcol_opt)?);
                            for pi in 1..n_pred {
                                let idx1 = raw_cells.len();
                                raw_cells.push(build_raw_cell(pi, ai, mc, oc, dcol_opt)?);
                                assemblies.push(CellAssembly::Diff { idx0, idx1 });
                                let mut lbl_parts = vec![format!("({} vs 1)", pi + 1)];
                                let mut cn_parts = vec![format!("r{}vs1._predict", pi + 1)];
                                if let Some(dn) = dname_opt {
                                    lbl_parts.insert(0, dn.to_string());
                                    if dydx_contrast_list.len() > 1 {
                                        cn_parts.insert(0, dn.to_string());
                                    }
                                }
                                if n_at > 1 {
                                    lbl_parts.push(format!("at{}", ai + 1));
                                    cn_parts.push(format!("{}._at", ai + 1));
                                }
                                if !mc.is_empty() {
                                    lbl_parts.push(fmt_mc_lbl(mc));
                                    cn_parts.push(fmt_mc_cn(mc));
                                }
                                if !oc.is_empty() {
                                    lbl_parts.push(fmt_over_lbl(oc));
                                    cn_parts.push(fmt_over_cn(oc));
                                }
                                labels.push(lbl_parts.join(" "));
                                col_names.push(cn_parts.join("#"));
                                col_eqs.push(dname_opt.unwrap_or("_predict").to_string());
                            }
                        }
                    }
                }
            }
        } else if has_r_mvar {
            let (mcol, ref mname, ref mlvs, _) = margin_vars[r_mvars[0]];
            let base_lv = mlvs[0];
            let base_lbl = fmt_val_lbl(mname, base_lv);
            for &(dcol_opt, dname_opt) in &dydx_contrast_list {
                for pi in 0..n_pred {
                    for ai in 0..n_at {
                        for mc in &margin_combos {
                            for oc in &over_combos {
                                let mut mc0 = mc.clone();
                                mc0.retain(|x| x.0 != mcol);
                                mc0.push((mcol, mname.clone(), base_lv));
                                let idx0 = raw_cells.len();
                                raw_cells.push(build_raw_cell(pi, ai, &mc0, oc, dcol_opt)?);
                                for &lv in mlvs.iter().skip(1) {
                                    let mut mc1 = mc.clone();
                                    mc1.retain(|x| x.0 != mcol);
                                    mc1.push((mcol, mname.clone(), lv));
                                    let idx1 = raw_cells.len();
                                    raw_cells.push(build_raw_cell(pi, ai, &mc1, oc, dcol_opt)?);
                                    assemblies.push(CellAssembly::Diff { idx0, idx1 });
                                    let tl = fmt_val_lbl(mname, lv);
                                    let mut lbl_parts = vec![format!("({tl} vs {base_lbl})")];
                                    let mut cn_parts = vec![format!("r{}vs{}.{mname}", fmt_lv(lv), fmt_lv(base_lv))];
                                    if let Some(dn) = dname_opt {
                                        lbl_parts.insert(0, dn.to_string());
                                        if dydx_contrast_list.len() > 1 {
                                            cn_parts.insert(0, dn.to_string());
                                        }
                                    }
                                    if n_pred > 1 {
                                        lbl_parts.push(format!("p{}", pi + 1));
                                        cn_parts.push(format!("{}._predict", pi + 1));
                                    }
                                    if n_at > 1 {
                                        lbl_parts.push(format!("{}", ai + 1));
                                        cn_parts.push(format!("{}._at", ai + 1));
                                    }
                                    if !mc.is_empty() {
                                        lbl_parts.push(fmt_mc_lbl(mc));
                                        cn_parts.push(fmt_mc_cn(mc));
                                    }
                                    if !oc.is_empty() {
                                        lbl_parts.push(fmt_over_lbl(oc));
                                        cn_parts.push(fmt_over_cn(oc));
                                    }
                                    labels.push(lbl_parts.join(" "));
                                    col_names.push(cn_parts.join("#"));
                                    col_eqs.push(dname_opt.unwrap_or(mname.as_str()).to_string());
                                }
                            }
                        }
                    }
                }
            }
        } else if !dydx_vars.is_empty() {
            for &(dcol, ref dname, is_fac) in &dydx_vars {
                if is_fac {
                    let dlvs = sorted_unique_levels(ds, dcol, level_rows);
                    if dlvs.len() < 2 {
                        continue;
                    }
                    let base_lv = dlvs[0];
                    let base_lbl = fmt_val_lbl(dname, base_lv);
                    for pi in 0..n_pred {
                        for ai in 0..n_at {
                            for mc in &margin_combos {
                                for oc in &over_combos {
                                    let mut mc0 = mc.clone();
                                    mc0.retain(|x| x.0 != dcol);
                                    mc0.push((dcol, dname.clone(), base_lv));
                                    let idx0 = raw_cells.len();
                                    raw_cells.push(build_raw_cell(pi, ai, &mc0, oc, None)?);
                                    for &lv in dlvs.iter().skip(1) {
                                        let mut mc1 = mc.clone();
                                        mc1.retain(|x| x.0 != dcol);
                                        mc1.push((dcol, dname.clone(), lv));
                                        let idx1 = raw_cells.len();
                                        raw_cells.push(build_raw_cell(pi, ai, &mc1, oc, None)?);
                                        assemblies.push(CellAssembly::Diff { idx0, idx1 });
                                        let tl = fmt_val_lbl(dname, lv);
                                        let mut lbl_parts = vec![format!("({tl} vs {base_lbl})")];
                                        let mut cn_parts = vec![format!("r{}vs{}.{dname}", fmt_lv(lv), fmt_lv(base_lv))];
                                        if n_pred > 1 {
                                            lbl_parts.push(format!("p{}", pi + 1));
                                            cn_parts.push(format!("{}._predict", pi + 1));
                                        }
                                        if n_at > 1 {
                                            lbl_parts.push(format!("{}", ai + 1));
                                            cn_parts.push(format!("{}._at", ai + 1));
                                        }
                                        if !mc.is_empty() {
                                            lbl_parts.push(fmt_mc_lbl(mc));
                                            cn_parts.push(fmt_mc_cn(mc));
                                        }
                                        if !oc.is_empty() {
                                            lbl_parts.push(fmt_over_lbl(oc));
                                            cn_parts.push(fmt_over_cn(oc));
                                        }
                                        labels.push(lbl_parts.join(" "));
                                        col_names.push(cn_parts.join("#"));
                                        col_eqs.push(dname.clone());
                                    }
                                }
                            }
                        }
                    }
                } else {
                    for pi in 0..n_pred {
                        for ai in 0..n_at {
                            for mc in &margin_combos {
                                for oc in &over_combos {
                                    let idx = raw_cells.len();
                                    raw_cells.push(build_raw_cell(pi, ai, mc, oc, Some(dcol))?);
                                    assemblies.push(CellAssembly::Direct { idx });
                                    let mut lbl_parts = Vec::new();
                                    let mut cn_parts = Vec::new();
                                    if n_pred > 1 {
                                        lbl_parts.push(format!("p{}", pi + 1));
                                        cn_parts.push(format!("{}._predict", pi + 1));
                                    }
                                    if n_at > 1 {
                                        lbl_parts.push(format!("{}", ai + 1));
                                        cn_parts.push(format!("{}._at", ai + 1));
                                    }
                                    if !mc.is_empty() {
                                        lbl_parts.push(fmt_mc_lbl(mc));
                                        cn_parts.push(fmt_mc_cn(mc));
                                    }
                                    if !oc.is_empty() {
                                        lbl_parts.push(fmt_over_lbl(oc));
                                        cn_parts.push(fmt_over_cn(oc));
                                    }
                                    if lbl_parts.is_empty() {
                                        labels.push(dname.clone());
                                        col_names.push(dname.clone());
                                        col_eqs.push(String::new());
                                    } else {
                                        labels.push(format!("{dname} {}", lbl_parts.join(" ")));
                                        col_names.push(cn_parts.join("#"));
                                        col_eqs.push(dname.clone());
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else {
            for pi in 0..n_pred {
                for ai in 0..n_at {
                    for mc in &margin_combos {
                        for oc in &over_combos {
                            let idx = raw_cells.len();
                            raw_cells.push(build_raw_cell(pi, ai, mc, oc, None)?);
                            assemblies.push(CellAssembly::Direct { idx });
                            let mut lbl_parts = Vec::new();
                            let mut cn_parts = Vec::new();
                            if n_pred > 1 {
                                lbl_parts.push(format!("p{}", pi + 1));
                                cn_parts.push(format!("{}._predict", pi + 1));
                            }
                            if n_at > 1 {
                                lbl_parts.push(format!("{}", ai + 1));
                                cn_parts.push(format!("{}._at", ai + 1));
                            }
                            if !mc.is_empty() {
                                lbl_parts.push(fmt_mc_lbl(mc));
                                cn_parts.push(fmt_mc_cn(mc));
                            }
                            if !oc.is_empty() {
                                lbl_parts.push(fmt_over_lbl(oc));
                                cn_parts.push(fmt_over_cn(oc));
                            }
                            if lbl_parts.is_empty() {
                                labels.push("_cons".to_string());
                                col_names.push("_cons".to_string());
                            } else {
                                labels.push(lbl_parts.join(" "));
                                col_names.push(cn_parts.join("#"));
                            }
                            col_eqs.push(String::new());
                        }
                    }
                }
            }
        }

        // Single batched parallel evaluation across all raw cells
        let eval_cells: Vec<ErmEvalCell<'_>> = raw_cells
            .iter()
            .map(|c| ErmEvalCell {
                spec: &pred_specs[c.pred_i],
                rows: &c.rows_out,
                ov_maps: &c.ov_maps,
                base_maps: &c.base_maps,
                weights: c.weights.as_deref(),
                dydx_col: c.dydx_col,
            })
            .collect();
        let raw_eval = eval_cells_means_and_grads(&model, ds, &eval_cells);
        let raw_items: Vec<ErmMarginItem> = raw_cells
            .iter()
            .zip(raw_eval)
            .map(|(c, (m0, g0, ps))| {
                if c.omitted {
                    return (0.0, vec![0.0; model.theta.len()], vec![f64::NAN; model.sample_rows.len()], c.full_mask.clone());
                }
                let mut full_preds = vec![f64::NAN; model.sample_rows.len()];
                for (k, &r) in c.rows_out.iter().enumerate() {
                    if let Some(&si) = sample_row_to_sidx.get(&r) {
                        full_preds[si] = ps[k];
                    }
                }
                (m0, g0, full_preds, c.full_mask.clone())
            })
            .collect();

        let mut items: Vec<ErmMarginItem> = Vec::with_capacity(assemblies.len());
        let mut omitted: Vec<bool> = Vec::with_capacity(assemblies.len());
        for a in assemblies {
            match a {
                CellAssembly::Direct { idx } => {
                    omitted.push(raw_cells[idx].omitted);
                    items.push(raw_items[idx].clone());
                }
                CellAssembly::Diff { idx0, idx1 } => {
                    let om = raw_cells[idx0].omitted || raw_cells[idx1].omitted;
                    omitted.push(om);
                    if om {
                        items.push((0.0, vec![0.0; model.theta.len()], vec![f64::NAN; model.sample_rows.len()], raw_items[idx1].3.clone()));
                    } else {
                        let a0 = &raw_items[idx0];
                        let a1 = &raw_items[idx1];
                        let dm = a1.0 - a0.0;
                        let dg: Vec<f64> = a0.1.iter().zip(a1.1.iter()).map(|(x, y)| y - x).collect();
                        let dp: Vec<f64> = a0
                            .2
                            .iter()
                            .zip(a1.2.iter())
                            .map(|(x, y)| if x.is_finite() && y.is_finite() { y - x } else { f64::NAN })
                            .collect();
                        items.push((dm, dg, dp, a1.3.clone()));
                    }
                }
            }
        }

        let v_mat = model.compute_margins_vce(&items, is_uncond);
        let m = items.len();
        let b_vec: Vec<f64> = items.iter().map(|it| it.0).collect();
        let z_crit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);

        let mut rb = StataMatrix::new(1, m, b_vec.clone());
        rb.row_names = vec!["y1".to_string()];
        rb.col_names = col_names.clone();
        rb.col_eqs = col_eqs.clone();

        let mut rv = StataMatrix::new(m, m, v_mat.iter().flatten().copied().collect());
        rv.row_names = col_names.clone();
        rv.col_names = col_names.clone();
        rv.row_eqs = col_eqs.clone();
        rv.col_eqs = col_eqs.clone();

        let mut rt_data = vec![0.0; 9 * m];
        for j in 0..m {
            let bv = b_vec[j];
            let se = v_mat[j][j].max(0.0).sqrt();
            let zv = if se > 0.0 && !omitted[j] { bv / se } else { f64::NAN };
            let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
            rt_data[j] = bv;
            rt_data[m + j] = se;
            rt_data[2 * m + j] = zv;
            rt_data[3 * m + j] = pv;
            rt_data[4 * m + j] = bv - z_crit * se;
            rt_data[5 * m + j] = bv + z_crit * se;
            rt_data[6 * m + j] = f64::NAN;
            rt_data[7 * m + j] = z_crit;
            rt_data[8 * m + j] = 0.0;
        }
        let mut r_tbl = StataMatrix::new(9, m, rt_data);
        r_tbl.row_names = vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
            .into_iter()
            .map(String::from)
            .collect();
        r_tbl.col_names = col_names.clone();
        r_tbl.col_eqs = col_eqs;

        // Populate r() results (also consumed by `marginsplot`!)
        let expr_label = if !dydx_vars.is_empty() {
            "Average marginal effect, dy/dx"
        } else if model.cmd.is_probit() || model.cmd.is_oprobit() {
            "Average structural function probability, predict()"
        } else if matches!(pred_specs[0].stat, ErmPredStat::Xb) {
            "Linear prediction, predict(xb)"
        } else {
            "Average structural function mean, predict()"
        };
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("predict_label".to_string(), Cell::String(expr_label.to_string()));
        self.r_results.insert("N".to_string(), Cell::Number(n_obs_disp as f64));
        if subpop_str.is_some() {
            self.r_results.insert("N_sub".to_string(), Cell::Number(n_sub_disp as f64));
        }
        let se_hdr = if is_uncond { "Unconditional" } else { "Delta-method" };
        self.r_results.insert("vce".to_string(), Cell::String(if is_uncond { "unconditional" } else { "delta" }.to_string()));
        self.r_results.insert("vcetype".to_string(), Cell::String(se_hdr.to_string()));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("over".to_string(), Cell::String(over_vars.iter().map(|x| x.1.as_str()).collect::<Vec<_>>().join(" ")));
        self.r_results.insert("margins".to_string(), Cell::String(mlist_str.trim().to_string()));
        self.r_matrices.insert("b".to_string(), rb);
        self.r_matrices.insert("V".to_string(), rv);
        self.r_matrices.insert("table".to_string(), r_tbl);

        if !quiet {
            let hdr_title = if has_contrast {
                if model.cmd.is_probit() || model.cmd.is_oprobit() {
                    if contrast_at_r {
                        "Contrasts of adjusted predictions"
                    } else {
                        "Contrasts of predictive margins"
                    }
                } else {
                    "Contrasts of predictive margins"
                }
            } else {
                "Predictive margins"
            };
            println!("{hdr_title:<48} Number of obs   = {:>9}", fmt_int_comma(n_obs_disp));
            if subpop_str.is_some() {
                println!("{:>48} Subpop. no. obs = {:>9}", "", fmt_int_comma(n_sub_disp));
            }
            if !is_uncond {
                let mvce = match model.vce_name.as_str() {
                    "robust" => "Robust",
                    "cluster" => "Cluster",
                    "opg" => "OPG",
                    _ => "OIM",
                };
                println!("Model VCE: {mvce}");
            }
            println!("Expression: {expr_label}");
            if !over_vars.is_empty() {
                println!("Over:       {}", over_vars.iter().map(|x| x.1.as_str()).collect::<Vec<_>>().join(" "));
            }
            if contrast_pred_r && !contrast_nowald {
                // Compute overall Wald chi2 across contrast rows
                let non_om: Vec<usize> = (0..m).filter(|&j| !omitted[j]).collect();
                let df = non_om.len();
                let chi2 = if df > 0 {
                    let bs: Vec<f64> = non_om.iter().map(|&j| b_vec[j]).collect();
                    let vs: Vec<Vec<f64>> = non_om
                        .iter()
                        .map(|&i| non_om.iter().map(|&j| v_mat[i][j]).collect())
                        .collect();
                    crate::regression::solve_linear_system(&vs, &bs)
                        .map(|s| (0..df).map(|i| bs[i] * s[i]).sum::<f64>().max(0.0))
                        .unwrap_or(0.0)
                } else {
                    0.0
                };
                let p_w = if df > 0 { chi2_sf(chi2, df as f64) } else { f64::NAN };
                println!("{}", "-".repeat(45));
                println!("{:>13} | {:>4} {:>11} {:>10}", "", "df", "chi2", "P>chi2");
                println!("{}+{}", "-".repeat(14), "-".repeat(31));
                println!("{:>13} | {:>4} {:>11.2} {:>10.4}", "_predict", df, chi2, p_w);
                println!("{}", "-".repeat(45));
            }
            println!("{}", "-".repeat(78));
            let lvl_str = fmt_lv(level);
            let est_hdr = if has_contrast { "Contrast" } else { "Margin" };
            let show_z_p = !has_contrast || contrast_effects;
            if show_z_p {
                println!("{:>13} | {:>11} {:>10} {:>7} {:>7}    [{lvl_str}% conf. interval]", "", "", se_hdr, "", "");
                println!("{:>13} | {:>11} {:>10} {:>7} {:>7}", "", est_hdr, "std. err.", "z", "P>|z|");
            } else {
                println!("{:>13} | {:>11} {:>10}    [{lvl_str}% conf. interval]", "", "", se_hdr);
                println!("{:>13} | {:>11} {:>10}", "", est_hdr, "std. err.");
            }
            println!("{}+{}", "-".repeat(14), "-".repeat(63));
            let mut last_contrast_pref = String::new();
            for j in 0..m {
                let bv = b_vec[j];
                let se = v_mat[j][j].max(0.0).sqrt();
                let raw_lbl = &labels[j];
                let lbl = if has_contrast && !over_vars.is_empty() && raw_lbl.len() > 13 {
                    if let Some(pos) = raw_lbl.find(") ") {
                        let pref = &raw_lbl[..=pos];
                        let suf = raw_lbl[pos + 2..].trim();
                        if pref != last_contrast_pref {
                            println!("{pref:>13} |");
                            last_contrast_pref = pref.to_string();
                        }
                        suf
                    } else {
                        raw_lbl.as_str()
                    }
                } else {
                    raw_lbl.as_str()
                };
                if omitted[j] {
                    println!("{lbl:>13} | {:>11}   (omitted)", 0);
                } else {
                    let ll = bv - z_crit * se;
                    let ul = bv + z_crit * se;
                    if show_z_p {
                        let zv = if se > 0.0 { bv / se } else { f64::NAN };
                        let pv = if zv.is_finite() { 2.0 * (1.0 - normal_cdf(zv.abs())) } else { f64::NAN };
                        println!(
                            "{lbl:>13} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>10} {:>10}",
                            fmt_coef(bv),
                            fmt_coef(se),
                            zv,
                            pv,
                            fmt_coef(ll),
                            fmt_coef(ul)
                        );
                    } else {
                        println!(
                            "{lbl:>13} | {:>11} {:>10}   {:>10} {:>10}",
                            fmt_coef(bv),
                            fmt_coef(se),
                            fmt_coef(ll),
                            fmt_coef(ul)
                        );
                    }
                }
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }
}

/// Split `var1=val1 var2=(expr2) var3=other` respecting parentheses and quotes.
fn split_valspecs(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    let mut in_q = false;
    for ch in s.chars() {
        match ch {
            '"' => {
                in_q = !in_q;
                cur.push(ch);
            }
            '(' if !in_q => {
                depth += 1;
                cur.push(ch);
            }
            ')' if !in_q => {
                depth = depth.saturating_sub(1);
                cur.push(ch);
            }
            ' ' | '\t' if !in_q && depth == 0 => {
                if !cur.trim().is_empty() {
                    out.push(cur.trim().to_string());
                    cur.clear();
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.trim().is_empty() {
        out.push(cur.trim().to_string());
    }
    out
}

/// Strip one or more balanced outer pairs of parentheses (leaving `(a)*(b)` intact).
fn strip_outer_parens(mut s: &str) -> &str {
    loop {
        let t = s.trim();
        if !(t.starts_with('(') && t.ends_with(')')) {
            return t;
        }
        let mut depth = 0usize;
        let mut balanced_outer = true;
        for (i, ch) in t.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => {
                    depth = depth.saturating_sub(1);
                    if depth == 0 && i + ch.len_utf8() < t.len() {
                        balanced_outer = false;
                        break;
                    }
                }
                _ => {}
            }
        }
        if balanced_outer && depth == 0 {
            s = &t[1..t.len() - 1];
        } else {
            return t;
        }
    }
}

/// Split a linear combination string into `(sign, term)` pairs respecting brackets, parens, quotes, and scientific notation.
fn split_signed_terms(s: &str) -> Vec<(f64, String)> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut sign = 1.0;
    let mut b_depth = 0usize;
    let mut p_depth = 0usize;
    let mut in_q = false;
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let ch = bytes[i] as char;
        match ch {
            '"' => {
                in_q = !in_q;
                cur.push(ch);
            }
            '[' if !in_q => {
                b_depth += 1;
                cur.push(ch);
            }
            ']' if !in_q => {
                b_depth = b_depth.saturating_sub(1);
                cur.push(ch);
            }
            '(' if !in_q => {
                p_depth += 1;
                cur.push(ch);
            }
            ')' if !in_q => {
                p_depth = p_depth.saturating_sub(1);
                cur.push(ch);
            }
            '+' | '-' if !in_q && b_depth == 0 && p_depth == 0 => {
                let te = cur.trim_end();
                let is_sci = (te.ends_with('e') || te.ends_with('E'))
                    && te.len() >= 2
                    && te[..te.len() - 1]
                        .rsplit_once('*')
                        .map(|(_, rhs)| rhs)
                        .unwrap_or(&te[..te.len() - 1])
                        .trim()
                        .parse::<f64>()
                        .is_ok();
                if is_sci {
                    cur.push(ch);
                } else {
                    if !cur.trim().is_empty() {
                        out.push((sign, cur.trim().to_string()));
                        cur.clear();
                    }
                    sign = if ch == '-' { -1.0 } else { 1.0 };
                }
            }
            _ => cur.push(ch),
        }
        i += 1;
    }
    if !cur.trim().is_empty() {
        out.push((sign, cur.trim().to_string()));
    }
    out
}

/// Parse a general linear ERM constraint (supports cross-equation, multi-term, scaled coeffs, and cutpoints).
fn parse_erm_constraint(
    def: &str,
    param_lookup: &[(String, String)],
) -> Result<ErmLinearConstraint, String> {
    let (lhs, rhs) = def
        .split_once('=')
        .ok_or_else(|| rc_err(198, format!("invalid constraint '{def}'")))?;
    if rhs.contains('=') {
        return Err(rc_err(198, format!("invalid constraint '{def}'")));
    }
    let mut distinct_eqs: Vec<&str> = Vec::new();
    for (en, _) in param_lookup {
        if !distinct_eqs.iter().any(|e| e.eq_ignore_ascii_case(en)) {
            distinct_eqs.push(en.as_str());
        }
    }
    let canon_factor = |s: &str| -> String {
        s.split('#')
            .map(|part| {
                if let Some((op, v)) = part.split_once('.') {
                    let ol = op.to_ascii_lowercase();
                    if let Some(num) = ol
                        .strip_suffix("bn")
                        .or_else(|| ol.strip_suffix('b'))
                        .or_else(|| ol.strip_suffix('o'))
                    {
                        if !num.is_empty() && num.parse::<f64>().is_ok() {
                            return format!("{num}.{}", v.to_ascii_lowercase());
                        }
                    }
                }
                part.to_ascii_lowercase()
            })
            .collect::<Vec<_>>()
            .join("#")
    };
    let sorted_interaction_parts = |s: &str| -> Vec<String> {
        let mut parts: Vec<String> = canon_factor(s)
            .split('#')
            .map(|part| part.strip_prefix("c.").unwrap_or(part).to_string())
            .collect();
        parts.sort();
        parts
    };
    let lookup_param = |eq_opt: Option<&str>, vn: &str| -> Result<usize, String> {
        let resolved_eq = if let Some(e) = eq_opt {
            if let Some(num_s) = e.strip_prefix('#') {
                let k: usize = num_s
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid equation index '[{e}]' in '{def}'")))?;
                if k == 0 || k > distinct_eqs.len() {
                    return Err(rc_err(198, format!("equation index '[{e}]' out of range in '{def}'")));
                }
                Some(distinct_eqs[k - 1])
            } else {
                Some(e)
            }
        } else {
            None
        };
        let eq_matches = |en: &str, want: Option<&str>| -> bool {
            want.is_none_or(|w| en.eq_ignore_ascii_case(w))
        };
        let vn_canon = canon_factor(vn);
        // 1. Exact or canonical factor match
        if let Some(idx) = param_lookup.iter().position(|(en, cn)| {
            eq_matches(en, resolved_eq)
                && (cn.eq_ignore_ascii_case(vn) || canon_factor(cn) == vn_canon)
        }) {
            return Ok(idx);
        }
        // 2. Order-independent `#` interaction match (ignoring optional `c.` prefix)
        if vn.contains('#') {
            let want_parts = sorted_interaction_parts(vn);
            let target_eq = resolved_eq.or_else(|| distinct_eqs.first().copied());
            if let Some(idx) = param_lookup.iter().position(|(en, cn)| {
                eq_matches(en, target_eq)
                    && cn.contains('#')
                    && sorted_interaction_parts(cn) == want_parts
            }) {
                return Ok(idx);
            }
        }
        // 3. Unambiguous variable abbreviation within the target equation
        if !vn.contains('.') && !vn.contains('#') {
            let target_eq = resolved_eq.or_else(|| distinct_eqs.first().copied());
            let vl = vn.to_ascii_lowercase();
            let hits: Vec<usize> = param_lookup
                .iter()
                .enumerate()
                .filter_map(|(i, (en, cn))| {
                    if eq_matches(en, target_eq) && cn.to_ascii_lowercase().starts_with(&vl) {
                        Some(i)
                    } else {
                        None
                    }
                })
                .collect();
            if hits.len() == 1 {
                return Ok(hits[0]);
            }
        }
        Err(rc_err(198, format!("constraint term '{vn}' not found or not supported in ERM")))
    };

    let mut coeff_map: HashMap<usize, f64> = HashMap::new();
    let mut const_rhs = 0.0;
    let sides = [(1.0, lhs), (-1.0, rhs)];
    for (side_sgn, side_str) in sides {
        for (term_sgn, raw_t) in split_signed_terms(side_str) {
            let sgn = side_sgn * term_sgn;
            let t = raw_t.trim();
            if t.is_empty() {
                continue;
            }
            if let Ok(c) = t.parse::<f64>() {
                const_rhs -= sgn * c;
                continue;
            }
            // Optional leading numeric multiplier `coeff * ref`
            let (coef, pref) = if let Some((a, b)) = t.split_once('*') {
                if let Ok(c) = a.trim().parse::<f64>() {
                    (sgn * c, b.trim())
                } else {
                    return Err(rc_err(198, format!("invalid constraint term '{raw_t}' in '{def}'")));
                }
            } else {
                (sgn, t)
            };
            let (eq_opt, vn) = if let Some(rest_l) = pref.strip_prefix('[') {
                let (eq_s, v_s) = rest_l
                    .split_once(']')
                    .ok_or_else(|| rc_err(198, format!("invalid constraint term '{raw_t}' in '{def}'")))?;
                (Some(eq_s.trim()), v_s.trim())
            } else if let Some((eq_s, v_s)) = pref.split_once(':') {
                (Some(eq_s.trim()), v_s.trim())
            } else {
                (None, pref)
            };
            let idx = lookup_param(eq_opt, vn)?;
            *coeff_map.entry(idx).or_insert(0.0) += coef;
        }
    }
    let mut coeffs: Vec<(usize, f64)> = coeff_map
        .into_iter()
        .filter(|&(_, v)| v.abs() > 0.0)
        .collect();
    coeffs.sort_by_key(|&(i, _)| i);
    if coeffs.is_empty() {
        return Err(rc_err(198, format!("invalid constraint '{def}'")));
    }
    Ok(ErmLinearConstraint { coeffs, rhs: const_rhs })
}

struct ErmEvalCell<'a> {
    spec: &'a ErmPredictSpec,
    rows: &'a [usize],
    ov_maps: &'a [HashMap<usize, f64>],
    base_maps: &'a [HashMap<usize, f64>],
    weights: Option<&'a [f64]>,
    dydx_col: Option<usize>,
}

/// Evaluate mean, per-row predictions, and central-difference parameter gradients for all
/// cells inside one batched `2 * p_dim` pass over `theta`, parallelized across parameters.
fn eval_cells_means_and_grads(
    model: &ErmFittedModel,
    ds: &Dataset,
    cells: &[ErmEvalCell<'_>],
) -> Vec<(f64, Vec<f64>, Vec<f64>)> {
    let p_dim = model.theta.len();
    let eval_cell_at = |c: &ErmEvalCell<'_>, th: &[f64], want_preds: bool| -> (f64, Vec<f64>) {
        if c.rows.is_empty() {
            return (0.0, Vec::new());
        }
        let mut sum = 0.0;
        let mut wsum = 0.0;
        let mut ps = if want_preds {
            Vec::with_capacity(c.rows.len())
        } else {
            Vec::new()
        };
        for (k, &r) in c.rows.iter().enumerate() {
            let w = c.weights.map(|ws| ws[k]).unwrap_or(1.0);
            let mut sp = c.spec.clone();
            sp.target_overrides = c.ov_maps[k].clone();
            sp.base_overrides = c.base_maps[k].clone();
            let val_opt = if let Some(dc) = c.dydx_col {
                let x0_opt = sp
                    .target_overrides
                    .get(&dc)
                    .copied()
                    .or_else(|| ds.rows.get(r)?.get(dc)?.as_number());
                x0_opt.and_then(|x0| {
                    let hx = 1e-5 * x0.abs().max(1.0);
                    sp.target_overrides.insert(dc, x0 + hx);
                    let fp = model.eval_pred_for_row(ds, r, &sp, th)?;
                    sp.target_overrides.insert(dc, x0 - hx);
                    let fm = model.eval_pred_for_row(ds, r, &sp, th)?;
                    if fp.is_finite() && fm.is_finite() {
                        Some((fp - fm) / (2.0 * hx))
                    } else {
                        None
                    }
                })
            } else {
                model.eval_pred_for_row(ds, r, &sp, th)
            };
            if let Some(v) = val_opt.filter(|v| v.is_finite()) {
                sum += w * v;
                wsum += w;
                if want_preds {
                    ps.push(v);
                }
            } else if want_preds {
                ps.push(f64::NAN);
            }
        }
        (if wsum > 0.0 { sum / wsum } else { f64::NAN }, ps)
    };

    let n_cells = cells.len();
    let mut base_means = Vec::with_capacity(n_cells);
    let mut base_preds = Vec::with_capacity(n_cells);
    let mut total_evals = 0usize;
    for c in cells {
        total_evals += c.rows.len();
        let (m0, p0) = eval_cell_at(c, &model.theta, true);
        base_means.push(m0);
        base_preds.push(p0);
    }
    let mut grads = vec![vec![0.0; p_dim]; n_cells];
    let use_par = p_dim >= 4 && total_evals >= 200;
    let n_threads = if use_par {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
            .min(p_dim)
            .min(8)
    } else {
        1
    };

    if n_threads <= 1 {
        let mut tmp = model.theta.clone();
        for j in 0..p_dim {
            let h = 1e-6 * model.theta[j].abs().max(1.0);
            let orig = tmp[j];
            tmp[j] = orig + h;
            let mp: Vec<f64> = cells.iter().map(|c| eval_cell_at(c, &tmp, false).0).collect();
            tmp[j] = orig - h;
            let mm: Vec<f64> = cells.iter().map(|c| eval_cell_at(c, &tmp, false).0).collect();
            tmp[j] = orig;
            for ci in 0..n_cells {
                grads[ci][j] = (mp[ci] - mm[ci]) / (2.0 * h);
            }
        }
    } else {
        let chunk_sz = p_dim.div_ceil(n_threads);
        let cols: Vec<(usize, Vec<Vec<f64>>)> = std::thread::scope(|s| {
            let mut handles = Vec::new();
            for chunk_idx in 0..n_threads {
                let start = chunk_idx * chunk_sz;
                let end = (start + chunk_sz).min(p_dim);
                if start >= end {
                    break;
                }
                handles.push(s.spawn(move || {
                    let mut tmp = model.theta.clone();
                    let mut out_chunk = Vec::with_capacity(end - start);
                    for j in start..end {
                        let h = 1e-6 * model.theta[j].abs().max(1.0);
                        let orig = tmp[j];
                        tmp[j] = orig + h;
                        let mp: Vec<f64> = cells.iter().map(|c| eval_cell_at(c, &tmp, false).0).collect();
                        tmp[j] = orig - h;
                        let mm: Vec<f64> = cells.iter().map(|c| eval_cell_at(c, &tmp, false).0).collect();
                        tmp[j] = orig;
                        let gcol: Vec<f64> = (0..n_cells).map(|ci| (mp[ci] - mm[ci]) / (2.0 * h)).collect();
                        out_chunk.push(gcol);
                    }
                    (start, out_chunk)
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for (start, chunk) in cols {
            for (offset, gcol) in chunk.into_iter().enumerate() {
                for ci in 0..n_cells {
                    grads[ci][start + offset] = gcol[ci];
                }
            }
        }
    }

    base_means
        .into_iter()
        .zip(grads)
        .zip(base_preds)
        .map(|((m0, g0), p0)| (m0, g0, p0))
        .collect()
}
