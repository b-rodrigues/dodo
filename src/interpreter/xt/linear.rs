#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for linear `[XT]` panel estimators and postestimation:
//! - `xtreg` (`be`, `fe`, `re`, `mle`, `pa`, `cre`)
//! - `xttest0`
//! - `estat mundlak`
//! - `xtregar` (`fe`, `re`)
//! - `xtgls`
//! - `xtpcse`
//! - `xtrc`
//! - `xtivreg` (`fe`, `be`, `re`, `fd`)
//! - `xthtaylor` (Hausman–Taylor & Amemiya–MaCurdy)
//! - `xtfrontier` (`ti`, `tvd`, `cost`, `constraints()`)
//! - `exec_xt_predict` and `check_xt_margins_predict`

use std::collections::{BTreeMap, HashMap};

use super::*;
use crate::output::println;
use crate::regression::{
    chi2_sf, expand_rhs_design_with_cons, f_sf, normal_inv_cdf, DesignTerm, FittedRegression,
    ModelKind, VceMode,
};
use crate::xt::linear::{
    compute_xttest0, diag_sqrt, fit_xtgls_engine, fit_xtpcse_engine, fit_xtrc_engine,
    fit_xtreg_be_engine, fit_xtreg_cre_engine, fit_xtreg_fe_engine, fit_xtreg_mle_engine,
    fit_xtreg_re_engine, fit_xtregar_engine, group_indices, HacKernel, XtglsCorrMode,
    XtglsPanelsMode, XtregFeVce,
};
use crate::xt::linear_iv_sf::{
    fit_xtfrontier_engine, fit_xthtaylor_engine, fit_xtivreg_engine, xtfrontier_predict_ume,
    XtivregModel,
};
use crate::xt::{is_string_var, PanelKey};

/// Expand `a-b` varranges, `prefix*` wildcards, and grouped TS tokens like `l(0/2).(k ys)`.
fn expand_xt_varlist(ds: &Dataset, raw_tokens: &[String]) -> Result<Vec<String>, String> {
    let ts_expanded = crate::interpreter::parser::expand_grouped_ts_tokens(raw_tokens)?;
    let mut out = Vec::new();
    for tok in ts_expanded {
        if tok.contains('*') && !tok.contains('#') && !tok.contains('.') {
            let prefix = tok.trim_end_matches('*');
            for v in &ds.variables {
                if v.name.starts_with(prefix) {
                    out.push(v.name.clone());
                }
            }
        } else if let Some((a, b)) = tok.split_once('-') {
            if !a.is_empty()
                && !b.is_empty()
                && !tok.contains('#')
                && !tok.contains('.')
                && ds.variable_index(a).is_some()
                && ds.variable_index(b).is_some()
            {
                let i1 = ds.variable_index(a).unwrap();
                let i2 = ds.variable_index(b).unwrap();
                let (lo, hi) = if i1 <= i2 { (i1, i2) } else { (i2, i1) };
                for v in &ds.variables[lo..=hi] {
                    out.push(v.name.clone());
                }
            } else {
                out.push(tok);
            }
        } else if !tok.contains('#') && !tok.contains('.') && !tok.contains('*') {
            if let Ok(col) = ds.column_index(&tok) {
                out.push(ds.variables[col].name.clone());
            } else {
                out.push(tok);
            }
        } else {
            out.push(tok);
        }
    }
    Ok(out)
}

/// Parse a single or compound Stata TS prefix (`L`, `L2`, `D`, `D2`, `LD`, `L2D`, `F`, `S12`)
/// into ordered `(op, order)` pairs plus canonical display prefix.
fn parse_compound_ts_prefix(prefix: &str) -> Option<(Vec<(char, usize)>, String)> {
    if prefix.is_empty() {
        return None;
    }
    let bytes = prefix.as_bytes();
    let mut i = 0usize;
    let mut ops = Vec::new();
    let mut canon = String::new();
    while i < bytes.len() {
        let op = (bytes[i] as char).to_ascii_uppercase();
        if !matches!(op, 'L' | 'F' | 'D' | 'S') {
            return None;
        }
        i += 1;
        let d_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let order = if i == d_start {
            1usize
        } else {
            prefix[d_start..i].parse::<usize>().ok()?
        };
        ops.push((op, order));
        canon.push(op);
        if order != 1 {
            canon.push_str(&order.to_string());
        }
    }
    (!ops.is_empty()).then_some((ops, canon))
}

fn eval_compound_ts_col(
    ds: &Dataset,
    panel_var: Option<&str>,
    time_var: Option<&str>,
    base_col: usize,
    ops: &[(char, usize)],
) -> Result<Vec<Cell>, String> {
    let n = ds.row_count();
    if ops.len() == 1 && ops[0].1 > 0 {
        let mut out = Vec::with_capacity(n);
        for r in 0..n {
            out.push(crate::dataset::eval_ts_op(
                ds, r, panel_var, time_var, base_col, ops[0].0, ops[0].1,
            )?);
        }
        return Ok(out);
    }
    let mut poly: BTreeMap<isize, f64> = BTreeMap::new();
    poly.insert(0, 1.0);
    for &(op, order) in ops {
        match op {
            'L' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k + m, w)).collect();
            }
            'F' => {
                let m = order as isize;
                poly = poly.into_iter().map(|(k, w)| (k - m, w)).collect();
            }
            'D' => {
                for _ in 0..order {
                    let mut next = BTreeMap::new();
                    for (k, w) in poly {
                        *next.entry(k).or_insert(0.0) += w;
                        *next.entry(k + 1).or_insert(0.0) -= w;
                    }
                    poly = next;
                }
            }
            'S' => {
                if order == 0 {
                    return Ok(vec![Cell::Number(0.0); n]);
                }
                let m = order as isize;
                let mut next = BTreeMap::new();
                for (k, w) in poly {
                    *next.entry(k).or_insert(0.0) += w;
                    *next.entry(k + m).or_insert(0.0) -= w;
                }
                poly = next;
            }
            _ => return Err(rc_err(198, format!("invalid time-series operator '{op}'"))),
        }
    }
    let mut out = Vec::with_capacity(n);
    for r in 0..n {
        let mut acc = 0.0_f64;
        let mut missing = false;
        for (&shift, &weight) in &poly {
            if weight == 0.0 {
                continue;
            }
            let c = if shift > 0 {
                crate::dataset::eval_ts_op(ds, r, panel_var, time_var, base_col, 'L', shift as usize)?
            } else if shift < 0 {
                crate::dataset::eval_ts_op(
                    ds,
                    r,
                    panel_var,
                    time_var,
                    base_col,
                    'F',
                    (-shift) as usize,
                )?
            } else {
                ds.rows[r][base_col].clone()
            };
            if let Some(v) = c.as_number() {
                acc += weight * v;
            } else {
                missing = true;
                break;
            }
        }
        out.push(if !missing && acc.is_finite() {
            Cell::Number(acc)
        } else {
            Cell::Missing
        });
    }
    Ok(out)
}

fn remap_ts_design_term(term: &mut DesignTerm, col_map: &HashMap<usize, usize>) {
    match term {
        DesignTerm::Continuous(c) => {
            if let Some(&orig) = col_map.get(c) {
                *c = orig;
            }
        }
        DesignTerm::Indicator { col, .. } => {
            if let Some(&orig) = col_map.get(col) {
                *col = orig;
            }
        }
        DesignTerm::Product(parts) => {
            for p in parts {
                remap_ts_design_term(p, col_map);
            }
        }
    }
}

fn materialize_ts_part(
    wds: &mut Dataset,
    panel_var: &str,
    time_var: Option<&str>,
    part: &str,
    cache: &mut HashMap<String, String>,
    ts_name_map: &mut HashMap<String, String>,
    tmp_to_base_col: &mut HashMap<usize, usize>,
) -> Result<String, String> {
    let (c_pfx, body) = if let Some(r) = part.strip_prefix("c.") {
        ("c.", r)
    } else if let Some(r) = part.strip_prefix("C.") {
        ("C.", r)
    } else {
        ("", part)
    };
    if let Some((ts_pfx, base_raw)) = body.split_once('.') {
        if let Some((ops, canon_pfx)) = parse_compound_ts_prefix(ts_pfx) {
            let bcol = wds.column_index(base_raw)?;
            let base_canon = wds.variables[bcol].name.clone();
            let disp = format!("{canon_pfx}.{base_canon}");
            let tmp = if let Some(existing) = cache.get(&disp) {
                existing.clone()
            } else {
                let vals = eval_compound_ts_col(&wds, Some(panel_var), time_var, bcol, &ops)?;
                let tname = format!("__xtts_{}", cache.len());
                let tidx = wds.variables.len();
                wds.add_variable(tname.clone(), VariableType::Double, vals)?;
                tmp_to_base_col.insert(tidx, bcol);
                ts_name_map.insert(tname.clone(), disp.clone());
                cache.insert(disp, tname.clone());
                tname
            };
            return Ok(format!("{c_pfx}{tmp}"));
        }
    }
    Ok(part.to_string())
}

/// Evaluate a list of design terms on `rows` of `ds` with optional panel-key / time-val extraction.
/// Uses Stata's exact listwise deletion across `depvar`, `panelvar`, optional `timevar`, optional `clustervar`,
/// and all RHS design terms.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn extract_xt_design(
    ds: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    panel_var: &str,
    time_var: Option<&str>,
    cluster_var: Option<&str>,
    mask: &[bool],
    require_time: bool,
) -> Result<
    (
        usize,
        String,
        Vec<String>,
        Vec<DesignTerm>,
        Vec<usize>,
        Vec<bool>,
        Vec<f64>,
        Vec<Vec<f64>>,
        Vec<PanelKey>,
        Vec<f64>,
        Vec<PanelKey>,
    ),
    String,
> {
    let expanded_rhs = expand_xt_varlist(ds, rhs_tokens)?;
    let token_needs_ts = |tok: &str| -> bool {
        tok.split('#').any(|part| {
            let clean = part
                .strip_prefix("c.")
                .or_else(|| part.strip_prefix("C."))
                .unwrap_or(part);
            clean
                .split_once('.')
                .is_some_and(|(pfx, _)| parse_compound_ts_prefix(pfx).is_some())
        })
    };
    let has_any_ts = token_needs_ts(depvar) || expanded_rhs.iter().any(|t| token_needs_ts(t));

    let mut owned_ds: Option<Dataset> = None;
    let mut ts_name_map: HashMap<String, String> = HashMap::new();
    let mut tmp_to_base_col: HashMap<usize, usize> = HashMap::new();
    let mut depvar_eff = depvar.to_string();
    let mut rhs_eff = expanded_rhs.clone();

    if has_any_ts {
        if time_var.is_none() {
            return Err(rc_err(459, "time variable not set; use xtset"));
        }
        let mut wds = ds.clone();
        let mut cache: HashMap<String, String> = HashMap::new();
        let mat_tok = |wds: &mut Dataset,
                       cache: &mut HashMap<String, String>,
                       ts_name_map: &mut HashMap<String, String>,
                       tmp_to_base_col: &mut HashMap<usize, usize>,
                       tok: &str|
         -> Result<String, String> {
            if tok.contains('#') {
                let parts: Vec<String> = tok
                    .split('#')
                    .map(|p| {
                        materialize_ts_part(
                            wds,
                            panel_var,
                            time_var,
                            p,
                            cache,
                            ts_name_map,
                            tmp_to_base_col,
                        )
                    })
                    .collect::<Result<_, _>>()?;
                Ok(parts.join("#"))
            } else {
                materialize_ts_part(
                    wds,
                    panel_var,
                    time_var,
                    tok,
                    cache,
                    ts_name_map,
                    tmp_to_base_col,
                )
            }
        };
        depvar_eff = mat_tok(
            &mut wds,
            &mut cache,
            &mut ts_name_map,
            &mut tmp_to_base_col,
            depvar,
        )?;
        rhs_eff = expanded_rhs
            .iter()
            .map(|t| {
                mat_tok(
                    &mut wds,
                    &mut cache,
                    &mut ts_name_map,
                    &mut tmp_to_base_col,
                    t,
                )
            })
            .collect::<Result<_, _>>()?;
        owned_ds = Some(wds);
    }

    let work_ds = owned_ds.as_ref().unwrap_or(ds);
    let dep_work_col = work_ds.column_index(&depvar_eff)?;
    let dep_col = tmp_to_base_col
        .get(&dep_work_col)
        .copied()
        .unwrap_or(dep_work_col);
    let dep_name = ts_name_map
        .get(&work_ds.variables[dep_work_col].name)
        .cloned()
        .unwrap_or_else(|| work_ds.variables[dep_work_col].name.clone());
    let p_col = work_ds.column_index(panel_var)?;
    let t_col = match time_var {
        Some(tv) => work_ds.variable_index(tv),
        None => None,
    };
    if require_time && t_col.is_none() {
        return Err(rc_err(459, "must specify panelvar and timevar; use xtset"));
    }
    let c_col = match cluster_var {
        Some(cv) => Some(work_ds.column_index(cv)?),
        None => None,
    };
    let sel_rows: Vec<usize> = mask
        .iter()
        .enumerate()
        .filter_map(|(i, &s)| if s { Some(i) } else { None })
        .collect();
    let (raw_term_names, raw_terms) =
        expand_rhs_design_with_cons(work_ds, &rhs_eff, &sel_rows, true)?;
    let k = raw_terms.len();

    let mut sample_mask = vec![false; work_ds.row_count()];
    let mut est_rows = Vec::new();
    let mut y = Vec::new();
    let mut x = Vec::new();
    let mut pkeys = Vec::new();
    let mut tvals = Vec::new();
    let mut ckeys = Vec::new();

    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cells = &work_ds.rows[r];
        let Some(yv) = cells[dep_work_col].as_number() else {
            continue;
        };
        let Some(pk) = PanelKey::from_cell(&cells[p_col]) else {
            continue;
        };
        let tv = if let Some(tc) = t_col {
            match cells[tc].as_number() {
                Some(v) => v,
                None if require_time => continue,
                None => f64::NAN,
            }
        } else {
            f64::NAN
        };
        let ck = if let Some(cc) = c_col {
            let Some(k) = PanelKey::from_cell(&cells[cc]) else {
                continue;
            };
            k
        } else {
            pk.clone()
        };
        let mut xrow = Vec::with_capacity(k);
        let mut ok = true;
        for term in &raw_terms {
            if let Some(xv) = term.eval(cells) {
                xrow.push(xv);
            } else {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        sample_mask[r] = true;
        est_rows.push(r);
        y.push(yv);
        x.push(xrow);
        pkeys.push(pk);
        tvals.push(tv);
        ckeys.push(ck);
    }
    let term_names: Vec<String> = raw_term_names
        .into_iter()
        .map(|tn| {
            tn.split('#')
                .map(|pt| {
                    let (pfx, core) = pt.split_once('.').map_or(("", pt), |(a, b)| (a, b));
                    if !pfx.is_empty() {
                        if let Some(disp) = ts_name_map.get(core) {
                            return format!("{pfx}.{disp}");
                        }
                    }
                    ts_name_map.get(pt).cloned().unwrap_or_else(|| pt.to_string())
                })
                .collect::<Vec<_>>()
                .join("#")
        })
        .collect();
    let mut terms = raw_terms;
    if !tmp_to_base_col.is_empty() {
        for t in &mut terms {
            remap_ts_design_term(t, &tmp_to_base_col);
        }
    }
    Ok((
        dep_col,
        dep_name,
        term_names,
        terms,
        est_rows,
        sample_mask,
        y,
        x,
        pkeys,
        tvals,
        ckeys,
    ))
}

fn make_stata_matrix(
    rows: usize,
    cols: usize,
    data: Vec<f64>,
    row_names: Vec<String>,
    col_names: Vec<String>,
    row_eqs: Vec<String>,
    col_eqs: Vec<String>,
) -> StataMatrix {
    StataMatrix {
        rows,
        cols,
        data,
        row_names,
        col_names,
        row_eqs,
        col_eqs,
    }
}

fn print_coef_row(
    label: &str,
    coef: f64,
    se: f64,
    stat: f64,
    pval: f64,
    lo: f64,
    hi: f64,
) {
    println!(
        "{label:>12}   {:>11} {:>10} {:>7.2} {:>8.3}   {:>10}  {:>10}",
        coef_table::fmt_g(coef, 11),
        coef_table::fmt_g(se, 10),
        stat,
        pval,
        coef_table::fmt_g(lo, 10),
        coef_table::fmt_g(hi, 10),
    );
}

fn print_omitted_row(label: &str) {
    println!("{label:>12}   {:>11}  (omitted)", "0");
}

fn is_compound_ts_prefix(s: &str) -> bool {
    let mut chars = s.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !matches!(first, 'L' | 'l' | 'F' | 'f' | 'D' | 'd' | 'S' | 's') {
        return false;
    }
    chars.all(|c| matches!(c, 'L' | 'l' | 'F' | 'f' | 'D' | 'd' | 'S' | 's' | '0'..='9'))
}

fn normalize_ts_token(tok: &str) -> String {
    if let Some((op, ord, base)) = crate::dataset::parse_ts_op(tok) {
        let up = op.to_ascii_uppercase();
        if ord == 1 {
            format!("{up}.{base}")
        } else {
            format!("{up}{ord}.{base}")
        }
    } else {
        tok.to_string()
    }
}

fn format_term_label_for_table(
    ds: Option<&Dataset>,
    raw_name: &str,
    last_factor_var: &mut String,
) -> (Option<String>, String) {
    let term_name = raw_name.split_once(':').map(|(_, nm)| nm).unwrap_or(raw_name);
    let is_simple_factor =
        term_name.contains('.') && !term_name.contains('#') && !term_name.contains('(');
    if is_simple_factor {
        if let Some((lvl_part, vname)) = term_name.split_once('.') {
            if crate::dataset::parse_ts_op(term_name).is_some() || is_compound_ts_prefix(lvl_part) {
                let norm = if lvl_part.eq_ignore_ascii_case("L") {
                    "L1.".to_string()
                } else if lvl_part.eq_ignore_ascii_case("F") {
                    "F1.".to_string()
                } else if lvl_part.eq_ignore_ascii_case("D") {
                    "D1.".to_string()
                } else {
                    format!("{}.", lvl_part.to_ascii_uppercase())
                };
                let hdr = if *last_factor_var != vname {
                    *last_factor_var = vname.to_string();
                    Some(vname.to_string())
                } else {
                    None
                };
                return (hdr, norm);
            }
            let code_part = lvl_part.trim_end_matches(['b', 'n', 'o']);
            let hdr = if *last_factor_var != vname {
                *last_factor_var = vname.to_string();
                Some(vname.to_string())
            } else {
                None
            };
            let lbl = coef_table::lookup_value_label(ds, vname, code_part)
                .unwrap_or_else(|| code_part.to_string());
            return (hdr, lbl);
        }
    }
    *last_factor_var = String::new();
    (None, term_name.to_string())
}

fn parse_dkraay_spec(raw: &str) -> Result<(HacKernel, Option<usize>, bool, Option<f64>), String> {
    let toks: Vec<&str> = raw.split_whitespace().collect();
    if toks.is_empty() {
        return Ok((HacKernel::Bartlett, None, true, None));
    }
    if toks.len() == 1 {
        if let Ok(fixed_lag) = toks[0].parse::<usize>() {
            return Ok((HacKernel::Bartlett, Some(fixed_lag), false, None));
        }
    }
    if toks[0].eq_ignore_ascii_case("opt") {
        if toks.len() > 2 {
            return Err(rc_err(198, format!("invalid vce(dkraay {raw})")));
        }
        let tuning = match toks.get(1) {
            Some(ts) => {
                let v = ts
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid dkraay opt tuning '{ts}'")))?;
                if !v.is_finite() || v <= 0.0 {
                    return Err(rc_err(198, format!("invalid dkraay opt tuning '{ts}'")));
                }
                Some(v)
            }
            None => None,
        };
        return Ok((HacKernel::Bartlett, None, true, tuning));
    }
    let kl = toks[0].to_ascii_lowercase();
    let kernel = if matches!(kl.as_str(), "bartlett" | "nwest" | "nw" | "neweywest") {
        HacKernel::Bartlett
    } else if matches!(kl.as_str(), "parzen" | "gallant") {
        HacKernel::Parzen
    } else if matches!(kl.as_str(), "quadraticspectral" | "qs" | "andrews") {
        HacKernel::QuadraticSpectral
    } else {
        return Err(rc_err(198, format!("unknown dkraay kernel '{kl}'")));
    };
    match toks.get(1).map(|s| s.to_ascii_lowercase()).as_deref() {
        None => Ok((kernel, None, false, None)),
        Some("opt") => {
            if toks.len() > 3 {
                return Err(rc_err(198, format!("invalid vce(dkraay {raw})")));
            }
            let tuning = match toks.get(2) {
                Some(ts) => {
                    let v = ts
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid dkraay opt tuning '{ts}'")))?;
                    if !v.is_finite() || v <= 0.0 {
                        return Err(rc_err(198, format!("invalid dkraay opt tuning '{ts}'")));
                    }
                    Some(v)
                }
                None => None,
            };
            Ok((kernel, None, true, tuning))
        }
        Some(lag_s) => {
            if toks.len() > 2 {
                return Err(rc_err(198, format!("invalid vce(dkraay {raw})")));
            }
            let l = lag_s
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid dkraay lag '{lag_s}'")))?;
            Ok((kernel, Some(l), false, None))
        }
    }
}

/// Build integer-encoded factor arrays for `xtreg, fe absorb(...)`.
#[allow(clippy::type_complexity)]
fn build_absorbed_factors(
    ds: &Dataset,
    abs_vars: &[String],
    est_rows: &[usize],
) -> Result<(Vec<String>, Vec<Vec<usize>>, Vec<usize>), String> {
    let mut names = Vec::with_capacity(abs_vars.len());
    let mut factors = Vec::with_capacity(abs_vars.len());
    let mut levels = Vec::with_capacity(abs_vars.len());
    for v in abs_vars {
        let col = ds.column_index(v)?;
        names.push(ds.variables[col].name.clone());
        let mut map: BTreeMap<PanelKey, usize> = BTreeMap::new();
        let mut enc = Vec::with_capacity(est_rows.len());
        for &r in est_rows {
            let pk = PanelKey::from_cell(&ds.rows[r][col])
                .ok_or_else(|| rc_err(198, format!("missing values in absorbed variable {v}")))?;
            let next_id = map.len();
            let id = *map.entry(pk).or_insert(next_id);
            enc.push(id);
        }
        levels.push(map.len());
        factors.push(enc);
    }
    Ok((names, factors, levels))
}

impl Interpreter {
    fn commit_xt_regression(
        &mut self,
        mut fitted: FittedRegression,
        cmd_name: &str,
        cmdline: String,
        extra: Vec<(String, Cell)>,
        extra_mats: Vec<(String, StataMatrix)>,
    ) {
        fitted
            .extra_e
            .insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        fitted
            .extra_e
            .insert("cmdline".to_string(), Cell::String(cmdline.clone()));
        for (k, v) in &extra {
            fitted.extra_e.insert(k.clone(), v.clone());
        }
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        self.e_results
            .insert("cmdline".to_string(), Cell::String(cmdline));
        for (k, v) in extra {
            self.e_results.insert(k, v);
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        let r_tab = crate::interpreter::parser::build_r_table_with_level(&fitted, self.level);
        self.store_fitted_regression(fitted);
        self.r_matrices.insert("table".to_string(), r_tab);
        for (k, m) in extra_mats {
            self.e_matrices.insert(k, m);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn print_xt_r2_header(
        &self,
        title: &str,
        n_obs: usize,
        panel_var: &str,
        n_g: usize,
        r2_w: f64,
        r2_b: f64,
        r2_o: f64,
        g_min: usize,
        g_avg: f64,
        g_max: usize,
        stat_label: &str,
        stat_val: f64,
        mid_left: &str,
        p_val: f64,
    ) {
        println!(
            "{title:<48}Number of obs     = {:>10}",
            coef_table::fmt_int_commas(n_obs)
        );
        println!(
            "{:<48}Number of groups  = {:>10}",
            format!("Group variable: {panel_var}"),
            coef_table::fmt_int_commas(n_g)
        );
        println!();
        let fmt_r2 = |v: f64| -> String {
            if v.is_finite() {
                format!("{v:>6.4}")
            } else {
                "     .".to_string()
            }
        };
        println!("R-squared:{:<38}Obs per group:", "");
        println!(
            "     Within  = {:>6}{:<27}              min = {:>10}",
            fmt_r2(r2_w),
            "",
            coef_table::fmt_int_commas(g_min)
        );
        println!(
            "     Between = {:>6}{:<27}              avg = {:>10.1}",
            fmt_r2(r2_b), "", g_avg
        );
        println!(
            "     Overall = {:>6}{:<27}              max = {:>10}",
            fmt_r2(r2_o),
            "",
            coef_table::fmt_int_commas(g_max)
        );
        println!();
        println!("{:<48}{stat_label:<18}= {:>10.2}", "", stat_val);
        println!("{mid_left:<48}Prob > {:<11}= {:>10.4}", if stat_label.starts_with("F(") { "F" } else { "chi2" }, p_val);
    }

    // -----------------------------------------------------------------------
    // 1. xtreg (be, fe, re, mle, pa, cre)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtreg_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut is_be = false;
        let mut is_re = false;
        let mut is_mle = false;
        let mut is_pa = false;
        let mut is_cre = false;
        let mut wls = false;
        let mut use_sa = false;
        let mut show_theta = false;
        let mut nouitest = false;
        let mut nosigmau = false;
        let mut noconstant = false;
        let mut nonest = false;
        let mut panel_opt: Option<String> = None;
        let mut absorb_vars: Vec<String> = Vec::new();
        let mut vce_mode = VceMode::Ols;
        let mut vce_is_robust = false;
        let mut cluster_var: Option<String> = None;
        let mut dkraay_spec: Option<(HacKernel, Option<usize>, bool, Option<f64>)> = None;
        let mut pa_passthrough: Vec<String> = Vec::new();
        let mut pa_only_seen: Vec<String> = Vec::new();
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "fe" {
                is_fe = true;
            } else if low == "be" {
                is_be = true;
            } else if low == "re" {
                is_re = true;
            } else if low == "mle" || low == "ml" {
                is_mle = true;
            } else if low == "pa" {
                is_pa = true;
            } else if low == "cre" {
                is_cre = true;
            } else if low == "wls" {
                wls = true;
            } else if low == "sa" {
                use_sa = true;
            } else if low == "theta" {
                show_theta = true;
            } else if low == "nouitest" {
                nouitest = true;
            } else if low == "nosigmau" {
                nosigmau = true;
            } else if matches!(low.as_str(), "noconstant" | "nocons" | "nocon") {
                noconstant = true;
                pa_passthrough.push(opt);
            } else if low == "nolog" {
                pa_passthrough.push(opt);
            } else if low == "nonest" {
                nonest = true;
                pa_passthrough.push(opt);
            } else if low == "dfabsorb" || low == "nomeans" {
                return Err(rc_err(198, format!("option {opt} is not yet implemented")));
            } else if low == "robust" || low == "r" {
                vce_mode = VceMode::Robust;
                vce_is_robust = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                let cv = inner.trim();
                if cv.is_empty() {
                    return Err(rc_err(198, "cluster() requires a variable name"));
                }
                cluster_var = Some(cv.to_string());
                vce_mode = VceMode::Cluster(cv.to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["absorb", "abs"]) {
                let (vars_part, _) = split_comma(&inner);
                absorb_vars = split_names(vars_part.trim());
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vt, vrest) = split_word(inner.trim());
                let vtl = vt.trim_end_matches(',').to_ascii_lowercase();
                let vr = vrest.trim().trim_start_matches(',').trim();
                match vtl.as_str() {
                    "conventional" | "conv" | "ols" => {
                        vce_mode = VceMode::Ols;
                    }
                    "robust" | "r" => {
                        vce_mode = VceMode::Robust;
                        vce_is_robust = true;
                    }
                    "cluster" | "cl" => {
                        if vr.is_empty() {
                            return Err(rc_err(198, "vce(cluster) requires a variable name"));
                        }
                        cluster_var = Some(vr.to_string());
                        vce_mode = VceMode::Cluster(vr.to_string());
                    }
                    "dkraay" | "dk" => {
                        dkraay_spec = Some(parse_dkraay_spec(vr)?);
                    }
                    other => {
                        let vopt = format!("vce({})", inner.trim());
                        let _ = other;
                        pa_only_seen.push(vopt.clone());
                        pa_passthrough.push(vopt);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv = parse_level_option(&inner)?;
                level_opt = Some(lv);
                pa_passthrough.push(format!("level({lv})"));
            } else if is_pa
                || opt.to_ascii_lowercase().starts_with("corr(")
                || opt.to_ascii_lowercase().starts_with("offset(")
            {
                pa_only_seen.push(opt.clone());
                pa_passthrough.push(opt);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let n_modes = [is_fe, is_be, is_re, is_mle, is_pa, is_cre]
            .iter()
            .filter(|&&b| b)
            .count();
        if n_modes > 1 {
            return Err(rc_err(198, "only one of be, fe, re, mle, pa, cre may be specified"));
        }

        // Delegate `xtreg ..., pa` directly to `exec_xtgee` with Stata metadata parity
        if is_pa {
            let mut opts_s = vec!["family(gaussian)".to_string(), "link(identity)".to_string()];
            if vce_is_robust {
                opts_s.push("vce(robust)".to_string());
            } else if let Some(ref cv) = cluster_var {
                opts_s.push(format!("vce(cluster {cv})"));
            }
            if let Some(ref pv) = panel_opt {
                opts_s.push(format!("i({pv})"));
            }
            opts_s.extend(pa_passthrough);
            let cmd = format!("xtgee {main}, {}", opts_s.join(" "));
            self.exec_xtgee_v2(&cmd["xtgee ".len()..], quiet)?;
            self.e_results
                .insert("cmd".to_string(), Cell::String("xtgee".to_string()));
            self.e_results
                .insert("cmd2".to_string(), Cell::String("xtreg".to_string()));
            self.e_results
                .insert("model".to_string(), Cell::String("pa".to_string()));
            self.e_results
                .insert("family".to_string(), Cell::String("Gaussian".to_string()));
            self.e_results
                .insert("link".to_string(), Cell::String("identity".to_string()));
            self.e_results
                .insert("cmdline".to_string(), Cell::String(format!("xtreg {rest}")));
            return Ok(());
        }

        if let Some(bad) = pa_only_seen.first() {
            return Err(rc_err(198, format!("option {bad} not allowed")));
        }
        if noconstant && !is_mle {
            return Err(rc_err(198, "option noconstant not allowed"));
        }
        if (is_be || is_mle) && (vce_is_robust || cluster_var.is_some() || dkraay_spec.is_some()) {
            return Err(rc_err(
                198,
                format!(
                    "option vce() robust/cluster/dkraay not allowed with {}",
                    if is_be { "be" } else { "mle" }
                ),
            ));
        }
        if !is_fe && dkraay_spec.is_some() {
            return Err(rc_err(198, "vce(dkraay) is only allowed with xtreg, fe"));
        }

        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self.resolve_xt_time_var(None);
        let eff_cluster_var = cluster_var
            .clone()
            .or_else(|| if vce_is_robust { Some(panel_var.clone()) } else { None });
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtreg", true, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            let active_cmd2 = self
                .e_results
                .get("cmd2")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            if active_cmd != "xtreg" && active_cmd2 != "xtreg" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if is_fe || is_be || is_re || is_mle || is_pa || is_cre || wls || use_sa
                || nouitest || nosigmau || noconstant || nonest || panel_opt.is_some() || !absorb_vars.is_empty()
                || vce_is_robust || cluster_var.is_some() || dkraay_spec.is_some()
                || !pa_only_seen.is_empty()
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let active_model = self
                .e_results
                .get("model")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("")
                .to_string();
            if active_model == "pa" {
                let eff_level = level_opt.unwrap_or(self.level);
                return self.exec_xtgee_v2(&format!(", level({eff_level})"), quiet);
            }
            let reg = self
                .last_regression
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            self.with_display_level(level_opt, |this| {
                let eff_level = this.level;
                let r_tab = crate::interpreter::parser::build_r_table_with_level(&reg, eff_level);
                this.r_matrices.insert("table".to_string(), r_tab);
                this.r_results.insert("level".to_string(), Cell::Number(eff_level));
                if !quiet {
                    let n_obs = this.e_results.get("N").and_then(Cell::as_number).map(|v| v.max(0.0) as usize).unwrap_or(reg.n_obs);
                    let n_g = this.e_results.get("N_g").and_then(Cell::as_number).map(|v| v.max(0.0) as usize).unwrap_or(0);
                    let g_min = this.e_results.get("g_min").and_then(Cell::as_number).map(|v| v.max(0.0) as usize).unwrap_or(0);
                    let g_avg = this.e_results.get("g_avg").and_then(Cell::as_number).unwrap_or(f64::NAN);
                    let g_max = this.e_results.get("g_max").and_then(Cell::as_number).map(|v| v.max(0.0) as usize).unwrap_or(0);
                    let ivar = this.e_results.get("ivar").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
                    let title = match active_model.as_str() {
                        "fe" => "Fixed-effects (within) regression",
                        "be" => "Between regression (regression on group means)",
                        "ml" | "mle" => "Random-effects ML regression",
                        "cre" => "Correlated random-effects regression",
                        _ => "Random-effects GLS regression",
                    };
                    if let (Some(r2_w), Some(r2_b), Some(r2_o)) = (
                        this.e_results.get("r2_w").and_then(Cell::as_number),
                        this.e_results.get("r2_b").and_then(Cell::as_number),
                        this.e_results.get("r2_o").and_then(Cell::as_number),
                    ) {
                        let (stat_lbl, stat_val, p_val) = if let Some(f_v) = this.e_results.get("F").and_then(Cell::as_number) {
                            (
                                format!("F({}, {})", reg.df_m, reg.df_r),
                                f_v,
                                this.e_results.get("p").and_then(Cell::as_number).unwrap_or(f64::NAN),
                            )
                        } else {
                            (
                                format!("Wald chi2({})", reg.df_m),
                                this.e_results.get("chi2").and_then(Cell::as_number).unwrap_or(f64::NAN),
                                this.e_results.get("p").and_then(Cell::as_number).unwrap_or(f64::NAN),
                            )
                        };
                        let corr_lbl = match this.e_results.get("corr").and_then(Cell::as_number) {
                            Some(cr) if active_model == "fe" => format!("corr(u_i, Xb) = {cr:>6.4}"),
                            Some(cr) => format!("corr(u_i, X) = {cr:>6.4}"),
                            None => String::new(),
                        };
                        this.print_xt_r2_header(
                            title, n_obs, ivar, n_g, r2_w, r2_b, r2_o,
                            g_min, g_avg, g_max, &stat_lbl, stat_val, &corr_lbl, p_val,
                        );
                    } else {
                        println!("{title:<48}Number of obs     = {:>10}", coef_table::fmt_int_commas(n_obs));
                        if n_g > 0 {
                            println!("{:<48}Number of groups  = {:>10}", format!("Group variable: {ivar}"), coef_table::fmt_int_commas(n_g));
                        }
                    }
                    if show_theta && active_model == "re" {
                        if let (Some(t0), Some(t1), Some(t2), Some(t3), Some(t4)) = (
                            this.e_results.get("thta_min").and_then(Cell::as_number),
                            this.e_results.get("thta_5").and_then(Cell::as_number),
                            this.e_results.get("thta_50").and_then(Cell::as_number),
                            this.e_results.get("thta_95").and_then(Cell::as_number),
                            this.e_results.get("thta_max").and_then(Cell::as_number),
                        ) {
                            println!("                        theta");
                            println!("        min        5%     median       95%       max");
                            println!("     {:>6.4}    {:>6.4}     {:>6.4}    {:>6.4}    {:>6.4}", t0, t1, t2, t3, t4);
                        }
                    }
                    if let (Some(nc), Some(cv)) = (
                        this.e_results.get("N_clust").and_then(Cell::as_number),
                        this.e_results.get("clustvar").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }),
                    ) {
                        println!("{:>78}", format!("(Std. err. adjusted for {} clusters in {cv})", coef_table::fmt_int_commas(nc.round() as usize)));
                    }
                    let use_t = matches!(active_model.as_str(), "be" | "fe");
                    let stat_name = if use_t { "t" } else { "z" };
                    let alpha = 1.0 - eff_level / 100.0;
                    let crit = if use_t {
                        crate::regression::t_inv_two_sided(alpha, reg.df_r as f64)
                    } else {
                        normal_inv_cdf(1.0 - alpha / 2.0)
                    };
                    println!("{}", "-".repeat(78));
                    println!(
                        "{:>12}   {:>11} {:>10} {stat_name:>7} {:>8}     [{}% conf. interval]",
                        reg.depvar_name,
                        "Coefficient",
                        "Std. err.",
                        format!("P>|{stat_name}|"),
                        coef_table::fmt_level(eff_level)
                    );
                    println!("{}", "-".repeat(78));
                    for j in 0..reg.term_names.len() {
                        if reg.term_names[j].starts_with('/') {
                            continue;
                        }
                        let b = reg.coefs[j];
                        let se = reg.ses[j];
                        if b == 0.0 && se == 0.0 {
                            print_omitted_row(&reg.term_names[j]);
                            continue;
                        }
                        let st = if se > 0.0 { b / se } else { 0.0 };
                        let pv = if use_t {
                            crate::regression::t_two_sided_p(st.abs(), reg.df_r as f64)
                        } else {
                            2.0 * (1.0 - crate::regression::normal_cdf(st.abs()))
                        };
                        print_coef_row(&reg.term_names[j], b, se, st, pv, b - crit * se, b + crit * se);
                    }
                    if active_model == "ml" || active_model == "mle" {
                        let su = this.e_results.get("sigma_u").and_then(Cell::as_number).unwrap_or(0.0);
                        let se_v = this.e_results.get("sigma_e").and_then(Cell::as_number).unwrap_or(0.0);
                        let rho = this.e_results.get("rho").and_then(Cell::as_number).unwrap_or(0.0);
                        let se_rho = this.e_results.get("se_rho").and_then(Cell::as_number).unwrap_or(0.0);
                        let se_su = reg.term_names.iter().position(|n| n == "/sigma_u")
                            .map(|ix| reg.vcov[ix][ix].max(0.0).sqrt()).unwrap_or(0.0);
                        let se_se = reg.term_names.iter().position(|n| n == "/sigma_e")
                            .map(|ix| reg.vcov[ix][ix].max(0.0).sqrt()).unwrap_or(0.0);
                        let lsu_se = if su > 0.0 { se_su / su } else { 0.0 };
                        let lse_se = if se_v > 0.0 { se_se / se_v } else { 0.0 };
                        let (lo_r, hi_r) = if rho > 0.0 && rho < 1.0 && se_rho > 0.0 {
                            let z_rho = normal_inv_cdf(rho);
                            let phi = (-0.5 * z_rho * z_rho).exp() / (2.0 * std::f64::consts::PI).sqrt();
                            let se_z = if phi > 1e-12 { se_rho / phi } else { 0.0 };
                            (
                                crate::regression::normal_cdf(z_rho - crit * se_z),
                                crate::regression::normal_cdf(z_rho + (crit * se_z)),
                            )
                        } else {
                            ((rho - crit * se_rho).max(0.0), (rho + crit * se_rho).min(1.0))
                        };
                        println!("{}", "-".repeat(78));
                        println!("{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "/sigma_u", su, se_su, su * (-crit * lsu_se).exp(), su * (crit * lsu_se).exp());
                        println!("{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "/sigma_e", se_v, se_se, se_v * (-crit * lse_se).exp(), se_v * (crit * lse_se).exp());
                        println!("{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "rho", rho, se_rho, lo_r, hi_r);
                        println!("{}", "-".repeat(78));
                        let chibar2 = this.e_results.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
                        let p_c = this.e_results.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
                        println!("LR test of sigma_u=0: chibar2(01) = {chibar2:.2}   Prob >= chibar2 = {p_c:.3}");
                    }
                    if active_model != "ml" && active_model != "mle" {
                        println!("{}", "-".repeat(78));
                    }
                    if active_model != "ml" && active_model != "mle" {
                    if let (Some(su), Some(se_u), Some(rho)) = (
                        this.e_results.get("sigma_u").and_then(Cell::as_number),
                        this.e_results.get("sigma_e").and_then(Cell::as_number),
                        this.e_results.get("rho").and_then(Cell::as_number),
                    ) {
                        println!("     sigma_u | {:>11}", coef_table::fmt_g(su, 10));
                        println!("     sigma_e | {:>11}", coef_table::fmt_g(se_u, 10));
                        println!("         rho | {:>11}   (fraction of variance due to u_i)", coef_table::fmt_g(rho, 10));
                    }
                    }
                    if let (Some(ff), Some(pf)) = (
                        this.e_results.get("F_f").and_then(Cell::as_number),
                        this.e_results.get("p_f").and_then(Cell::as_number),
                    ) {
                        let df_a = if active_model == "fe" {
                            this.e_results.get("__df_u").and_then(Cell::as_number).filter(|v| *v > 0.0).map(|v| v as usize).unwrap_or(n_g.saturating_sub(1))
                        } else {
                            this.e_results.get("df_a").and_then(Cell::as_number).unwrap_or(0.0).round() as usize
                        };
                        println!("F test that all u_i=0: F({df_a}, {}) = {ff:.2}         Prob > F = {pf:.4}", reg.df_r);
                    }
                }
            });
            return Ok(());
        }
        if n_modes == 0 {
            is_re = true;
        }
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtreg requires a dependent variable"));
        };

        let (
            dep_col,
            dep_name,
            term_names,
            terms,
            est_rows,
            sample_mask,
            y,
            x,
            pkeys,
            tvals,
            ckeys,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            extract_xt_design(
                ds,
                depvar,
                rhs_tokens,
                &panel_var,
                time_var.as_deref(),
                eff_cluster_var.as_deref(),
                &mask,
                dkraay_spec.is_some(),
            )?
        };
        let k = terms.len();
        let abs_data = if is_fe && !absorb_vars.is_empty() {
            let ds = self.dataset.as_ref().unwrap();
            Some(build_absorbed_factors(ds, &absorb_vars, &est_rows)?)
        } else {
            None
        };

        let panels_nested = if cluster_var.is_some() && (is_fe || is_re || is_cre) {
            let nested = crate::xt::linear::are_keys_nested(&pkeys, &ckeys);
            if !nested && (is_re || is_cre || !nonest) {
                return Err(rc_err(498, "panels are not nested within clusters"));
            }
            nested
        } else {
            true
        };

        let out = if is_be {
            fit_xtreg_be_engine(&y, &x, &pkeys, wls)?
        } else if is_fe {
            let fe_vce = if let Some((kernel, lag, use_opt, opt_tuning)) = dkraay_spec {
                XtregFeVce::Dkraay {
                    time_vals: &tvals,
                    kernel,
                    lag,
                    use_opt,
                    opt_tuning,
                    delta: self.resolve_xt_delta(),
                }
            } else if eff_cluster_var.is_some() {
                XtregFeVce::Cluster {
                    keys: &ckeys,
                    panels_nested,
                }
            } else {
                XtregFeVce::Conventional
            };
            let ef_ref = abs_data
                .as_ref()
                .map(|(_, f, l)| (f.as_slice(), l.as_slice()));
            fit_xtreg_fe_engine(&y, &x, &pkeys, fe_vce, ef_ref, nosigmau, nouitest)?
        } else if is_mle {
            fit_xtreg_mle_engine(&y, &x, &pkeys, noconstant)?
        } else if is_cre {
            let ck_opt = if eff_cluster_var.is_some() {
                Some(ckeys.as_slice())
            } else {
                None
            };
            fit_xtreg_cre_engine(&y, &x, &pkeys, use_sa, ck_opt)?
        } else {
            let ck_opt = if eff_cluster_var.is_some() {
                Some(ckeys.as_slice())
            } else {
                None
            };
            fit_xtreg_re_engine(&y, &x, &pkeys, use_sa, ck_opt)?
        };

        // Build parameter names & FittedRegression
        let param_names = if is_cre {
            let mut pn = Vec::with_capacity(2 * k + 1);
            for t in &term_names {
                pn.push(format!("xit_vars:{t}"));
            }
            pn.push("xit_vars:_cons".to_string());
            for t in &term_names {
                pn.push(format!("xt_means:{t}"));
            }
            pn
        } else if is_mle {
            let mut pn = term_names.clone();
            if !noconstant {
                pn.push("_cons".to_string());
            }
            pn.push("/sigma_u".to_string());
            pn.push("/sigma_e".to_string());
            pn
        } else {
            let mut pn = term_names.clone();
            pn.push("_cons".to_string());
            pn
        };
        let suppress_fe_u = is_fe && nosigmau;

        let store_vce = if is_fe && dkraay_spec.is_some() {
            VceMode::Robust
        } else if let Some(ref cv) = eff_cluster_var {
            VceMode::Cluster(cv.clone())
        } else {
            vce_mode.clone()
        };

        let mut extra = vec![
            ("model".to_string(), Cell::String(out.model.to_string())),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("Tcon".to_string(), Cell::Number(if out.t_con { 1.0 } else { 0.0 })),
            ("r2_w".to_string(), Cell::Number(out.r2_w)),
            ("r2_b".to_string(), Cell::Number(out.r2_b)),
            ("r2_o".to_string(), Cell::Number(out.r2_o)),
            ("sigma_e".to_string(), Cell::Number(out.sigma_e)),
            ("rank".to_string(), Cell::Number(out.rank as f64)),
            ("__df_u".to_string(), Cell::Number(out.df_u as f64)),
            ("df_a".to_string(), Cell::Number(out.df_a as f64)),
            ("predict".to_string(), Cell::String("xtreg_p".to_string())),
        ];
        if !suppress_fe_u {
            extra.push(("sigma_u".to_string(), Cell::Number(out.sigma_u)));
            extra.push(("rho".to_string(), Cell::Number(out.rho)));
            extra.push(("corr".to_string(), Cell::Number(out.corr)));
        }
        if is_mle {
            extra.push(("k_aux".to_string(), Cell::Number(2.0)));
            extra.push(("se_rho".to_string(), Cell::Number(out.se_rho.unwrap_or(0.0))));
        }
        if let Some(ref tv) = time_var {
            extra.push(("tvar".to_string(), Cell::String(tv.clone())));
        }
        if is_re && use_sa {
            extra.push(("sa".to_string(), Cell::String("sa".to_string())));
        }
        if let Some(f) = out.f_stat {
            extra.push(("F".to_string(), Cell::Number(f)));
        }
        if let Some(ff) = out.f_f {
            extra.push(("F_f".to_string(), Cell::Number(ff)));
        }
        if let Some(pf) = out.p_f {
            extra.push(("p_f".to_string(), Cell::Number(pf)));
        }
        if let Some(c) = out.chi2 {
            extra.push(("chi2".to_string(), Cell::Number(c)));
            extra.push(("chi2type".to_string(), Cell::String(if is_mle { "LR" } else { "Wald" }.to_string())));
        }
        if let Some(pv) = out.p {
            extra.push(("p".to_string(), Cell::Number(pv)));
        }
        if let Some(ll) = out.ll {
            extra.push(("ll".to_string(), Cell::Number(ll)));
        }
        if let Some(ll0) = out.ll_0 {
            extra.push(("ll_0".to_string(), Cell::Number(ll0)));
        }
        if let Some(cc) = out.chi2_c {
            extra.push(("chi2_c".to_string(), Cell::Number(cc)));
        }
        if let Some(pc) = out.p_c {
            extra.push(("p_c".to_string(), Cell::Number(pc)));
        }
        if let Some(tq) = out.theta_quants {
            extra.push(("thta_min".to_string(), Cell::Number(tq[0])));
            extra.push(("thta_5".to_string(), Cell::Number(tq[1])));
            extra.push(("thta_50".to_string(), Cell::Number(tq[2])));
            extra.push(("thta_95".to_string(), Cell::Number(tq[3])));
            extra.push(("thta_max".to_string(), Cell::Number(tq[4])));
        }
        if let Some(nc) = out.n_clust {
            extra.push(("N_clust".to_string(), Cell::Number(nc as f64)));
            if let Some(ref cv) = eff_cluster_var {
                extra.push(("clustvar".to_string(), Cell::String(cv.clone())));
            }
            if vce_is_robust && cluster_var.is_none() {
                extra.push(("vce".to_string(), Cell::String("robust".to_string())));
            } else {
                extra.push(("vce".to_string(), Cell::String("cluster".to_string())));
            }
        }
        if let Some(lag) = out.hac_lag {
            let k_name = match dkraay_spec.map(|s| s.0).unwrap_or(HacKernel::Bartlett) {
                HacKernel::Bartlett => "Bartlett",
                HacKernel::Parzen => "Parzen",
                HacKernel::QuadraticSpectral => "Quadratic spectral",
            };
            extra.push(("hac_lag".to_string(), Cell::Number(lag as f64)));
            extra.push(("hac_kernel".to_string(), Cell::String(k_name.to_string())));
            extra.push(("vcetype".to_string(), Cell::String("DK robust".to_string())));
            extra.push(("vce".to_string(), Cell::String("dkraay".to_string())));
        }
        if let Some(cm) = out.chi2_mundlak {
            extra.push(("chi2_mundlak".to_string(), Cell::Number(cm)));
        }
        if let Some(dm) = out.df_mundlak {
            extra.push(("df_mundlak".to_string(), Cell::Number(dm as f64)));
        }
        if let Some(pm) = out.p_mundlak {
            extra.push(("p_mundlak".to_string(), Cell::Number(pm)));
        }
        if let Some((ref anames, _, _)) = abs_data {
            extra.push(("absvar".to_string(), Cell::String(anames.join(" "))));
            extra.push(("apm".to_string(), Cell::String("halperin".to_string())));
            extra.push((
                "converged".to_string(),
                Cell::Number(if out.apm_converged { 1.0 } else { 0.0 }),
            ));
        }

        if !quiet {
            let ds_opt = self.dataset.as_ref();
            if is_fe {
                if let Some((ref anames, _, ref alevels)) = abs_data {
                    println!("Halperin APM for regression coefficients:");
                    println!("  Dependent variable:     {} iterations", out.apm_iters_y);
                    println!(
                        "  Independent variables:  {} iterations (avg)",
                        if out.apm_iters_x.is_empty() {
                            0
                        } else {
                            out.apm_iters_x.iter().sum::<usize>() / out.apm_iters_x.len()
                        }
                    );
                    if !nosigmau {
                        println!("Halperin APM for panel effects:");
                        println!("  Panel effects:          {} iterations", out.apm_iters_u);
                    }
                    let _ = (anames, alevels);
                }
                for j in 0..k {
                    if out.omitted[j] {
                        println!("note: {} omitted because of collinearity.", term_names[j]);
                    }
                }
                let stat_lbl = format!("F({}, {})", out.df_m, out.df_r);
                let corr_lbl = if nosigmau {
                    String::new()
                } else {
                    format!("corr(u_i, Xb) = {:>6.4}", out.corr)
                };
                self.print_xt_r2_header(
                    "Fixed-effects (within) regression",
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &stat_lbl,
                    out.f_stat.unwrap_or(0.0),
                    &corr_lbl,
                    out.p.unwrap_or(f64::NAN),
                );
            } else if is_be {
                let stat_lbl = format!("F({}, {})", out.df_m, out.df_r);
                self.print_xt_r2_header(
                    "Between regression (regression on group means)",
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &stat_lbl,
                    out.f_stat.unwrap_or(0.0),
                    &format!(
                        "sd(u_i + avg(e_i.)) = {}",
                        {
                            let s = format!("{:.7}", out.rmse);
                            s.strip_prefix("0.")
                                .map(|t| format!(".{t}"))
                                .or_else(|| s.strip_prefix("-0.").map(|t| format!("-.{t}")))
                                .unwrap_or(s)
                        }
                    ),
                    out.p.unwrap_or(f64::NAN),
                );
            } else if is_mle {
                println!(
                    "{:<48}Number of obs     = {:>10}",
                    "Random-effects ML regression",
                    coef_table::fmt_int_commas(out.n_obs)
                );
                println!(
                    "{:<48}Number of groups  = {:>10}",
                    format!("Group variable: {panel_var}"),
                    coef_table::fmt_int_commas(out.n_g)
                );
                println!();
                println!(
                    "{:<48}Obs per group:",
                    "Random effects u_i ~ Gaussian"
                );
                println!("{:<48}              min = {:>10}", "", out.g_min);
                println!("{:<48}              avg = {:>10.1}", "", out.g_avg);
                println!("{:<48}              max = {:>10}", "", out.g_max);
                println!();
                println!("{:<48}LR chi2({})       = {:>10.2}", "", out.df_m, out.chi2.unwrap_or(0.0));
                println!(
                    "Log likelihood = {:<31.4}Prob > chi2       = {:>10.4}",
                    out.ll.unwrap_or(0.0),
                    out.p.unwrap_or(f64::NAN)
                );
            } else if is_cre {
                for j in 0..k {
                    if out.cre_mean_omitted[j] {
                        println!(
                            "note: {} omitted from xt_means because of collinearity.",
                            term_names[j]
                        );
                    }
                }
                let stat_lbl = format!("Wald chi2({})", out.df_m);
                self.print_xt_r2_header(
                    "Correlated random-effects regression",
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &stat_lbl,
                    out.chi2.unwrap_or(0.0),
                    &format!("corr(xit_vars*b, xt_means*gamma) = {:>6.4}", out.corr),
                    out.p.unwrap_or(f64::NAN),
                );
            } else {
                let stat_lbl = format!("Wald chi2({})", out.df_m);
                self.print_xt_r2_header(
                    "Random-effects GLS regression",
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &stat_lbl,
                    out.chi2.unwrap_or(0.0),
                    "corr(u_i, X) = 0 (assumed)",
                    out.p.unwrap_or(f64::NAN),
                );
                if show_theta {
                    if let Some(tq) = out.theta_quants {
                        println!();
                        println!("                        theta");
                        println!("        min        5%     median       95%       max");
                        println!(
                            "     {:>6.4}    {:>6.4}     {:>6.4}    {:>6.4}    {:>6.4}",
                            tq[0], tq[1], tq[2], tq[3], tq[4]
                        );
                    }
                }
            }

            // Cluster / DK header line
            if let Some(nc) = out.n_clust {
                let cv = eff_cluster_var.as_deref().unwrap_or(&panel_var);
                println!(
                    "                        (Std. err. adjusted for {} clusters in {cv})",
                    coef_table::fmt_int_commas(nc)
                );
            }
            let use_t = is_be || is_fe;
            let stat_name = if use_t { "t" } else { "z" };
            let eff_level_xr = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_xr / 100.0;
            let crit = if use_t {
                crate::regression::t_inv_two_sided(alpha, out.df_r as f64)
            } else {
                normal_inv_cdf(1.0 - alpha / 2.0)
            };
            println!("{}", "-".repeat(78));
            if let Some(lag) = out.hac_lag {
                let _ = lag;
                println!("{:>28}{:>10}", "", "DK robust");
            } else if out.n_clust.is_some() {
                println!("{:>28}{:>10}", "", "Robust");
            }
            println!(
                "{dep_name:>12}   {:>11} {:>10} {stat_name:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                format!("P>|{stat_name}|"),
                coef_table::fmt_level(eff_level_xr)
            );
            println!("{}", "-".repeat(78));

            if is_cre {
                println!("xit_vars");
                let mut lfv = String::new();
                for j in 0..k {
                    let (hdr, lbl) = format_term_label_for_table(ds_opt, &term_names[j], &mut lfv);
                    if let Some(h) = hdr {
                        println!("{h:>12}");
                    }
                    if out.omitted[j] {
                        print_omitted_row(&lbl);
                    } else {
                        let b = out.coefs[j];
                        let se = out.ses[j];
                        let st = if se > 0.0 { b / se } else { 0.0 };
                        let pv = 2.0 * (1.0 - crate::regression::normal_cdf(st.abs()));
                        print_coef_row(&lbl, b, se, st, pv, b - crit * se, b + crit * se);
                    }
                }
                let bc = out.coefs[k];
                let sec = out.ses[k];
                let stc = if sec > 0.0 { bc / sec } else { 0.0 };
                let pvc = 2.0 * (1.0 - crate::regression::normal_cdf(stc.abs()));
                print_coef_row("_cons", bc, sec, stc, pvc, bc - crit * sec, bc + crit * sec);
                println!("xt_means");
                lfv.clear();
                for j in 0..k {
                    let (hdr, lbl) = format_term_label_for_table(ds_opt, &term_names[j], &mut lfv);
                    if let Some(h) = hdr {
                        println!("{h:>12}");
                    }
                    if out.cre_mean_omitted[j] {
                        print_omitted_row(&lbl);
                    } else {
                        let idx = k + 1 + j;
                        let b = out.coefs[idx];
                        let se = out.ses[idx];
                        let st = if se > 0.0 { b / se } else { 0.0 };
                        let pv = 2.0 * (1.0 - crate::regression::normal_cdf(st.abs()));
                        print_coef_row(&lbl, b, se, st, pv, b - crit * se, b + crit * se);
                    }
                }
            } else {
                let mut lfv = String::new();
                let n_slope_rows = if is_mle && noconstant { k } else { k + 1 };
                for j in 0..n_slope_rows {
                    let rname = if j < k { &term_names[j] } else { "_cons" };
                    let (hdr, lbl) = format_term_label_for_table(ds_opt, rname, &mut lfv);
                    if let Some(h) = hdr {
                        println!("{h:>12}");
                    }
                    if out.omitted[j] {
                        print_omitted_row(&lbl);
                    } else {
                        let b = out.coefs[j];
                        let se = out.ses[j];
                        let st = if se > 0.0 { b / se } else { 0.0 };
                        let pv = if use_t {
                            crate::regression::t_two_sided_p(st.abs(), out.df_r as f64)
                        } else {
                            2.0 * (1.0 - crate::regression::normal_cdf(st.abs()))
                        };
                        print_coef_row(&lbl, b, se, st, pv, b - crit * se, b + crit * se);
                    }
                }
            }
            if is_mle {
                let su = out.sigma_u;
                let se_su = out.se_sigma_u.unwrap_or(0.0);
                let lsu_se = if su > 0.0 { se_su / su } else { 0.0 };
                let se = out.sigma_e;
                let se_se = out.se_sigma_e.unwrap_or(0.0);
                let lse_se = if se > 0.0 { se_se / se } else { 0.0 };
                let rho = out.rho;
                let se_rho = out.se_rho.unwrap_or(0.0);
                let (lo_r, hi_r) = if rho > 0.0 && rho < 1.0 && se_rho > 0.0 {
                    let z_rho = normal_inv_cdf(rho);
                    let phi = (-0.5 * z_rho * z_rho).exp() / (2.0 * std::f64::consts::PI).sqrt();
                    let se_z = if phi > 1e-12 { se_rho / phi } else { 0.0 };
                    (
                        crate::regression::normal_cdf(z_rho - crit * se_z),
                        crate::regression::normal_cdf(z_rho + crit * se_z),
                    )
                } else {
                    ((rho - crit * se_rho).max(0.0), (rho + crit * se_rho).min(1.0))
                };
                println!("{}", "-".repeat(78));
                println!(
                    "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                    "/sigma_u",
                    su,
                    se_su,
                    su * (-crit * lsu_se).exp(),
                    su * (crit * lsu_se).exp()
                );
                println!(
                    "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                    "/sigma_e",
                    se,
                    se_se,
                    se * (-crit * lse_se).exp(),
                    se * (crit * lse_se).exp()
                );
                println!(
                    "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                    "rho", rho, se_rho, lo_r, hi_r
                );
                println!("{}", "-".repeat(78));
                println!(
                    "LR test of sigma_u=0: chibar2(01) = {:.2}   Prob >= chibar2 = {:.3}",
                    out.chi2_c.unwrap_or(0.0),
                    out.p_c.unwrap_or(1.0)
                );
            } else if !is_be {
                println!("{}", "-".repeat(78));
                if !(is_fe && nosigmau) {
                    println!("{:>12}   {:>10.8}", "sigma_u", out.sigma_u);
                }
                println!("{:>12}   {:>10.8}", "sigma_e", out.sigma_e);
                if !(is_fe && nosigmau) {
                    println!(
                        "{:>12}   {:>10.8}   (fraction of variance due to u_i)",
                        "rho", out.rho
                    );
                }
                println!("{}", "-".repeat(78));
                if is_fe && out.f_f.is_some() {
                    println!(
                        "F test that all u_i=0: F({}, {}) = {:.2}   Prob > F = {:.4}",
                        if out.df_u > 0 { out.df_u } else { out.n_g.saturating_sub(1) },
                        out.df_r,
                        out.f_f.unwrap_or(0.0),
                        out.p_f.unwrap_or(f64::NAN)
                    );
                }
                if is_cre {
                    println!(
                        "Mundlak test (xt_means = 0): chi2({}) = {:.4}   Prob > chi2 = {:.4}",
                        out.df_mundlak.unwrap_or(0),
                        out.chi2_mundlak.unwrap_or(0.0),
                        out.p_mundlak.unwrap_or(f64::NAN)
                    );
                }
                if let Some(lag) = out.hac_lag {
                    let k_name = match dkraay_spec.map(|s| s.0).unwrap_or(HacKernel::Bartlett) {
                        HacKernel::Bartlett => "Bartlett",
                        HacKernel::Parzen => "Parzen",
                        HacKernel::QuadraticSpectral => "Quadratic spectral",
                    };
                    println!("Driscoll-Kraay VCE: {k_name} kernel with {lag} lags");
                    if dkraay_spec.is_some_and(|s| s.2) {
                        println!("Driscoll-Kraay lags: Chosen by Newey-West method");
                    }
                }
                if let Some((ref anames, _, ref alevels)) = abs_data {
                    println!();
                    println!("{:<20} {:>10}", "Absorbed variable", "Levels");
                    println!("{}", "-".repeat(32));
                    for (nm, &lv) in anames.iter().zip(alevels) {
                        println!("{nm:<20} {:>10}", coef_table::fmt_int_commas(lv));
                    }
                    println!("{}", "-".repeat(32));
                }
            } else {
                println!("{}", "-".repeat(78));
            }
        }

        // For `cre`, keep only first-eq terms in `FittedRegression.terms` for predict xb/stdp?
        // Actually `param_names` has length 2k+1 and `coefs` has 2k+1; store full coefs/vcov!
        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: param_names,
            terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant: is_cre || (is_mle && noconstant), // CRE keeps `noconstant: true`; other xtreg modes have _cons at coefs[k]
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: out.df_r,
            df_a: if out.df_a > 0 { Some(out.df_a) } else { None },
            absvar: abs_data.as_ref().map(|(n, _, _)| n.join(" ")),
            mss: 0.0,
            rss: 0.0,
            r2: out.r2,
            r2_a: if is_fe {
                let df_w = out.n_obs.saturating_sub(out.df_m + 1).max(1) as f64;
                1.0 - (1.0 - out.r2) * (out.n_obs.saturating_sub(1) as f64) / df_w
            } else if is_be && out.df_r > 0 && out.n_g > 1 {
                1.0 - (1.0 - out.r2) * ((out.n_g - 1) as f64) / (out.df_r as f64)
            } else {
                out.r2
            },
            rmse: out.rmse,
            f_stat: out.f_stat,
            ll: out.ll,
            ll_0: out.ll_0,
            chi2: out.chi2,
            r2_p: None,
            rank: out.rank,
            vce: store_vce,
            n_clust: out.n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        // Save the original RHS tokens for `estat mundlak`!
        let rhs_joined = rhs_tokens.join(" ");
        let mut ex = extra;
        ex.push(("__xt_rhs".to_string(), Cell::String(rhs_joined)));
        if let Some(ref cv) = eff_cluster_var {
            ex.push(("__xt_clust".to_string(), Cell::String(cv.clone())));
        }
        let abs_state = if is_fe && abs_data.is_some() && !out.absorbed_d.is_empty() {
            let n_total_rows = fitted.sample_mask.len();
            let mut panel_u = HashMap::new();
            let groups = group_indices(&pkeys);
            for (gid, (pk, _)) in groups.into_iter().enumerate() {
                if let Some(&ug) = out.panel_u.get(gid) {
                    panel_u.insert(pk, ug);
                }
            }
            let mut obs_d = vec![None; n_total_rows];
            for (i, &r) in est_rows.iter().enumerate() {
                if let Some(&dv) = out.absorbed_d.get(i) {
                    obs_d[r] = Some(dv);
                }
            }
            Some(crate::interpreter::XtAbsorbState { panel_u, obs_d })
        } else {
            None
        };
        let cmdline_xr = format!("xtreg {rest}");
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtreg", cmdline_xr, ex, Vec::new());
        });
        if let Some(st) = abs_state {
            self.last_xt_absorb = Some(st);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 1b. xttest0 (Breusch–Pagan LM test after xtreg, re)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xttest0(&mut self, quiet: bool) -> Result<(), String> {
        let mut reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let active_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
            .unwrap_or("");
        let active_model = self
            .e_results
            .get("model")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
            .unwrap_or("");
        if active_cmd != "xtreg" || active_model != "re" {
            return Err(rc_err(301, "xttest0 only valid after xtreg, re"));
        }
        let ivar = self
            .e_results
            .get("ivar")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .ok_or_else(|| rc_err(301, "xttest0 only valid after xtreg, re"))?;
        let xt_ts_ds = self.prepare_xt_ts_dataset_for_margins(&mut reg)?;
        let (var_y, lm, p_val, sigma_e, sigma_u, dep_name) = {
            let ds = xt_ts_ds
                .as_ref()
                .or(self.dataset.as_ref())
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&ivar)?;
            let mut y = Vec::new();
            let mut x = Vec::new();
            let mut pkeys = Vec::new();
            for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                if !in_s {
                    continue;
                }
                let Some(yv) = ds.rows[r][reg.depvar_col].as_number() else {
                    continue;
                };
                let Some(pk) = PanelKey::from_cell(&ds.rows[r][pcol]) else {
                    continue;
                };
                let mut xrow = Vec::with_capacity(reg.terms.len());
                let mut ok = true;
                for t in &reg.terms {
                    match t.eval(&ds.rows[r]) {
                        Some(v) => xrow.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                y.push(yv);
                x.push(xrow);
                pkeys.push(pk);
            }
            let (vy, l, p) = compute_xttest0(&y, &x, &pkeys);
            let se = self
                .e_results
                .get("sigma_e")
                .and_then(Cell::as_number)
                .unwrap_or(0.0);
            let su = self
                .e_results
                .get("sigma_u")
                .and_then(Cell::as_number)
                .unwrap_or(0.0);
            (vy, l, p, se, su, reg.depvar_name.clone())
        };

        self.r_results.clear();
        self.r_results.insert("lm".to_string(), Cell::Number(lm));
        self.r_results.insert("df".to_string(), Cell::Number(1.0));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));

        if !quiet {
            println!("Breusch and Pagan Lagrangian multiplier test for random effects");
            println!();
            println!("{dep_name}[{ivar},t] = Xb + u[{ivar}] + e[{ivar},t]");
            println!();
            println!("Estimated results:");
            println!("                  Var     sd = sqrt(Var)");
            println!("   {dep_name:>10}   {var_y:>10.7}   {:>10.7}", var_y.sqrt());
            println!("            e   {:>10.7}   {:>10.7}", sigma_e * sigma_e, sigma_e);
            println!("            u   {:>10.7}   {:>10.7}", sigma_u * sigma_u, sigma_u);
            println!();
            println!("Test: Var(u) = 0");
            println!("                   chibar2(01) = {:.2}", lm);
            println!("                Prob > chibar2 = {:.4}", p_val);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 1c. estat mundlak
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_estat_mundlak(
        &mut self,
        _rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let mut reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let active_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
            .unwrap_or("");
        let active_model = self
            .e_results
            .get("model")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
            .unwrap_or("");
        if active_cmd != "xtreg" || !matches!(active_model, "re" | "cre" | "fe") {
            return Err(rc_err(321, "estat mundlak not valid after this estimation command"));
        }
        let absvar_nonempty = self
            .e_results
            .get("absvar")
            .and_then(|c| if let Cell::String(s) = c { Some(!s.trim().is_empty()) } else { None })
            .unwrap_or(false);
        if absvar_nonempty {
            return Err(rc_err(321, "estat mundlak not allowed with absorb()"));
        }
        let active_vce = self
            .e_results
            .get("vce")
            .and_then(|c| if let Cell::String(s) = c { Some(s.to_ascii_lowercase()) } else { None })
            .unwrap_or_default();
        if matches!(active_vce.as_str(), "dkraay" | "hc2" | "hc3") {
            return Err(rc_err(321, "estat mundlak not allowed with this VCE"));
        }
        let use_sa = self.e_results.contains_key("sa");
        let ivar = self
            .e_results
            .get("ivar")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .ok_or_else(|| rc_err(301, "estat mundlak only valid after xtreg"))?;
        let xt_ts_ds = self.prepare_xt_ts_dataset_for_margins(&mut reg)?;
        let cvar = self.e_results.get("__xt_clust").and_then(|c| match c {
            Cell::String(s) => Some(s.clone()),
            _ => None,
        });
        let (chi2_m, df_m, p_m, n_clust) = {
            let ds = xt_ts_ds
                .as_ref()
                .or(self.dataset.as_ref())
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&ivar)?;
            let ccol = match &cvar {
                Some(cv) => Some(ds.column_index(cv)?),
                None => None,
            };
            let mut y = Vec::new();
            let mut x = Vec::new();
            let mut pkeys = Vec::new();
            let mut ckeys = Vec::new();
            for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                if !in_s {
                    continue;
                }
                let Some(yv) = ds.rows[r][reg.depvar_col].as_number() else {
                    continue;
                };
                let Some(pk) = PanelKey::from_cell(&ds.rows[r][pcol]) else {
                    continue;
                };
                let ck = if let Some(cc) = ccol {
                    let Some(k) = PanelKey::from_cell(&ds.rows[r][cc]) else {
                        continue;
                    };
                    k
                } else {
                    pk.clone()
                };
                let mut xrow = Vec::with_capacity(reg.terms.len());
                let mut ok = true;
                for t in &reg.terms {
                    match t.eval(&ds.rows[r]) {
                        Some(v) => xrow.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                y.push(yv);
                x.push(xrow);
                pkeys.push(pk);
                ckeys.push(ck);
            }
            let ck_opt = if cvar.is_some() {
                Some(ckeys.as_slice())
            } else {
                None
            };
            let cre = fit_xtreg_cre_engine(&y, &x, &pkeys, use_sa, ck_opt)?;
            (
                cre.chi2_mundlak.unwrap_or(0.0),
                cre.df_mundlak.unwrap_or(0),
                cre.p_mundlak.unwrap_or(f64::NAN),
                cre.n_clust,
            )
        };

        self.r_results.clear();
        self.r_results
            .insert("chi2_mundlak".to_string(), Cell::Number(chi2_m));
        self.r_results
            .insert("df_mundlak".to_string(), Cell::Number(df_m as f64));
        self.r_results
            .insert("p_mundlak".to_string(), Cell::Number(p_m));
        if let Some(nc) = n_clust {
            self.r_results
                .insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if let Some(ref cv) = cvar {
            self.r_results
                .insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        if !quiet {
            println!("Mundlak specification test");
            println!("H0: Covariates are uncorrelated with unobserved panel-level effects");
            println!();
            println!("    chi2({df_m}) = {chi2_m:.2}");
            println!("  Prob > chi2 = {p_m:.4}");
            println!();
            println!("Notes: Fixed effects and correlated random effects are");
            println!("       consistent under H0 and Ha.");
            println!("       Random effects are efficient under H0.");
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Replay & option-validation helpers for linear [XT] commands
    // -----------------------------------------------------------------------

    fn parse_xtgls_panels(raw: &str) -> Result<XtglsPanelsMode, String> {
        let s = raw.trim().to_ascii_lowercase();
        if matches!(s.as_str(), "i" | "ii" | "iid") {
            Ok(XtglsPanelsMode::Iid)
        } else if !s.is_empty() && "heteroskedastic".starts_with(&s) {
            Ok(XtglsPanelsMode::Heteroskedastic)
        } else if !s.is_empty() && "correlated".starts_with(&s) {
            Ok(XtglsPanelsMode::Correlated)
        } else {
            Err(rc_err(198, format!("invalid panels({raw})")))
        }
    }

    fn parse_xtgls_corr(raw: &str) -> Result<XtglsCorrMode, String> {
        let s = raw.trim().to_ascii_lowercase();
        if !s.is_empty() && "independent".starts_with(&s) {
            Ok(XtglsCorrMode::Independent)
        } else if matches!(s.as_str(), "a" | "ar" | "ar1") {
            Ok(XtglsCorrMode::Ar1)
        } else if !s.is_empty() && "psar1".starts_with(&s) {
            Ok(XtglsCorrMode::Psar1)
        } else if !s.is_empty() && "unstructured".starts_with(&s) {
            Ok(XtglsCorrMode::Unstructured)
        } else {
            Err(rc_err(198, format!("invalid corr({raw})")))
        }
    }

    fn parse_xtpcse_corr(raw: &str) -> Result<XtglsCorrMode, String> {
        let s = raw.trim().to_ascii_lowercase();
        if !s.is_empty() && "independent".starts_with(&s) {
            Ok(XtglsCorrMode::Independent)
        } else if matches!(s.as_str(), "a" | "ar" | "ar1") {
            Ok(XtglsCorrMode::Ar1)
        } else if !s.is_empty() && "psar1".starts_with(&s) {
            Ok(XtglsCorrMode::Psar1)
        } else {
            Err(rc_err(198, format!("invalid correlation({raw})")))
        }
    }

    fn parse_xtgls_rhotype(raw: &str) -> Result<String, String> {
        let s = raw.trim().to_ascii_lowercase();
        if !s.is_empty() && "regress".starts_with(&s) {
            Ok("regress".to_string())
        } else if s == "dw" {
            Ok("dw".to_string())
        } else if !s.is_empty() && "freg".starts_with(&s) {
            Ok("freg".to_string())
        } else if !s.is_empty() && "nagar".starts_with(&s) {
            Ok("nagar".to_string())
        } else if s.len() >= 2 && "theil".starts_with(&s) {
            Ok("theil".to_string())
        } else if s.len() >= 2 && "tscorr".starts_with(&s) {
            Ok("tscorr".to_string())
        } else {
            Err(rc_err(198, format!("invalid rhotype({raw})")))
        }
    }

    fn parse_xtpcse_rhotype(raw: &str) -> Result<String, String> {
        let s = raw.trim().to_ascii_lowercase();
        if !s.is_empty() && "regress".starts_with(&s) {
            Ok("regress".to_string())
        } else if s == "dw" {
            Ok("dw".to_string())
        } else if !s.is_empty() && "freg".starts_with(&s) {
            Ok("freg".to_string())
        } else if s.len() >= 2 && "tscorr".starts_with(&s) {
            Ok("tscorr".to_string())
        } else {
            Err(rc_err(198, format!("invalid rhotype({raw})")))
        }
    }

    fn parse_xtregar_rhotype(raw: &str) -> Result<String, String> {
        let s = raw.trim().to_ascii_lowercase();
        if s == "dw" {
            Ok("dw".to_string())
        } else if !s.is_empty() && "regress".starts_with(&s) {
            Ok("regress".to_string())
        } else if !s.is_empty() && "freg".starts_with(&s) {
            Ok("freg".to_string())
        } else if s.len() >= 2 && "tscorr".starts_with(&s) {
            Ok("tscorr".to_string())
        } else if s.len() >= 2 && "theil".starts_with(&s) {
            Ok("theil".to_string())
        } else if !s.is_empty() && "nagar".starts_with(&s) {
            Ok("nagar".to_string())
        } else if !s.is_empty() && "onestep".starts_with(&s) {
            Ok("onestep".to_string())
        } else {
            Err(rc_err(198, format!("invalid rhotype({raw})")))
        }
    }

    fn replay_xt_linear_table(
        &mut self,
        expected_cmd: &str,
        default_title: &str,
        level_opt: Option<f64>,
        quiet: bool,
    ) -> Result<(), String> {
        let active_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
            .unwrap_or("");
        if active_cmd != expected_cmd {
            return Err(rc_err(301, "last estimates not found"));
        }
        let (pnames, coefs, ses) = if let Some(b_mat) = self.e_matrices.get("b") {
            let k = b_mat.cols;
            let pnames: Vec<String> = (0..k)
                .map(|j| {
                    let eq = b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
                    let nm = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
                    if !eq.is_empty() && eq != "_" {
                        format!("{eq}:{nm}")
                    } else {
                        nm.to_string()
                    }
                })
                .collect();
            let coefs = b_mat.data.clone();
            let ses: Vec<f64> = if let Some(v_mat) = self.e_matrices.get("V") {
                (0..k)
                    .map(|j| v_mat.data.get(j * k + j).copied().unwrap_or(0.0).max(0.0).sqrt())
                    .collect()
            } else {
                vec![0.0; k]
            };
            (pnames, coefs, ses)
        } else if let Some(reg) = self.last_regression.as_ref() {
            (reg.param_names(), reg.coefs.clone(), reg.ses.clone())
        } else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let eff_level = level_opt.unwrap_or(self.level);
        let model_str = self
            .e_results
            .get("model")
            .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
            .unwrap_or("");
        let df_r = self
            .e_results
            .get("df_r")
            .and_then(Cell::as_number)
            .map(|v| v.max(0.0) as usize)
            .unwrap_or(0);
        let is_small = matches!(
            self.e_results.get("small"),
            Some(Cell::String(s)) if s == "small"
        );
        let use_t = df_r > 0 && (is_small || (expected_cmd == "xtregar" && model_str == "fe"));
        let alpha = 1.0 - eff_level / 100.0;
        let crit = if use_t {
            crate::regression::t_inv_cdf(1.0 - alpha / 2.0, df_r as f64)
        } else {
            normal_inv_cdf(1.0 - alpha / 2.0)
        };
        let k = pnames.len();
        let mut tdata = vec![0.0_f64; 9 * k];
        for j in 0..k {
            let b = coefs[j];
            let se = ses[j];
            let stat = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
            let pv = if !stat.is_finite() {
                f64::NAN
            } else if use_t {
                crate::regression::t_two_sided_p(stat.abs(), df_r as f64)
            } else {
                2.0 * (1.0 - crate::regression::normal_cdf(stat.abs()))
            };
            tdata[j] = b;
            tdata[k + j] = se;
            tdata[2 * k + j] = stat;
            tdata[3 * k + j] = pv;
            tdata[4 * k + j] = b - crit * se;
            tdata[5 * k + j] = b + crit * se;
            tdata[6 * k + j] = if use_t { df_r as f64 } else { f64::NAN };
            tdata[7 * k + j] = crit;
            tdata[8 * k + j] = 0.0;
        }
        let mut r_table = StataMatrix::new(9, k, tdata);
        r_table.row_names = vec!["b", "se", if use_t { "t" } else { "z" }, "pvalue", "ll", "ul", "df", "crit", "eform"]
            .into_iter()
            .map(String::from)
            .collect();
        r_table.col_names = pnames.clone();
        self.r_results.insert("level".to_string(), Cell::Number(eff_level));
        self.r_matrices.insert("table".to_string(), r_table);
        if !quiet {
            let title = self
                .e_results
                .get("title")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .filter(|s| !s.is_empty())
                .unwrap_or(default_title);
            let n_obs = self
                .e_results
                .get("N")
                .and_then(Cell::as_number)
                .map(|v| v.max(0.0) as usize)
                .unwrap_or(0);
            let dep_name = self
                .e_results
                .get("depvar")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            println!(
                "{title:<48}Number of obs     = {:>10}",
                coef_table::fmt_int_commas(n_obs)
            );
            if let Some(n_g) = self.e_results.get("N_g").and_then(Cell::as_number) {
                let ivar = self
                    .e_results
                    .get("ivar")
                    .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                    .unwrap_or("");
                println!(
                    "{:<48}Number of groups  = {:>10}",
                    format!("Group variable: {ivar}"),
                    coef_table::fmt_int_commas(n_g.max(0.0) as usize)
                );
            }
            if let (Some(g_min), Some(g_avg), Some(g_max)) = (
                self.e_results.get("g_min").and_then(Cell::as_number),
                self.e_results.get("g_avg").and_then(Cell::as_number),
                self.e_results.get("g_max").and_then(Cell::as_number),
            ) {
                println!("{:<48}Obs per group:", "");
                println!("{:<48}              min = {:>10}", "", coef_table::fmt_int_commas(g_min.round() as usize));
                println!("{:<48}              avg = {:>10.1}", "", g_avg);
                println!("{:<48}              max = {:>10}", "", coef_table::fmt_int_commas(g_max.round() as usize));
            }
            if let Some(chi2_v) = self.e_results.get("chi2").and_then(Cell::as_number) {
                let df_m = self.e_results.get("df_m").and_then(Cell::as_number).unwrap_or(0.0).round() as usize;
                let pv = self.e_results.get("p").and_then(Cell::as_number).unwrap_or(f64::NAN);
                println!("{:<48}Wald chi2({})      = {:>10.2}", "", df_m, chi2_v);
                println!("{:<48}Prob > chi2       = {:>10.4}", "", pv);
            } else if let Some(f_v) = self.e_results.get("F").and_then(Cell::as_number) {
                let df_m = self.e_results.get("df_m").and_then(Cell::as_number).unwrap_or(0.0).round() as usize;
                let pv = self.e_results.get("p").and_then(Cell::as_number).unwrap_or(f64::NAN);
                println!("{:<48}F({df_m}, {df_r})       = {:>10.2}", "", f_v);
                println!("{:<48}Prob > F          = {:>10.4}", "", pv);
            }
            if let Some(vt) = self
                .e_results
                .get("vcetype")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .filter(|s| !s.is_empty())
            {
                println!("{:>24}   {vt}", "");
            }
            let st_lbl = if use_t { "t" } else { "z" };
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name:>12}   {:>11} {:>10} {st_lbl:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                format!("P>|{st_lbl}|"),
                coef_table::fmt_level(eff_level)
            );
            println!("{}", "-".repeat(78));
            for j in 0..k {
                let b = coefs[j];
                let se = ses[j];
                let st = if se > 0.0 && se.is_finite() { b / se } else { 0.0 };
                let pv = if !st.is_finite() {
                    f64::NAN
                } else if use_t {
                    crate::regression::t_two_sided_p(st.abs(), df_r as f64)
                } else {
                    2.0 * (1.0 - crate::regression::normal_cdf(st.abs()))
                };
                print_coef_row(&pnames[j], b, se, st, pv, b - crit * se, b + crit * se);
            }
            println!("{}", "-".repeat(78));
            if let Some(rho_ar) = self.e_results.get("rho_ar").and_then(Cell::as_number) {
                println!("      rho_ar | {:>11}", coef_table::fmt_g(rho_ar, 10));
            }
            if let (Some(su), Some(se_u), Some(rho)) = (
                self.e_results.get("sigma_u").and_then(Cell::as_number),
                self.e_results.get("sigma_e").and_then(Cell::as_number),
                self.e_results.get("rho").and_then(Cell::as_number),
            ) {
                println!("     sigma_u | {:>11}", coef_table::fmt_g(su, 10));
                println!("     sigma_e | {:>11}", coef_table::fmt_g(se_u, 10));
                println!("         rho | {:>11}", coef_table::fmt_g(rho, 10));
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 2. xtregar
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtregar_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut is_re_flag = false;
        let mut lbi = false;
        let mut twostep = false;
        let mut rhotype = "dw".to_string();
        let mut rhotype_set = false;
        let mut rhof: Option<f64> = None;
        let mut panel_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "fe" {
                is_fe = true;
            } else if low == "re" {
                is_re_flag = true;
            } else if low == "lbi" {
                lbi = true;
            } else if low == "twostep" {
                twostep = true;
            } else if low == "nolog" {
                // accepted
            } else if let Some(inner) = parse_paren_option(&opt, &["rhotype", "rho"]) {
                rhotype = Self::parse_xtregar_rhotype(&inner)?;
                rhotype_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rhof"]) {
                rhof = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid rhof({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtregar", false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if is_fe || is_re_flag || lbi || twostep || rhotype_set || rhof.is_some() || panel_opt.is_some() {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let title = if matches!(self.e_results.get("model"), Some(Cell::String(s)) if s == "fe") {
                "FE (within) regression with AR(1) disturbances"
            } else {
                "RE GLS regression with AR(1) disturbances"
            };
            return self.replay_xt_linear_table("xtregar", title, level_opt, quiet);
        }
        let panel_var_opt = self.resolve_xt_panel_var(panel_opt.as_deref()).ok();
        let time_var_opt = self.resolve_xt_time_var(None);
        let (panel_var, time_var) = match (panel_var_opt, time_var_opt) {
            (Some(pv), Some(tv)) => (pv, tv),
            _ => return Err(rc_err(459, "must specify panelvar and timevar; use xtset")),
        };
        let delta = self.resolve_xt_delta();
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtregar requires a dependent variable"));
        };

        let (
            dep_col,
            dep_name,
            term_names,
            terms,
            est_rows_in,
            mut sample_mask,
            y,
            x,
            pkeys,
            tvals,
            _,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            extract_xt_design(
                ds,
                depvar,
                rhs_tokens,
                &panel_var,
                Some(&time_var),
                None,
                &mask,
                true,
            )?
        };
        let out = fit_xtregar_engine(
            &y,
            &x,
            &pkeys,
            &tvals,
            delta,
            is_fe,
            &rhotype,
            rhof,
            lbi,
            twostep,
        )?;
        // Update sample_mask to match FE dropped first obs
        if is_fe {
            sample_mask.fill(false);
            for &idx in &out.est_rows {
                sample_mask[est_rows_in[idx]] = true;
            }
        }
        let mut pnames = term_names.clone();
        pnames.push("_cons".to_string());

        let mut extra = vec![
            ("model".to_string(), Cell::String(out.model.to_string())),
            ("rhotype".to_string(), Cell::String(out.rhotype.clone())),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("tvar".to_string(), Cell::String(time_var.clone())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("Tcon".to_string(), Cell::Number(if out.t_con { 1.0 } else { 0.0 })),
            ("df_a".to_string(), Cell::Number(out.df_a as f64)),
            ("r2_w".to_string(), Cell::Number(out.r2_w)),
            ("r2_b".to_string(), Cell::Number(out.r2_b)),
            ("r2_o".to_string(), Cell::Number(out.r2_o)),
            ("corr".to_string(), Cell::Number(out.corr)),
            ("rho_ar".to_string(), Cell::Number(out.rho_ar)),
            ("sigma_u".to_string(), Cell::Number(out.sigma_u)),
            ("sigma_e".to_string(), Cell::Number(out.sigma_e)),
            ("rho_fov".to_string(), Cell::Number(out.rho_fov)),
            ("p".to_string(), Cell::Number(out.p)),
        ];
        if let Some(f) = out.f_stat {
            extra.push(("F".to_string(), Cell::Number(f)));
        }
        if let Some(ff) = out.f_f {
            extra.push(("F_f".to_string(), Cell::Number(ff)));
        }
        if let Some(pf) = out.p_f {
            extra.push(("p_f".to_string(), Cell::Number(pf)));
        }
        if let Some(c) = out.chi2 {
            extra.push(("chi2".to_string(), Cell::Number(c)));
            extra.push(("chi2type".to_string(), Cell::String("Wald".to_string())));
        }
        if !is_fe {
            extra.push(("thta_min".to_string(), Cell::Number(out.thta_min)));
            extra.push(("thta_max".to_string(), Cell::Number(out.thta_max)));
        }
        if let Some(d1) = out.d1 {
            extra.push(("d1".to_string(), Cell::Number(d1)));
            extra.push(("dw".to_string(), Cell::String("lbi".to_string())));
        }
        if let Some(lv) = out.lbi {
            extra.push(("LBI".to_string(), Cell::Number(lv)));
        }

        if !quiet {
            if is_fe {
                self.print_xt_r2_header(
                    "FE (within) regression with AR(1) disturbances",
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &format!("F({}, {})", out.df_m, out.df_r),
                    out.f_stat.unwrap_or(0.0),
                    &format!("corr(u_i, Xb) = {:>6.4}", out.corr),
                    out.p,
                );
            } else {
                self.print_xt_r2_header(
                    "RE GLS regression with AR(1) disturbances",
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &format!("Wald chi2({})", out.df_m),
                    out.chi2.unwrap_or(0.0),
                    "corr(u_i, Xb) = 0 (assumed)",
                    out.p,
                );
            }
            let eff_level_ar = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_ar / 100.0;
            let crit = if is_fe {
                crate::regression::t_inv_two_sided(alpha, out.df_r as f64)
            } else {
                normal_inv_cdf(1.0 - alpha / 2.0)
            };
            let st_lbl = if is_fe { "t" } else { "z" };
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name:>12}   {:>11} {:>10} {st_lbl:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                format!("P>|{st_lbl}|"),
                coef_table::fmt_level(eff_level_ar)
            );
            println!("{}", "-".repeat(78));
            let k = terms.len();
            for j in 0..=k {
                let lbl = if j < k { &term_names[j] } else { "_cons" };
                let b = out.coefs[j];
                let se = out.ses[j];
                let st = if se > 0.0 { b / se } else { 0.0 };
                let pv = if is_fe {
                    crate::regression::t_two_sided_p(st.abs(), out.df_r as f64)
                } else {
                    2.0 * (1.0 - crate::regression::normal_cdf(st.abs()))
                };
                print_coef_row(lbl, b, se, st, pv, b - crit * se, b + crit * se);
            }
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>10.8}", "rho_ar", out.rho_ar);
            println!("{:>12}   {:>10.8}", "sigma_u", out.sigma_u);
            println!("{:>12}   {:>10.8}", "sigma_e", out.sigma_e);
            println!(
                "{:>12}   {:>10.8}   (fraction of variance due to u_i)",
                "rho_fov", out.rho_fov
            );
            if !is_fe && (out.thta_min - out.thta_max).abs() < 1e-8 && out.thta_min.is_finite() {
                println!("{:>12}   {:>10.8}", "theta", out.thta_min);
            }
            println!("{}", "-".repeat(78));
            if is_fe {
                println!(
                    "F test that all u_i=0: F({}, {}) = {:.2}   Prob > F = {:.4}",
                    out.n_g.saturating_sub(1),
                    out.df_r,
                    out.f_f.unwrap_or(0.0),
                    out.p_f.unwrap_or(f64::NAN)
                );
            }
            if let (Some(d1), Some(lv)) = (out.d1, out.lbi) {
                let d1_s = format!("{d1:.8}");
                let d1_fmt = if let Some(rest) = d1_s.strip_prefix("0.") {
                    format!(".{rest}")
                } else if let Some(rest) = d1_s.strip_prefix("-0.") {
                    format!("-.{rest}")
                } else {
                    d1_s
                };
                println!("Modified Bhargava et al. Durbin-Watson = {d1_fmt}");
                println!("Baltagi-Wu LBI = {lv:.7}");
            }
        }

        let fe_ll = if is_fe && out.n_obs > 0 && out.sigma_e > 0.0 && out.df_r > 0 {
            let nf = out.n_obs as f64;
            let rss_fe = out.sigma_e * out.sigma_e * (out.df_r as f64);
            let ll_v = -0.5 * nf * (1.0 + (2.0 * std::f64::consts::PI).ln() + (rss_fe / nf).ln());
            extra.push(("ll".to_string(), Cell::Number(ll_v)));
            Some(ll_v)
        } else {
            None
        };

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: pnames,
            terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant: false,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: out.df_r,
            df_a: if out.df_a > 0 { Some(out.df_a) } else { None },
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: out.r2_w,
            r2_a: out.r2_w,
            rmse: out.sigma_e,
            f_stat: out.f_stat,
            ll: fe_ll,
            ll_0: None,
            chi2: out.chi2,
            r2_p: None,
            rank: terms_len_plus_1(out.df_m),
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtregar", format!("xtregar {rest}"), extra, Vec::new());
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 3. xtgls
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtgls_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut panels_mode = XtglsPanelsMode::Iid;
        let mut panels_set = false;
        let mut corr_mode = XtglsCorrMode::Independent;
        let mut corr_set = false;
        let mut igls = false;
        let mut nmk = false;
        let mut force = false;
        let mut noconstant = false;
        let mut rhotype = "regress".to_string();
        let mut rhotype_set = false;
        let mut max_iter = 16000usize;
        let mut iter_set = false;
        let mut tol = 1e-7_f64;
        let mut tol_set = false;
        let mut panel_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "igls" {
                igls = true;
            } else if low == "nmk" {
                nmk = true;
            } else if low == "noconstant" || low == "nocons" || low == "nocon" {
                noconstant = true;
            } else if low == "force" {
                force = true;
            } else if low == "nolog" {
            } else if let Some(inner) = parse_paren_option(&opt, &["panels", "p"]) {
                panels_mode = Self::parse_xtgls_panels(&inner)?;
                panels_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["corr", "c"]) {
                corr_mode = Self::parse_xtgls_corr(&inner)?;
                corr_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rhotype", "rho"]) {
                rhotype = Self::parse_xtgls_rhotype(&inner)?;
                rhotype_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
                let it = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?;
                if it == 0 {
                    return Err(rc_err(198, "iterate() must be positive"));
                }
                max_iter = it;
                iter_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
                let tv = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid tolerance({inner})")))?;
                if !tv.is_finite() || tv <= 0.0 {
                    return Err(rc_err(198, "tolerance() must be positive"));
                }
                tol = tv;
                tol_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtgls", false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if igls || nmk || noconstant || force || panels_set || corr_set || rhotype_set || iter_set || tol_set || panel_opt.is_some() {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            return self.replay_xt_linear_table(
                "xtgls",
                "Cross-sectional time-series FGLS regression",
                level_opt,
                quiet,
            );
        }
        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self.resolve_xt_time_var(None);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtgls requires a dependent variable"));
        };

        let (dep_col, dep_name, term_names, terms, _, sample_mask, y, mut x, pkeys, tvals, _) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            extract_xt_design(
                ds,
                depvar,
                rhs_tokens,
                &panel_var,
                time_var.as_deref(),
                None,
                &mask,
                false,
            )?
        };
        if !noconstant {
            for row in &mut x {
                row.push(1.0);
            }
        }
        let tv_opt = if time_var.is_some() {
            Some(tvals.as_slice())
        } else {
            None
        };
        let delta = self.resolve_xt_delta();
        let out = fit_xtgls_engine(
            &y,
            &x,
            &pkeys,
            tv_opt,
            panels_mode,
            corr_mode,
            igls,
            nmk,
            &rhotype,
            noconstant,
            max_iter,
            tol,
            delta,
            force,
        )?;
        let mut pnames = term_names.clone();
        if !noconstant {
            pnames.push("_cons".to_string());
        }
        let vt_str = match panels_mode {
            XtglsPanelsMode::Iid => "iid",
            XtglsPanelsMode::Heteroskedastic => "heteroskedastic",
            XtglsPanelsMode::Correlated => "correlated",
        };
        let corr_out_str = match corr_mode {
            XtglsCorrMode::Independent => "independent",
            XtglsCorrMode::Ar1 => "ar1",
            XtglsCorrMode::Psar1 => "psar1",
            XtglsCorrMode::Unstructured => "unstructured",
        };

        // Build e(Sigma) (and e(Sigma_u) for corr(unstructured))
        let mut sig_data = Vec::with_capacity(out.n_g * out.n_g);
        for row in &out.sigma {
            sig_data.extend_from_slice(row);
        }
        let sig_names: Vec<String> = (1..=out.n_g)
            .map(|i| if i == 1 { "_ee".to_string() } else { format!("_ee{i}") })
            .collect();
        let mut extra_mats = vec![(
            "Sigma".to_string(),
            make_stata_matrix(
                out.n_g,
                out.n_g,
                sig_data,
                sig_names.clone(),
                sig_names,
                vec![String::new(); out.n_g],
                vec![String::new(); out.n_g],
            ),
        )];
        if let Some(ref su) = out.sigma_u {
            let td = su.len();
            let mut d = Vec::with_capacity(td * td);
            for r in su {
                d.extend_from_slice(r);
            }
            let nms: Vec<String> = (1..=td).map(|i| format!("t{i}")).collect();
            extra_mats.push((
                "Sigma_u".to_string(),
                make_stata_matrix(
                    td,
                    td,
                    d,
                    nms.clone(),
                    nms,
                    vec![String::new(); td],
                    vec![String::new(); td],
                ),
            ));
        }

        let mut extra = vec![
            ("vt".to_string(), Cell::String(vt_str.to_string())),
            ("corr".to_string(), Cell::String(corr_out_str.to_string())),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("N_t".to_string(), Cell::Number(out.n_t as f64)),
            ("n_cv".to_string(), Cell::Number(out.n_cv as f64)),
            ("n_cr".to_string(), Cell::Number(out.n_cr as f64)),
            ("n_cf".to_string(), Cell::Number(out.n_cf as f64)),
            ("df_m".to_string(), Cell::Number(out.df_m as f64)),
            ("chi2".to_string(), Cell::Number(out.chi2)),
            ("p".to_string(), Cell::Number(out.p)),
            ("chi2type".to_string(), Cell::String("Wald".to_string())),
        ];
        if let Some(ref tv) = time_var {
            extra.push(("tvar".to_string(), Cell::String(tv.clone())));
        }
        if let Some(ll) = out.ll {
            extra.push(("ll".to_string(), Cell::Number(ll)));
        }
        if let Some(r) = out.rho {
            extra.push(("rho".to_string(), Cell::Number(r)));
        }

        if !quiet {
            if igls {
                for (i, t) in out.iter_tols.iter().enumerate() {
                    println!("Iteration {}:  Tolerance = {t:.7e}", i + 1);
                }
            }
            println!();
            println!("Cross-sectional time-series FGLS regression");
            println!();
            let p_desc = match panels_mode {
                XtglsPanelsMode::Iid => "homoskedastic",
                XtglsPanelsMode::Heteroskedastic => "heteroskedastic",
                XtglsPanelsMode::Correlated => "heteroskedastic with cross-sectional correlation",
            };
            let c_desc = match corr_mode {
                XtglsCorrMode::Independent => "no autocorrelation".to_string(),
                XtglsCorrMode::Ar1 => format!(
                    "common AR(1) coefficient for all panels  ({:.4})",
                    out.rho.unwrap_or(0.0)
                ),
                XtglsCorrMode::Psar1 => "panel-specific AR(1)".to_string(),
                XtglsCorrMode::Unstructured => "unstructured".to_string(),
            };
            println!("Coefficients:  generalized least squares");
            println!("Panels:        {p_desc}");
            println!("Correlation:   {c_desc}");
            println!();
            println!(
                "Estimated covariances      = {:>9}          Number of obs     = {:>9}",
                out.n_cv, out.n_obs
            );
            println!(
                "Estimated autocorrelations = {:>9}          Number of groups  = {:>9}",
                out.n_cr, out.n_g
            );
            println!(
                "Estimated coefficients     = {:>9}          Time periods      = {:>9}",
                out.n_cf, out.n_t
            );
            println!(
                "                                                Wald chi2({})      = {:>9.2}",
                out.df_m, out.chi2
            );
            if let Some(ll) = out.ll {
                println!(
                    "Log likelihood             = {:<18.4} Prob > chi2       = {:>9.4}",
                    ll, out.p
                );
            } else {
                println!(
                    "                                                Prob > chi2       = {:>9.4}",
                    out.p
                );
            }
            let eff_level_gl = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_gl / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                "z",
                "P>|z|",
                coef_table::fmt_level(eff_level_gl)
            );
            println!("{}", "-".repeat(78));
            for j in 0..pnames.len() {
                let b = out.coefs[j];
                let se = out.ses[j];
                let z = if se > 0.0 { b / se } else { 0.0 };
                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                print_coef_row(&pnames[j], b, se, z, pv, b - crit * se, b + crit * se);
            }
            println!("{}", "-".repeat(78));
        }

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: pnames,
            terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: out.ll,
            ll_0: None,
            chi2: Some(out.chi2),
            r2_p: None,
            rank: out.n_cf,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtgls", format!("xtgls {rest}"), extra, extra_mats);
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 4. xtpcse
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtpcse(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut panels_mode = XtglsPanelsMode::Correlated;
        let mut hetonly_flag = false;
        let mut ind_flag = false;
        let mut corr_mode = XtglsCorrMode::Independent;
        let mut corr_set = false;
        let mut corr_str = "independent".to_string();
        let mut panels_str = "correlated".to_string();
        let mut pairwise = false;
        let mut casewise_flag = false;
        let mut nmk = false;
        let mut np1 = false;
        let mut force = false;
        let mut noconstant = false;
        let mut rhotype = "regress".to_string();
        let mut rhotype_set = false;
        let mut panel_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "hetonly" || low == "het" {
                panels_mode = XtglsPanelsMode::Heteroskedastic;
                panels_str = "heteroskedastic".to_string();
                hetonly_flag = true;
            } else if low == "independent" || low == "ind" {
                panels_mode = XtglsPanelsMode::Iid;
                panels_str = "independent".to_string();
                ind_flag = true;
            } else if low == "pairwise" {
                pairwise = true;
            } else if low == "casewise" {
                pairwise = false;
                casewise_flag = true;
            } else if low == "nmk" {
                nmk = true;
            } else if low == "np1" {
                np1 = true;
            } else if low == "force" {
                force = true;
            } else if low == "noconstant" || low == "nocons" || low == "nocon" {
                noconstant = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["correlation", "corr", "c"]) {
                corr_mode = Self::parse_xtpcse_corr(&inner)?;
                corr_str = match corr_mode {
                    XtglsCorrMode::Psar1 => "psar1".to_string(),
                    XtglsCorrMode::Ar1 => "ar1".to_string(),
                    _ => "independent".to_string(),
                };
                corr_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rhotype", "rho"]) {
                rhotype = Self::parse_xtpcse_rhotype(&inner)?;
                rhotype_set = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtpcse", false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if hetonly_flag || ind_flag || pairwise || casewise_flag || nmk || np1 || force || noconstant || corr_set || rhotype_set || panel_opt.is_some() {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            return self.replay_xt_linear_table(
                "xtpcse",
                "Linear regression, correlated panels corrected standard errors (PCSEs)",
                level_opt,
                quiet,
            );
        }
        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self
            .resolve_xt_time_var(None)
            .ok_or_else(|| rc_err(459, "must xtset panelvar timevar before xtpcse"))?;
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtpcse requires a dependent variable"));
        };
        let (dep_col, dep_name, term_names, terms, _, sample_mask, y, mut x, pkeys, tvals, _) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            extract_xt_design(
                ds,
                depvar,
                rhs_tokens,
                &panel_var,
                Some(&time_var),
                None,
                &mask,
                true,
            )?
        };
        if !noconstant {
            for row in &mut x {
                row.push(1.0);
            }
        }
        let delta = self.resolve_xt_delta();
        let out = fit_xtpcse_engine(
            &y,
            &x,
            &pkeys,
            &tvals,
            panels_mode,
            corr_mode,
            pairwise,
            nmk,
            np1,
            &rhotype,
            noconstant,
            delta,
            force,
        )?;
        let mut pnames = term_names.clone();
        if !noconstant {
            pnames.push("_cons".to_string());
        }
        let bal_str = if out.balanced { "balanced" } else { "unbalanced" };
        let mut extra = vec![
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("tvar".to_string(), Cell::String(time_var.clone())),
            ("panels".to_string(), Cell::String(panels_str)),
            ("corr".to_string(), Cell::String(corr_str)),
            ("balance".to_string(), Cell::String(bal_str.to_string())),
            ("rhotype".to_string(), Cell::String(rhotype)),
            ("chi2type".to_string(), Cell::String("Wald".to_string())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("n_cv".to_string(), Cell::Number(out.n_cv as f64)),
            ("n_cr".to_string(), Cell::Number(out.n_cr as f64)),
            ("n_cf".to_string(), Cell::Number(out.n_cf as f64)),
            ("df_m".to_string(), Cell::Number(out.df_m as f64)),
            ("r2".to_string(), Cell::Number(out.r2)),
            ("chi2".to_string(), Cell::Number(out.chi2)),
            ("p".to_string(), Cell::Number(out.p)),
        ];
        if let Some(r) = out.rho {
            extra.push(("rho".to_string(), Cell::Number(r)));
        }
        let rhomat = make_stata_matrix(
            1,
            out.rhos.len(),
            out.rhos.clone(),
            vec!["r1".to_string()],
            (1..=out.rhos.len()).map(|i| format!("c{i}")).collect(),
            vec![String::new()],
            vec![String::new(); out.rhos.len()],
        );
        let extra_mats = vec![("rhomat".to_string(), rhomat)];

        if !quiet {
            if out.rho_bounded {
                println!("(note: estimates of rho outside [-1,1] bounded to be in the range [-1,1].)");
            }
            let title = match (corr_mode, panels_mode) {
                (XtglsCorrMode::Independent, XtglsPanelsMode::Correlated) => {
                    "Linear regression, correlated panels corrected standard errors (PCSEs)"
                }
                (_, XtglsPanelsMode::Correlated) => {
                    "Prais-Winsten regression, correlated panels corrected standard errors (PCSEs)"
                }
                (XtglsCorrMode::Independent, XtglsPanelsMode::Heteroskedastic) => {
                    "Linear regression, heteroskedastic panels corrected standard errors"
                }
                (_, XtglsPanelsMode::Heteroskedastic) => {
                    "Prais-Winsten regression, heteroskedastic panels corrected standard errors"
                }
                (XtglsCorrMode::Independent, XtglsPanelsMode::Iid) => {
                    "Linear regression, homoskedastic panels corrected standard errors"
                }
                (_, XtglsPanelsMode::Iid) => {
                    "Prais-Winsten regression, homoskedastic panels corrected standard errors"
                }
            };
            println!("{title}");
            println!();
            println!(
                "Group variable: {:<28}Number of obs      = {:>9}",
                panel_var, out.n_obs
            );
            println!(
                "Time variable:  {:<28}Number of groups   = {:>9}",
                time_var, out.n_g
            );
            let p_desc = match panels_mode {
                XtglsPanelsMode::Correlated => format!("correlated ({bal_str})"),
                XtglsPanelsMode::Heteroskedastic => format!("heteroskedastic ({bal_str})"),
                XtglsPanelsMode::Iid => format!("homoskedastic ({bal_str})"),
            };
            let a_desc = match corr_mode {
                XtglsCorrMode::Independent => "no autocorrelation",
                XtglsCorrMode::Ar1 => "common AR(1)",
                XtglsCorrMode::Psar1 => "panel-specific AR(1)",
                XtglsCorrMode::Unstructured => "unstructured",
            };
            println!("Panels:         {p_desc:<28}Obs per group:");
            println!(
                "Autocorrelation: {a_desc:<27}              min  = {:>9}",
                out.g_min
            );
            println!(
                "                                                          avg  = {:>9.1}",
                out.g_avg
            );
            println!(
                "                                                          max  = {:>9}",
                out.g_max
            );
            println!(
                "Estimated covariances      = {:>9}      R-squared          = {:>9.4}",
                out.n_cv, out.r2
            );
            println!(
                "Estimated autocorrelations = {:>9}      Wald chi2({})       = {:>9.2}",
                out.n_cr, out.df_m, out.chi2
            );
            println!(
                "Estimated coefficients     = {:>9}      Prob > chi2        = {:>9.4}",
                out.n_cf, out.p
            );
            let eff_level_pc = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_pc / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            println!("{}", "-".repeat(78));
            match panels_mode {
                XtglsPanelsMode::Heteroskedastic => println!("{:>26}Het-corrected", ""),
                XtglsPanelsMode::Iid => println!("{:>26}Homoskedastic", ""),
                XtglsPanelsMode::Correlated => println!("{:>24}Panel-corrected", ""),
            }
            println!(
                "{dep_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "std. err.",
                "z",
                "P>|z|",
                coef_table::fmt_level(eff_level_pc)
            );
            println!("{}", "-".repeat(78));
            for j in 0..pnames.len() {
                let b = out.coefs[j];
                let se = out.ses[j];
                let z = if se > 0.0 { b / se } else { 0.0 };
                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                print_coef_row(&pnames[j], b, se, z, pv, b - crit * se, b + crit * se);
            }
            println!("{}", "-".repeat(78));
            if let Some(r) = out.rho {
                println!("{:>12}   {:>11.7}", "rho", r);
            } else if corr_mode == XtglsCorrMode::Psar1 {
                let s: Vec<String> = out.rhos.iter().take(5).map(|v| format!("{v:.7}")).collect();
                println!("rhos = {}", s.join("  "));
            }
        }

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: pnames,
            terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: out.r2,
            r2_a: out.r2,
            rmse: 0.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(out.chi2),
            r2_p: None,
            rank: out.n_cf,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtpcse", format!("xtpcse {rest}"), extra, extra_mats);
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 5. xtrc
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtrc(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut show_betas = false;
        let mut panel_opt: Option<String> = None;
        let mut offset_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "noconstant" || low == "nocons" || low == "nocon" {
                noconstant = true;
            } else if low == "betas" {
                show_betas = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                let ov = inner.trim();
                if ov.is_empty() {
                    return Err(rc_err(198, "offset() requires a variable name"));
                }
                offset_opt = Some(ov.to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtrc", false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if noconstant || panel_opt.is_some() || offset_opt.is_some() {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let _ = show_betas;
            return self.replay_xt_linear_table(
                "xtrc",
                "Random-coefficients regression",
                level_opt,
                quiet,
            );
        }
        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self.resolve_xt_time_var(None);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtrc requires a dependent variable"));
        };
        let (dep_col, dep_name, term_names, terms, sample_mask, y, mut x, pkeys, offset_col, offset_name) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let off_c = match offset_opt {
                Some(ref ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let off_nm = off_c.map(|c| ds.variables[c].name.clone());
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (dep_col, dep_name, term_names, terms, est_idx, mut smask, mut yv, mut xv, mut pks, _, _) =
                extract_xt_design(
                    ds,
                    depvar,
                    rhs_tokens,
                    &panel_var,
                    time_var.as_deref(),
                    None,
                    &mask,
                    false,
                )?;
            if let Some(oc) = off_c {
                let mut yf = Vec::with_capacity(yv.len());
                let mut xf = Vec::with_capacity(xv.len());
                let mut pkf = Vec::with_capacity(pks.len());
                for (i, &r) in est_idx.iter().enumerate() {
                    if let Some(ov) = ds.rows[r][oc].as_number() {
                        yf.push(yv[i] - ov);
                        xf.push(xv[i].clone());
                        pkf.push(pks[i].clone());
                    } else {
                        smask[r] = false;
                    }
                }
                yv = yf;
                xv = xf;
                pks = pkf;
            }
            (dep_col, dep_name, term_names, terms, smask, yv, xv, pks, off_c, off_nm)
        };
        if !noconstant {
            for row in &mut x {
                row.push(1.0);
            }
        }
        let out = fit_xtrc_engine(&y, &x, &pkeys, noconstant)?;
        let mut pnames = term_names.clone();
        if !noconstant {
            pnames.push("_cons".to_string());
        }
        let p = pnames.len();
        let mut beta_data = Vec::with_capacity(out.n_g * p);
        for bi in &out.beta_i {
            beta_data.extend_from_slice(bi);
        }
        let rnames: Vec<String> = out
            .panel_keys
            .iter()
            .map(|pk| match pk {
                PanelKey::Num(_, bits) => format!("{}", f64::from_bits(*bits)),
                PanelKey::Str(s) => s.clone(),
            })
            .collect();
        let extra_mats = vec![(
            "beta_i".to_string(),
            make_stata_matrix(
                out.n_g,
                p,
                beta_data,
                rnames,
                pnames.clone(),
                vec![String::new(); out.n_g],
                vec![String::new(); p],
            ),
        )];
        let mut extra = vec![
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("df_m".to_string(), Cell::Number(out.df_m as f64)),
            ("chi2".to_string(), Cell::Number(out.chi2)),
            ("p".to_string(), Cell::Number(out.p)),
            ("chi2_c".to_string(), Cell::Number(out.chi2_c)),
            ("df_chi2c".to_string(), Cell::Number(out.df_chi2c as f64)),
            ("chi2type".to_string(), Cell::String("Wald".to_string())),
        ];
        if let Some(ref tv) = time_var {
            extra.push(("tvar".to_string(), Cell::String(tv.clone())));
        }
        if let Some(ref on) = offset_name {
            extra.push(("offset".to_string(), Cell::String(on.clone())));
        }

        if !quiet {
            println!(
                "{:<48}Number of obs     = {:>9}",
                "Random-coefficients regression", out.n_obs
            );
            println!(
                "{:<48}Number of groups  = {:>9}",
                format!("Group variable: {panel_var}"),
                out.n_g
            );
            if let Some(ref tv) = time_var {
                println!("{:<48}Obs per group:", format!("Time variable: {tv}"));
            } else {
                println!("{:<48}Obs per group:", "");
            }
            println!("{:<48}              min = {:>9}", "", out.g_min);
            println!("{:<48}              avg = {:>9.1}", "", out.g_avg);
            println!("{:<48}              max = {:>9}", "", out.g_max);
            println!(
                "{:<48}Wald chi2({})      = {:>9.2}",
                "", out.df_m, out.chi2
            );
            println!("{:<48}Prob > chi2       = {:>9.4}", "", out.p);
            let eff_level_rc = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_rc / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                "z",
                "P>|z|",
                coef_table::fmt_level(eff_level_rc)
            );
            println!("{}", "-".repeat(78));
            for j in 0..p {
                let b = out.coefs[j];
                let se = out.ses[j];
                let z = if se > 0.0 { b / se } else { 0.0 };
                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                print_coef_row(&pnames[j], b, se, z, pv, b - crit * se, b + crit * se);
            }
            if let Some(ref on) = offset_name {
                println!("{on:>12}   {:>11}  (offset)", "1");
            }
            println!("{}", "-".repeat(78));
            println!(
                "Test of parameter constancy: chi2({}) = {:.2}   Prob > chi2 = {:.4}",
                out.df_chi2c, out.chi2_c, out.p_c
            );
            if show_betas {
                for (gi, bi) in out.beta_i.iter().enumerate() {
                    println!("Panel {}:", gi + 1);
                    for j in 0..p {
                        let se = out.vcov_i[gi][j][j].max(0.0).sqrt();
                        println!("  {:<12} {:>11.6} ({:>10.6})", pnames[j], bi[j], se);
                    }
                }
            }
        }

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: pnames,
            terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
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
            chi2: Some(out.chi2),
            r2_p: None,
            rank: p,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtrc", format!("xtrc {rest}"), extra, extra_mats);
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 6. xtivreg (`fe`, `be`, `re` g2sls/ec2sls/nosa, `fd`)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtivreg_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut is_be = false;
        let mut is_re = false;
        let mut is_fd = false;
        let mut ec2sls = false;
        let mut nosa = false;
        let mut small = false;
        let mut robust = false;
        let mut noconstant = false;
        let mut vce_set = false;
        let mut cluster_var: Option<String> = None;
        let mut panel_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "fe" {
                is_fe = true;
            } else if low == "be" {
                is_be = true;
            } else if low == "re" {
                is_re = true;
            } else if low == "fd" {
                is_fd = true;
            } else if low == "ec2sls" {
                ec2sls = true;
            } else if low == "nosa" {
                nosa = true;
            } else if low == "small" {
                small = true;
            } else if matches!(low.as_str(), "noconstant" | "nocons" | "nocon") {
                noconstant = true;
            } else if low == "first" || low == "theta" {
            } else if low == "robust" || low == "r" {
                robust = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                let cv = inner.trim();
                if cv.is_empty() {
                    return Err(rc_err(198, "cluster() requires a variable name"));
                }
                cluster_var = Some(cv.to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                vce_set = true;
                let (vt, vr) = split_word(inner.trim());
                match vt.trim_end_matches(',').to_ascii_lowercase().as_str() {
                    "robust" | "r" => robust = true,
                    "cluster" | "cl" => {
                        let cv = vr.trim().trim_start_matches(',').trim();
                        if cv.is_empty() {
                            return Err(rc_err(198, "vce(cluster) requires a variable name"));
                        }
                        cluster_var = Some(cv.to_string());
                    }
                    "conventional" | "ols" => {}
                    other => return Err(rc_err(198, format!("vcetype '{other}' not allowed"))),
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (varlist_s, qualifiers) = split_qualifiers(main)?;
        if varlist_s.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if is_fe || is_be || is_re || is_fd || ec2sls || nosa || small || robust || noconstant || cluster_var.is_some() || panel_opt.is_some() || vce_set {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let title = match self
                .e_results
                .get("model")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("")
            {
                "fe" => "Fixed-effects (within) IV regression",
                "be" => "Between-effects IV regression",
                "ec2sls" => "EC2SLS random-effects IV regression",
                "fd" => "First-differenced IV regression",
                _ => "G2SLS random-effects IV regression",
            };
            return self.replay_xt_linear_table("xtivreg", title, level_opt, quiet);
        }
        let model = if is_fe {
            XtivregModel::Fe
        } else if is_be {
            XtivregModel::Be
        } else if is_fd {
            XtivregModel::Fd
        } else if ec2sls {
            XtivregModel::Ec2sls
        } else {
            let _ = is_re;
            XtivregModel::G2sls
        };
        if matches!(model, XtivregModel::Be) && (robust || cluster_var.is_some()) {
            return Err(rc_err(198, "vce(robust)/vce(cluster) not allowed with xtivreg, be"));
        }
        if noconstant && !matches!(model, XtivregModel::Fd) {
            return Err(rc_err(198, "option noconstant not allowed"));
        }

        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self.resolve_xt_time_var(None);
        let eff_cluster = cluster_var
            .clone()
            .or_else(|| if robust { Some(panel_var.clone()) } else { None });
        // Parse `depvar [exog...] (endog... = excl_inst...)` — scan all (...) groups for '='
        // so TS lag ranges like `l(0/1).w` are not mistaken for the endogenous/instrument group.
        let mut found_group: Option<(usize, usize)> = None;
        let bytes = varlist_s.as_bytes();
        let mut idx = 0usize;
        while idx < bytes.len() {
            if bytes[idx] == b'(' {
                let start = idx;
                let mut depth = 0usize;
                let mut end = None;
                while idx < bytes.len() {
                    if bytes[idx] == b'(' {
                        depth += 1;
                    } else if bytes[idx] == b')' {
                        depth -= 1;
                        if depth == 0 {
                            end = Some(idx);
                            break;
                        }
                    }
                    idx += 1;
                }
                let close_i = end.ok_or_else(|| rc_err(198, "unmatched '(' in xtivreg"))?;
                if varlist_s[start + 1..close_i].contains('=') {
                    found_group = Some((start, close_i));
                    break;
                }
            }
            idx += 1;
        }
        let (open, close) = found_group
            .ok_or_else(|| rc_err(198, "xtivreg requires (endog = instruments)"))?;
        let before_paren = split_names(&varlist_s[..open]);
        let after_paren = split_names(&varlist_s[close + 1..]);
        let inner = &varlist_s[open + 1..close];
        let (endog_s, inst_s) = inner
            .split_once('=')
            .ok_or_else(|| rc_err(198, "xtivreg (...) requires '=' separating endog and instruments"))?;
        let Some((depvar, exog_head)) = before_paren.split_first() else {
            return Err(rc_err(100, "xtivreg requires a dependent variable"));
        };
        let mut exog_tokens: Vec<String> = exog_head.to_vec();
        exog_tokens.extend(after_paren);
        let endog_tokens = split_names(endog_s);
        let excl_tokens = split_names(inst_s);

        // Materialize TS operators (for `fd` we apply D. automatically!)
        let mut added_tmps: Vec<String> = Vec::new();
        let tv_for_ts = time_var.clone();
        let (dep_col, dep_name, z_reg_names, z_terms, x_inst_names, endog_names, exog_all_names, sample_mask, y, z_reg, x_inst, pkeys, ckeys, est_idx, fd_level_toks) = {
            let ds_ro = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let exp_exog = expand_xt_varlist(ds_ro, &exog_tokens)?;
            let exp_endog = expand_xt_varlist(ds_ro, &endog_tokens)?;
            let exp_excl = expand_xt_varlist(ds_ro, &excl_tokens)?;
            let mask = self.selected_mask(ds_ro, &qualifiers)?;
            let mut work_ds = ds_ro.clone();

            let is_fd_m = matches!(model, XtivregModel::Fd);
            let orig_dep_col = work_ds.column_index(depvar)?;
            let orig_dep_name = work_ds.variables[orig_dep_col].name.clone();
            // Helper to materialize a single token (TS op or plain var) into a column of work_ds
            let mut ts_col_map: HashMap<String, String> = HashMap::new();
            let mut ts_disp_map: HashMap<String, String> = HashMap::new();
            let mut tmp_col_to_base_col: HashMap<usize, usize> = HashMap::new();
            let mut ensure_token = |tok: &str, apply_d: bool| -> Result<(String, String), String> {
                if tok.contains('#') {
                    return Ok((tok.to_string(), tok.to_string()));
                }
                if let Some((ts_pfx, base)) = tok.split_once('.') {
                    if let Some((mut ops, canon_pfx)) = parse_compound_ts_prefix(ts_pfx) {
                        let bcol = work_ds.column_index(base)?;
                        let base_canon = work_ds.variables[bcol].name.clone();
                        let disp = if apply_d {
                            let mut outer = vec![('D', 1usize)];
                            outer.extend(ops);
                            ops = outer;
                            if canon_pfx == "D" {
                                format!("D2.{base_canon}")
                            } else if let Some(ord_s) = canon_pfx.strip_prefix('D') {
                                if let Ok(d_ord) = ord_s.parse::<usize>() {
                                    format!("D{}.{base_canon}", d_ord + 1)
                                } else {
                                    format!("D{canon_pfx}.{base_canon}")
                                }
                            } else {
                                format!("{canon_pfx}D.{base_canon}")
                            }
                        } else if ops.len() == 1 {
                            let op = ops[0].0;
                            let ord = ops[0].1;
                            if ord == 1 {
                                format!("{op}1.{base_canon}")
                            } else {
                                format!("{op}{ord}.{base_canon}")
                            }
                        } else {
                            format!("{canon_pfx}.{base_canon}")
                        };
                        if let Some(existing) = ts_col_map.get(&disp) {
                            return Ok((existing.clone(), disp));
                        }
                        let tmp = format!("__xtiv_ts_{}", added_tmps.len());
                        let vals = eval_compound_ts_col(
                            &work_ds,
                            Some(&panel_var),
                            tv_for_ts.as_deref(),
                            bcol,
                            &ops,
                        )?;
                        let tmp_idx = work_ds.variables.len();
                        work_ds.add_variable(tmp.clone(), VariableType::Double, vals)?;
                        tmp_col_to_base_col.insert(tmp_idx, bcol);
                        added_tmps.push(tmp.clone());
                        ts_col_map.insert(disp.clone(), tmp.clone());
                        ts_disp_map.insert(tmp.clone(), disp.clone());
                        return Ok((tmp, disp));
                    }
                }
                if let Some((op, ord, base)) = crate::dataset::parse_ts_op(tok) {
                    let bcol = work_ds.column_index(base)?;
                    let base_canon = work_ds.variables[bcol].name.clone();
                    let disp = if apply_d && (op == 'L' || op == 'l') {
                        if ord == 1 {
                            format!("LD.{base_canon}")
                        } else {
                            format!("L{ord}D.{base_canon}")
                        }
                    } else if apply_d {
                        format!("{op}{ord}D.{base_canon}")
                    } else if ord == 1 {
                        format!("{op}1.{base_canon}")
                    } else {
                        format!("{op}{ord}.{base_canon}")
                    };
                    if let Some(existing) = ts_col_map.get(&disp) {
                        return Ok((existing.clone(), disp));
                    }
                    let tmp = format!("__xtiv_ts_{}", added_tmps.len());
                    let n = work_ds.row_count();
                    let mut vals = Vec::with_capacity(n);
                    for r in 0..n {
                        let v = if apply_d {
                            let c0 = crate::dataset::eval_ts_op(
                                &work_ds, r, Some(&panel_var), tv_for_ts.as_deref(), bcol, op, ord,
                            )?;
                            let c1 = crate::dataset::eval_ts_op(
                                &work_ds, r, Some(&panel_var), tv_for_ts.as_deref(), bcol, op, ord + 1,
                            )?;
                            match (c0.as_number(), c1.as_number()) {
                                (Some(a), Some(b)) => Cell::Number(a - b),
                                _ => Cell::Missing,
                            }
                        } else {
                            crate::dataset::eval_ts_op(
                                &work_ds, r, Some(&panel_var), tv_for_ts.as_deref(), bcol, op, ord,
                            )?
                        };
                        vals.push(v);
                    }
                    let tmp_idx = work_ds.variables.len();
                    work_ds.add_variable(tmp.clone(), VariableType::Double, vals)?;
                    tmp_col_to_base_col.insert(tmp_idx, bcol);
                    added_tmps.push(tmp.clone());
                    ts_col_map.insert(disp.clone(), tmp.clone());
                    ts_disp_map.insert(tmp.clone(), disp.clone());
                    return Ok((tmp, disp));
                }
                if apply_d {
                    let bcol = work_ds.column_index(tok)?;
                    let base_canon = work_ds.variables[bcol].name.clone();
                    let disp = format!("D1.{base_canon}");
                    if let Some(existing) = ts_col_map.get(&disp) {
                        return Ok((existing.clone(), disp));
                    }
                    let tmp = format!("__xtiv_ts_{}", added_tmps.len());
                    let n = work_ds.row_count();
                    let mut vals = Vec::with_capacity(n);
                    for r in 0..n {
                        vals.push(crate::dataset::eval_ts_op(
                            &work_ds, r, Some(&panel_var), tv_for_ts.as_deref(), bcol, 'D', 1,
                        )?);
                    }
                    let tmp_idx = work_ds.variables.len();
                    work_ds.add_variable(tmp.clone(), VariableType::Double, vals)?;
                    tmp_col_to_base_col.insert(tmp_idx, bcol);
                    added_tmps.push(tmp.clone());
                    ts_col_map.insert(disp.clone(), tmp.clone());
                    ts_disp_map.insert(tmp.clone(), disp.clone());
                    return Ok((tmp, disp));
                }
                Ok((tok.to_string(), tok.to_string()))
            };

            let (dep_use, _) = ensure_token(depvar, is_fd_m)?;

            let mut endog_use = Vec::new();
            let mut endog_disp = Vec::new();
            for t in &exp_endog {
                let (u, d) = ensure_token(t, is_fd_m)?;
                endog_use.push(u);
                endog_disp.push(d);
            }
            let mut exog_use = Vec::new();
            let mut exog_disp = Vec::new();
            for t in &exp_exog {
                let (u, d) = ensure_token(t, is_fd_m)?;
                exog_use.push(u);
                exog_disp.push(d);
            }
            let mut excl_use = Vec::new();
            let mut excl_disp = Vec::new();
            for t in &exp_excl {
                let (u, d) = ensure_token(t, is_fd_m)?;
                excl_use.push(u);
                excl_disp.push(d);
            }
            drop(ensure_token);
            let dep_use_col = work_ds.column_index(&dep_use)?;

            let sel_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &s)| if s { Some(i) } else { None })
                .collect();
            let mut z_tok_all = endog_use.clone();
            z_tok_all.extend(exog_use.clone());
            let mut x_tok_all = exog_use.clone();
            x_tok_all.extend(excl_use.clone());

            let (z_names_raw, z_terms) = expand_rhs_design_with_cons(&work_ds, &z_tok_all, &sel_rows, true)?;
            let (_, x_terms) = expand_rhs_design_with_cons(&work_ds, &x_tok_all, &sel_rows, true)?;
            let z_names: Vec<String> = z_names_raw
                .iter()
                .map(|raw| ts_disp_map.get(raw).cloned().unwrap_or_else(|| raw.clone()))
                .collect();
            let mut exog_all_disp = exp_exog.clone();
            exog_all_disp.extend(exp_excl.clone());
            // Rename `birth`? Notice Stata displays `birth_yr` (the expanded full variable name).
            let exog_all_names: Vec<String> = exog_all_disp
                .iter()
                .map(|t| {
                    if t.contains('.') || t.contains('#') {
                        t.clone()
                    } else {
                        work_ds
                            .variable_index(t)
                            .map(|c| work_ds.variables[c].name.clone())
                            .unwrap_or_else(|| t.clone())
                    }
                })
                .collect();

            let pcol = work_ds.column_index(&panel_var)?;
            let ccol = match &eff_cluster {
                Some(cv) => Some(work_ds.column_index(cv)?),
                None => None,
            };

            let mut smask = vec![false; work_ds.row_count()];
            let mut y = Vec::new();
            let mut z_reg = Vec::new();
            let mut x_inst = Vec::new();
            let mut pkeys = Vec::new();
            let mut ckeys = Vec::new();
            let mut est_idx = Vec::new();

            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let row = &work_ds.rows[r];
                let Some(yv) = row[dep_use_col].as_number() else {
                    continue;
                };
                let Some(pk) = PanelKey::from_cell(&row[pcol]) else {
                    continue;
                };
                let ck = if let Some(cc) = ccol {
                    let Some(k) = PanelKey::from_cell(&row[cc]) else {
                        continue;
                    };
                    k
                } else {
                    pk.clone()
                };
                let mut zr = Vec::with_capacity(z_terms.len());
                let mut ok = true;
                for t in &z_terms {
                    match t.eval(row) {
                        Some(v) => zr.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                let mut xr = Vec::with_capacity(x_terms.len());
                for t in &x_terms {
                    match t.eval(row) {
                        Some(v) => xr.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                smask[r] = true;
                est_idx.push(r);
                y.push(yv);
                z_reg.push(zr);
                x_inst.push(xr);
                pkeys.push(pk);
                ckeys.push(ck);
            }

            let mut fd_level_toks: Vec<String> = Vec::new();
            for t in &exp_endog {
                fd_level_toks.push(t.clone());
            }
            for t in &exp_exog {
                fd_level_toks.push(t.clone());
            }
            let _ = (&excl_disp, &endog_disp);
            fn remap_design_term_cols(term: &mut DesignTerm, map: &HashMap<usize, usize>) {
                match term {
                    DesignTerm::Continuous(c) => {
                        if let Some(&b) = map.get(c) {
                            *c = b;
                        }
                    }
                    DesignTerm::Indicator { col, .. } => {
                        if let Some(&b) = map.get(col) {
                            *col = b;
                        }
                    }
                    DesignTerm::Product(parts) => {
                        for p in parts {
                            remap_design_term_cols(p, map);
                        }
                    }
                }
            }
            let mut z_terms_base = z_terms;
            if !tmp_col_to_base_col.is_empty() {
                for t in &mut z_terms_base {
                    remap_design_term_cols(t, &tmp_col_to_base_col);
                }
            }
            (
                orig_dep_col,
                orig_dep_name,
                z_names,
                z_terms_base,
                z_names_raw,
                exp_endog,
                exog_all_names,
                smask,
                y,
                z_reg,
                x_inst,
                pkeys,
                ckeys,
                est_idx,
                fd_level_toks,
            )
        };
        let _ = x_inst_names;

        let ck_opt = if eff_cluster.is_some() {
            Some(ckeys.as_slice())
        } else {
            None
        };
        let mut out = fit_xtivreg_engine(
            &y, &z_reg, &x_inst, &pkeys, model, nosa, robust, small, ck_opt, noconstant,
        )?;
        // For `xtivreg, fd`, compute level-scale R2 (within/between/overall), sigma_u, corr(u_i, Xb), and rho.
        if matches!(model, XtivregModel::Fd) {
            if let Some(ds_ro) = self.dataset.as_ref() {
                let k = z_reg_names.len();
                let mut y_lvl = Vec::with_capacity(est_idx.len());
                let mut z_lvl = Vec::with_capacity(est_idx.len());
                let mut pk_lvl = Vec::with_capacity(est_idx.len());
                let eval_lvl = |r: usize, tok: &str| -> Option<f64> {
                    if let Some((op, ord, base)) = crate::dataset::parse_ts_op(tok) {
                        let bcol = ds_ro.column_index(base).ok()?;
                        crate::dataset::eval_ts_op(
                            ds_ro, r, Some(&panel_var), time_var.as_deref(), bcol, op, ord,
                        )
                        .ok()
                        .and_then(|c| c.as_number())
                    } else {
                        let col = ds_ro.column_index(tok).ok()?;
                        ds_ro.rows[r][col].as_number()
                    }
                };
                for (i, &r) in est_idx.iter().enumerate() {
                    let Some(yv) = ds_ro.rows[r][dep_col].as_number() else {
                        continue;
                    };
                    let mut zr = Vec::with_capacity(k);
                    let mut ok = true;
                    for tok in &fd_level_toks {
                        match eval_lvl(r, tok) {
                            Some(v) => zr.push(v),
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if ok && zr.len() == k {
                        y_lvl.push(yv);
                        z_lvl.push(zr);
                        pk_lvl.push(pkeys[i].clone());
                    }
                }
                if y_lvl.len() >= 2 {
                    let groups = group_indices(&pk_lvl);
                    let beta = &out.coefs[..k];
                    let cons = if noconstant { 0.0 } else { out.coefs[k] };
                    let (rw, rb, ro) = crate::xt::linear::r2_wbo(&y_lvl, &z_lvl, beta, &groups);
                    let (_, su, cr) = crate::xt::linear::panel_u_stats(&y_lvl, &z_lvl, beta, cons, &groups);
                    let se2 = out.sigma_e * out.sigma_e;
                    let su2 = su * su;
                    out.r2_w = rw;
                    out.r2_b = rb;
                    out.r2_o = ro;
                    out.sigma_u = su;
                    out.corr = cr;
                    out.rho = if su2 + se2 > 0.0 { su2 / (su2 + se2) } else { 0.0 };
                }
            }
        }
        let mut pnames = z_reg_names.clone();
        if !noconstant {
            pnames.push("_cons".to_string());
        }

        let is_fd_disp = matches!(model, XtivregModel::Fd);
        let dep_name_disp = if is_fd_disp {
            format!("D.{dep_name}")
        } else {
            dep_name.clone()
        };
        let endog_names_disp: Vec<String> = if is_fd_disp {
            endog_names.iter().map(|s| normalize_ts_token(s)).collect()
        } else {
            endog_names.clone()
        };
        let exog_all_names_disp: Vec<String> = if is_fd_disp {
            exog_all_names.iter().map(|s| normalize_ts_token(s)).collect()
        } else {
            exog_all_names.clone()
        };

        let mut extra = vec![
            ("model".to_string(), Cell::String(out.model.to_string())),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("endog".to_string(), Cell::String(endog_names_disp.join(" "))),
            ("exog".to_string(), Cell::String(exog_all_names_disp.join(" "))),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("df_m".to_string(), Cell::Number(out.df_m as f64)),
            ("df_a".to_string(), Cell::Number(out.df_a as f64)),
            ("df_rz".to_string(), Cell::Number(out.df_rz as f64)),
            ("rank".to_string(), Cell::Number(out.rank as f64)),
            ("r2_w".to_string(), Cell::Number(out.r2_w)),
            ("r2_b".to_string(), Cell::Number(out.r2_b)),
            ("r2_o".to_string(), Cell::Number(out.r2_o)),
            ("chi2".to_string(), Cell::Number(out.chi2)),
            ("chi2_p".to_string(), Cell::Number(out.chi2_p)),
            ("p".to_string(), Cell::Number(out.fn_p.unwrap_or(out.chi2_p))),
            ("corr".to_string(), Cell::Number(out.corr)),
            ("sigma_u".to_string(), Cell::Number(out.sigma_u)),
            ("sigma_e".to_string(), Cell::Number(out.sigma_e)),
            ("rho".to_string(), Cell::Number(out.rho)),
        ];
        if small {
            extra.retain(|(k, _)| k != "chi2" && k != "chi2_p");
            extra.push(("small".to_string(), Cell::String("small".to_string())));
            extra.push(("df_r".to_string(), Cell::Number(out.df_rz as f64)));
            if let Some(fv) = out.fn_val {
                extra.push(("F".to_string(), Cell::Number(fv)));
            }
        }
        if let Some(ref tv) = time_var {
            extra.push(("tvar".to_string(), Cell::String(tv.clone())));
        }
        if let Some(ff) = out.f_f {
            extra.push(("F_f".to_string(), Cell::Number(ff)));
        }
        if let Some(fp) = out.f_fp {
            extra.push(("F_fp".to_string(), Cell::Number(fp)));
        }
        if let Some(nc) = out.n_clust {
            extra.push(("N_clust".to_string(), Cell::Number(nc as f64)));
            extra.push(("vce".to_string(), Cell::String(if robust { "robust" } else { "cluster" }.to_string())));
            if let Some(ref cv) = eff_cluster {
                extra.push(("clustvar".to_string(), Cell::String(cv.clone())));
            }
        }

        if !quiet {
            let title = match model {
                XtivregModel::Fe => "Fixed-effects (within) IV regression",
                XtivregModel::Be => "Between-effects IV regression",
                XtivregModel::G2sls => "G2SLS random-effects IV regression",
                XtivregModel::Ec2sls => "EC2SLS random-effects IV regression",
                XtivregModel::Fd => "First-differenced IV regression",
            };
            let mid = if matches!(model, XtivregModel::Fe | XtivregModel::Fd) {
                format!("corr(u_i, Xb) = {:>6.4}", out.corr)
            } else {
                "corr(u_i, X) = 0 (assumed)".to_string()
            };
            if is_fd_disp {
                println!(
                    "{title:<48}Number of obs     = {:>10}",
                    coef_table::fmt_int_commas(out.n_obs)
                );
                println!(
                    "{:<48}Number of groups  = {:>10}",
                    format!("Group variable: {panel_var}"),
                    coef_table::fmt_int_commas(out.n_g)
                );
                if let Some(ref tv) = time_var {
                    println!("Time variable: {tv}");
                }
                let fmt_r2 = |v: f64| -> String {
                    if v.is_finite() {
                        format!("{v:>6.4}")
                    } else {
                        "     .".to_string()
                    }
                };
                println!("R-squared:{:<38}Obs per group:", "");
                println!(
                    "     Within  = {:>6}{:<27}              min = {:>10}",
                    fmt_r2(out.r2_w),
                    "",
                    coef_table::fmt_int_commas(out.g_min)
                );
                println!(
                    "     Between = {:>6}{:<27}              avg = {:>10.1}",
                    fmt_r2(out.r2_b), "", out.g_avg
                );
                println!(
                    "     Overall = {:>6}{:<27}              max = {:>10}",
                    fmt_r2(out.r2_o),
                    "",
                    coef_table::fmt_int_commas(out.g_max)
                );
                println!();
                let (stat_lbl, stat_val, p_lbl, p_val) = if let (true, Some(fv), Some(fp)) = (small, out.fn_val, out.fn_p) {
                    (format!("F({},{})", out.df_m, out.df_rz), fv, "F", fp)
                } else {
                    (format!("Wald chi2({})", out.df_m), out.chi2, "chi2", out.chi2_p)
                };
                println!(
                    "{:<48}{:<18}= {:>10.2}",
                    "", stat_lbl, stat_val
                );
                println!(
                    "{mid:<48}Prob > {:<11}= {:>10.4}",
                    p_lbl, p_val
                );
            } else {
                let (stat_lbl, stat_val, p_val) = if let (true, Some(fv), Some(fp)) = (small, out.fn_val, out.fn_p) {
                    (format!("F({},{})", out.df_m, out.df_rz), fv, fp)
                } else {
                    (format!("Wald chi2({})", out.df_m), out.chi2, out.chi2_p)
                };
                self.print_xt_r2_header(
                    title,
                    out.n_obs,
                    &panel_var,
                    out.n_g,
                    out.r2_w,
                    out.r2_b,
                    out.r2_o,
                    out.g_min,
                    out.g_avg,
                    out.g_max,
                    &stat_lbl,
                    stat_val,
                    &mid,
                    p_val,
                );
            }
            if let Some(nc) = out.n_clust {
                let cv = eff_cluster.as_deref().unwrap_or(&panel_var);
                println!("(Std. err. adjusted for {nc} clusters in {cv})");
            }
            let eff_level_iv = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_iv / 100.0;
            let use_t = small && out.df_rz > 0;
            let crit = if use_t {
                crate::regression::t_inv_cdf(1.0 - alpha / 2.0, out.df_rz as f64)
            } else {
                normal_inv_cdf(1.0 - alpha / 2.0)
            };
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name_disp:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                if use_t { "t" } else { "z" },
                if use_t { "P>|t|" } else { "P>|z|" },
                coef_table::fmt_level(eff_level_iv)
            );
            println!("{}", "-".repeat(78));
            let ds_opt = self.dataset.as_ref();
            let mut lfv = String::new();
            for j in 0..pnames.len() {
                let (hdr, lbl) = format_term_label_for_table(ds_opt, &pnames[j], &mut lfv);
                if let Some(h) = hdr {
                    println!("{h:>12}");
                }
                let b = out.coefs[j];
                let se = out.ses[j];
                let z = if se > 0.0 { b / se } else { 0.0 };
                let pv = if use_t {
                    crate::regression::t_two_sided_p(z.abs(), out.df_rz as f64)
                } else {
                    2.0 * (1.0 - crate::regression::normal_cdf(z.abs()))
                };
                print_coef_row(&lbl, b, se, z, pv, b - crit * se, b + crit * se);
            }
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>10.8}", "sigma_u", out.sigma_u);
            println!("{:>12}   {:>10.8}", "sigma_e", out.sigma_e);
            println!("{:>12}   {:>10.8}", "rho", out.rho);
            println!("{}", "-".repeat(78));
            if let (Some(ff), Some(fp)) = (out.f_f, out.f_fp) {
                println!(
                    "F test that all u_i=0: F({}, {}) = {:.2}   Prob > F = {:.4}",
                    out.df_a, out.df_rz, ff, fp
                );
            }
            println!("Endogenous: {}", endog_names_disp.join(" "));
            println!("Exogenous:  {}", exog_all_names_disp.join(" "));
        }

        let fitted = FittedRegression {
            kind: ModelKind::IvRegress,
            depvar_col: dep_col,
            depvar_name: dep_name_disp,
            term_names: pnames,
            terms: z_terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: if small { out.df_rz } else { 0 },
            df_a: if out.df_a > 0 { Some(out.df_a) } else { None },
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: out.r2_w,
            r2_a: out.r2_w,
            rmse: out.sigma_e,
            f_stat: if small { out.fn_val } else { out.f_f },
            ll: None,
            ll_0: None,
            chi2: if small { None } else { Some(out.chi2) },
            r2_p: None,
            rank: out.rank,
            vce: if robust { VceMode::Robust } else { VceMode::Ols },
            n_clust: out.n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtivreg", format!("xtivreg {rest}"), extra, Vec::new());
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 7. xthtaylor
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xthtaylor(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut endog_vars: Vec<String> = Vec::new();
        let mut const_vars: Vec<String> = Vec::new();
        let mut vary_vars: Vec<String> = Vec::new();
        let mut amacurdy = false;
        let mut vce_set = false;
        let mut panel_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "amacurdy" || low == "am" {
                amacurdy = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["endog"]) {
                endog_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["constant", "const"]) {
                const_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["varying", "vary"]) {
                vary_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                vce_set = true;
                let vl = inner.trim().to_ascii_lowercase();
                if !matches!(vl.as_str(), "conventional" | "conv" | "ols") {
                    return Err(rc_err(198, format!("vcetype '{inner}' not allowed in xthtaylor")));
                }
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xthtaylor", false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            if amacurdy || !endog_vars.is_empty() || !const_vars.is_empty() || !vary_vars.is_empty() || panel_opt.is_some() || vce_set {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            return self.replay_xt_linear_table(
                "xthtaylor",
                "Hausman-Taylor estimation",
                level_opt,
                quiet,
            );
        }
        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self.resolve_xt_time_var(None);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xthtaylor requires a dependent variable"));
        };
        let (dep_col, dep_name, term_names, terms, _, sample_mask, y, x, pkeys, tvals, _) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            extract_xt_design(
                ds,
                depvar,
                rhs_tokens,
                &panel_var,
                time_var.as_deref(),
                None,
                &mask,
                false,
            )?
        };
        let _ = tvals;
        let k = term_names.len();
        let groups = group_indices(&pkeys);
        // Classify each RHS var as time-invariant vs time-varying on estimation sample
        let mut is_ti = vec![true; k];
        for (_, g) in &groups {
            for j in 0..k {
                let first = x[g[0]][j];
                if g.iter().any(|&i| (x[i][j] - first).abs() > 1e-12) {
                    is_ti[j] = false;
                }
            }
        }
        // Validate constant() and varying() assertions
        if !const_vars.is_empty() {
            for j in 0..k {
                let in_const = const_vars.iter().any(|c| c.eq_ignore_ascii_case(&term_names[j]));
                if is_ti[j] && !in_const {
                    return Err(rc_err(
                        198,
                        format!("{} not included in constant()", term_names[j]),
                    ));
                }
                if !is_ti[j] && in_const {
                    return Err(rc_err(
                        198,
                        format!("{} is not time-invariant; remove from constant()", term_names[j]),
                    ));
                }
            }
        }
        if !vary_vars.is_empty() {
            for j in 0..k {
                let in_vary = vary_vars.iter().any(|v| v.eq_ignore_ascii_case(&term_names[j]));
                if !is_ti[j] && !in_vary {
                    return Err(rc_err(
                        198,
                        format!("{} not included in varying()", term_names[j]),
                    ));
                }
                if is_ti[j] && in_vary {
                    return Err(rc_err(
                        198,
                        format!("{} is not time-varying; remove from varying()", term_names[j]),
                    ));
                }
            }
        }
        let is_endog = |nm: &str| endog_vars.iter().any(|e| e.eq_ignore_ascii_case(nm));
        let mut tv_ex_idx = Vec::new();
        let mut tv_en_idx = Vec::new();
        let mut ti_ex_idx = Vec::new();
        let mut ti_en_idx = Vec::new();
        for j in 0..k {
            match (is_ti[j], is_endog(&term_names[j])) {
                (false, false) => tv_ex_idx.push(j),
                (false, true) => tv_en_idx.push(j),
                (true, false) => ti_ex_idx.push(j),
                (true, true) => ti_en_idx.push(j),
            }
        }
        let slice_cols = |idxs: &[usize]| -> Vec<Vec<f64>> {
            x.iter()
                .map(|r| idxs.iter().map(|&j| r[j]).collect())
                .collect()
        };
        let x1 = slice_cols(&tv_ex_idx);
        let x2 = slice_cols(&tv_en_idx);
        let z1 = slice_cols(&ti_ex_idx);
        let z2 = slice_cols(&ti_en_idx);
        let tv_for_am = if time_var.is_some() {
            Some(tvals.as_slice())
        } else {
            None
        };
        let out = fit_xthtaylor_engine(&y, &x1, &x2, &z1, &z2, &pkeys, amacurdy, tv_for_am)?;

        let mut ord_names = Vec::with_capacity(k + 1);
        let mut ord_terms = Vec::with_capacity(k);
        for &j in tv_ex_idx
            .iter()
            .chain(&tv_en_idx)
            .chain(&ti_ex_idx)
            .chain(&ti_en_idx)
        {
            ord_names.push(term_names[j].clone());
            ord_terms.push(terms[j].clone());
        }
        ord_names.push("_cons".to_string());
        let nm_list = |idxs: &[usize]| -> String {
            idxs.iter()
                .map(|&j| term_names[j].as_str())
                .collect::<Vec<_>>()
                .join(" ")
        };
        let mut extra = vec![
            ("title".to_string(), Cell::String(out.title.to_string())),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("TVexogenous".to_string(), Cell::String(nm_list(&tv_ex_idx))),
            ("TVendogenous".to_string(), Cell::String(nm_list(&tv_en_idx))),
            ("TIexogenous".to_string(), Cell::String(nm_list(&ti_ex_idx))),
            ("TIendogenous".to_string(), Cell::String(nm_list(&ti_en_idx))),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("Tcon".to_string(), Cell::Number(if out.t_con { 1.0 } else { 0.0 })),
            ("Tbar".to_string(), Cell::Number(out.t_bar)),
            ("df_m".to_string(), Cell::Number(out.df_m as f64)),
            ("rank".to_string(), Cell::Number(out.rank as f64)),
            ("chi2".to_string(), Cell::Number(out.chi2)),
            ("p".to_string(), Cell::Number(out.p)),
            ("chi2type".to_string(), Cell::String("Wald".to_string())),
            ("sigma_u".to_string(), Cell::Number(out.sigma_u)),
            ("sigma_e".to_string(), Cell::Number(out.sigma_e)),
            ("rho".to_string(), Cell::Number(out.rho)),
        ];
        if let Some(ref tv) = time_var {
            extra.push(("tvar".to_string(), Cell::String(tv.clone())));
        }

        if !quiet {
            println!(
                "{:<48}Number of obs     = {:>9}",
                format!("{} estimation", out.title),
                coef_table::fmt_int_commas(out.n_obs)
            );
            println!(
                "{:<48}Number of groups  = {:>9}",
                format!("Group variable: {panel_var}"),
                coef_table::fmt_int_commas(out.n_g)
            );
            if let Some(ref tv) = time_var {
                println!("{:<48}Obs per group:", format!("Time variable: {tv}"));
            } else {
                println!("{:<48}Obs per group:", "");
            }
            println!("{:<48}              min = {:>9}", "", out.g_min);
            println!("{:<48}              avg = {:>9.1}", "", out.g_avg);
            println!("{:<48}              max = {:>9}", "", out.g_max);
            println!();
            println!(
                "{:<48}Wald chi2({})     = {:>9.2}",
                "Random effects u_i ~ i.i.d.", out.df_m, out.chi2
            );
            println!("{:<48}Prob > chi2       = {:>9.4}", "", out.p);
            let eff_level_ht = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_ht / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                "z",
                "P>|z|",
                coef_table::fmt_level(eff_level_ht)
            );
            println!("{}", "-".repeat(78));
            let mut cursor = 0usize;
            for (hdr, len) in [
                ("TVexogenous", tv_ex_idx.len()),
                ("TVendogenous", tv_en_idx.len()),
                ("TIexogenous", ti_ex_idx.len()),
                ("TIendogenous", ti_en_idx.len()),
            ] {
                if len > 0 {
                    println!("{hdr}");
                    for _ in 0..len {
                        let b = out.coefs[cursor];
                        let se = out.ses[cursor];
                        let z = if se > 0.0 { b / se } else { 0.0 };
                        let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                        print_coef_row(
                            &ord_names[cursor],
                            b,
                            se,
                            z,
                            pv,
                            b - crit * se,
                            b + crit * se,
                        );
                        cursor += 1;
                    }
                }
            }
            let bc = out.coefs[cursor];
            let sec = out.ses[cursor];
            let zc = if sec > 0.0 { bc / sec } else { 0.0 };
            let pvc = 2.0 * (1.0 - crate::regression::normal_cdf(zc.abs()));
            print_coef_row("_cons", bc, sec, zc, pvc, bc - crit * sec, bc + crit * sec);
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>10.8}", "sigma_u", out.sigma_u);
            println!("{:>12}   {:>10.8}", "sigma_e", out.sigma_e);
            println!("{:>12}   {:>10.8}", "rho", out.rho);
            println!("{}", "-".repeat(78));
        }

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: ord_names,
            terms: ord_terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant: false,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: out.sigma_e,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(out.chi2),
            r2_p: None,
            rank: out.rank,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xthtaylor", format!("xthtaylor {rest}"), extra, Vec::new());
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 8. xtfrontier
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtfrontier(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_tvd = false;
        let mut is_ti = false;
        let mut is_cost = false;
        let mut eta_zero = false;
        let mut noconstant = false;
        let mut panel_opt: Option<String> = None;
        let mut level_opt: Option<f64> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "tvd" {
                is_tvd = true;
            } else if low == "ti" {
                is_tvd = false;
                is_ti = true;
            } else if low == "cost" {
                is_cost = true;
            } else if matches!(low.as_str(), "noconstant" | "nocons" | "nocon") {
                noconstant = true;
            } else if low == "nolog" {
            } else if let Some(inner) = parse_paren_option(&opt, &["constraints", "cns", "c"]) {
                for tok in inner.split_whitespace() {
                    let cid = tok
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid constraint '{tok}'")))?;
                    let cstr = self
                        .constraints
                        .get(&cid)
                        .ok_or_else(|| rc_err(111, format!("constraint {cid} not found")))?;
                    let cl = cstr.to_ascii_lowercase().replace(' ', "");
                    if cl.contains("[eta]_cons=0") || cl.contains("eta:_cons=0") {
                        eta_zero = true;
                    } else {
                        return Err(rc_err(
                            198,
                            format!("unsupported constraint '{cstr}' in xtfrontier"),
                        ));
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                panel_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level_opt = Some(parse_level_option(&inner)?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtfrontier", false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            if active_cmd != "xtfrontier" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if is_ti || is_tvd || is_cost || eta_zero || noconstant || panel_opt.is_some() {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let reg = self
                .last_regression
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            self.with_display_level(level_opt, |this| {
                let eff_level = this.level;
                let r_tab = crate::interpreter::parser::build_r_table_with_level(&reg, eff_level);
                this.r_matrices.insert("table".to_string(), r_tab);
                this.r_results.insert("level".to_string(), Cell::Number(eff_level));
                if !quiet {
                    let alpha = 1.0 - eff_level / 100.0;
                    let crit = normal_inv_cdf(1.0 - alpha / 2.0);
                    let model_s = this
                        .e_results
                        .get("model")
                        .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                        .unwrap_or("ti");
                    let title = if model_s == "tvd" {
                        "Time-varying decay inefficiency model"
                    } else {
                        "Time-invariant inefficiency model"
                    };
                    let n_obs = this.e_results.get("N").and_then(Cell::as_number).unwrap_or(reg.n_obs as f64).round() as usize;
                    let n_g = this.e_results.get("N_g").and_then(Cell::as_number).unwrap_or(0.0).round() as usize;
                    let g_min = this.e_results.get("g_min").and_then(Cell::as_number).unwrap_or(0.0).round() as usize;
                    let g_avg = this.e_results.get("g_avg").and_then(Cell::as_number).unwrap_or(f64::NAN);
                    let g_max = this.e_results.get("g_max").and_then(Cell::as_number).unwrap_or(0.0).round() as usize;
                    let ivar = this.e_results.get("ivar").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
                    let chi2_v = this.e_results.get("chi2").and_then(Cell::as_number).unwrap_or(f64::NAN);
                    let ll_v = this.e_results.get("ll").and_then(Cell::as_number).unwrap_or(f64::NAN);
                    let p_v = this.e_results.get("p").and_then(Cell::as_number).unwrap_or(f64::NAN);
                    println!("{title:<48}Number of obs     = {:>9}", coef_table::fmt_int_commas(n_obs));
                    println!("{:<48}Number of groups  = {:>9}", format!("Group variable: {ivar}"), coef_table::fmt_int_commas(n_g));
                    println!("{:<48}Obs per group:", "");
                    println!("{:<48}              min = {:>9}", "", g_min);
                    println!("{:<48}              avg = {:>9.1}", "", g_avg);
                    println!("{:<48}              max = {:>9}", "", g_max);
                    println!("{:<48}Wald chi2({})      = {:>9.2}", "", reg.df_m, chi2_v);
                    println!("Log likelihood = {:<31.4}Prob > chi2       = {:>9.4}", ll_v, p_v);
                    println!("{}", "-".repeat(78));
                    println!(
                        "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                        reg.depvar_name,
                        "Coefficient",
                        "Std. err.",
                        "z",
                        "P>|z|",
                        coef_table::fmt_level(eff_level)
                    );
                    println!("{}", "-".repeat(78));
                    for j in 0..reg.term_names.len() {
                        if matches!(reg.term_names[j].as_str(), "lnsigma2:_cons" | "lgtgamma:_cons" | "mu:_cons" | "eta:_cons") {
                            continue;
                        }
                        let b = reg.coefs[j];
                        let se = reg.ses[j];
                        if b == 0.0 && se == 0.0 {
                            print_omitted_row(&reg.term_names[j]);
                            continue;
                        }
                        let z = if se > 0.0 { b / se } else { 0.0 };
                        let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                        print_coef_row(&reg.term_names[j], b, se, z, pv, b - crit * se, b + crit * se);
                    }
                    for (anc_key, anc_lbl) in [
                        ("mu:_cons", "/mu"),
                        ("eta:_cons", "/eta"),
                        ("lnsigma2:_cons", "/lnsigma2"),
                        ("lgtgamma:_cons", "/lgtgamma"),
                    ] {
                        if let Some(idx) = reg.term_names.iter().position(|n| n == anc_key) {
                            let b = reg.coefs[idx];
                            let se = reg.ses[idx];
                            if b == 0.0 && se == 0.0 && anc_key == "eta:_cons" {
                                print_omitted_row(anc_lbl);
                            } else {
                                let z = if se > 0.0 { b / se } else { 0.0 };
                                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                                print_coef_row(anc_lbl, b, se, z, pv, b - crit * se, b + crit * se);
                            }
                        }
                    }
                    println!("{}", "-".repeat(78));
                    if let (Some(i1), Some(i2)) = (
                        reg.term_names.iter().position(|n| n == "lnsigma2:_cons"),
                        reg.term_names.iter().position(|n| n == "lgtgamma:_cons"),
                    ) {
                        let lns2 = reg.coefs[i1];
                        let lns2_se = reg.ses[i1];
                        let lgtg = reg.coefs[i2];
                        let lgtg_se = reg.ses[i2];
                        let sigma2 = lns2.exp();
                        let se_sigma2 = sigma2 * lns2_se;
                        let gamma = 1.0 / (1.0 + (-lgtg).exp());
                        let dg = gamma * (1.0 - gamma);
                        let se_gamma = dg * lgtg_se;
                        let sigma_u2 = sigma2 * gamma;
                        let sigma_v2 = sigma2 * (1.0 - gamma);
                        let v11 = reg.vcov[i1][i1];
                        let v12 = reg.vcov[i1][i2];
                        let v22 = reg.vcov[i2][i2];
                        let gu = [sigma_u2, sigma2 * dg];
                        let gv = [sigma_v2, -sigma2 * dg];
                        let se_su2 = (gu[0] * gu[0] * v11 + 2.0 * gu[0] * gu[1] * v12 + gu[1] * gu[1] * v22)
                            .max(0.0)
                            .sqrt();
                        let se_sv2 = (gv[0] * gv[0] * v11 + 2.0 * gv[0] * gv[1] * v12 + gv[1] * gv[1] * v22)
                            .max(0.0)
                            .sqrt();
                        let lo_g = 1.0 / (1.0 + (-(lgtg - crit * lgtg_se)).exp());
                        let hi_g = 1.0 / (1.0 + (-(lgtg + crit * lgtg_se)).exp());
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "sigma2", sigma2, se_sigma2, (lns2 - crit * lns2_se).exp(), (lns2 + crit * lns2_se).exp()
                        );
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "gamma", gamma, se_gamma, lo_g, hi_g
                        );
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "sigma_u2", sigma_u2, se_su2, sigma_u2 - crit * se_su2, sigma_u2 + crit * se_su2
                        );
                        println!(
                            "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                            "sigma_v2", sigma_v2, se_sv2, sigma_v2 - crit * se_sv2, sigma_v2 + crit * se_sv2
                        );
                        println!("{}", "-".repeat(78));

                    }
                }
            });
            return Ok(());
        }
        let panel_var = self.resolve_xt_panel_var(panel_opt.as_deref())?;
        let time_var = self.resolve_xt_time_var(None);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtfrontier requires a dependent variable"));
        };
        let (dep_col, dep_name, term_names, terms, _, sample_mask, y, x, pkeys, tvals, _) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            extract_xt_design(
                ds,
                depvar,
                rhs_tokens,
                &panel_var,
                time_var.as_deref(),
                None,
                &mask,
                is_tvd,
            )?
        };
        let k = term_names.len();
        let tv_opt = if time_var.is_some() {
            Some(tvals.as_slice())
        } else {
            None
        };
        let out = fit_xtfrontier_engine(&y, &x, &pkeys, tv_opt, is_tvd, is_cost, eta_zero, noconstant)?;
        // Stata e(b) layout: depvar:xvars, depvar:_cons, lnsigma2:_cons, lgtgamma:_cons, mu:_cons (, eta:_cons)
        let mut pnames = Vec::with_capacity(out.coefs.len());
        for nm in &term_names {
            pnames.push(format!("{dep_name}:{nm}"));
        }
        if !noconstant {
            pnames.push(format!("{dep_name}:_cons"));
        }
        pnames.push("lnsigma2:_cons".to_string());
        pnames.push("lgtgamma:_cons".to_string());
        pnames.push("mu:_cons".to_string());
        if is_tvd {
            pnames.push("eta:_cons".to_string());
        }
        let k_eq = if is_tvd { 5 } else { 4 };
        let mut extra = vec![
            ("model".to_string(), Cell::String(out.model.to_string())),
            (
                "function".to_string(),
                Cell::String(if is_cost { "cost" } else { "production" }.to_string()),
            ),
            ("ivar".to_string(), Cell::String(panel_var.clone())),
            ("chi2type".to_string(), Cell::String("Wald".to_string())),
            ("vce".to_string(), Cell::String("oim".to_string())),
            ("N_g".to_string(), Cell::Number(out.n_g as f64)),
            ("g_min".to_string(), Cell::Number(out.g_min as f64)),
            ("g_avg".to_string(), Cell::Number(out.g_avg)),
            ("g_max".to_string(), Cell::Number(out.g_max as f64)),
            ("Tcon".to_string(), Cell::Number(if out.t_con { 1.0 } else { 0.0 })),
            ("k".to_string(), Cell::Number(pnames.len() as f64)),
            ("k_eq".to_string(), Cell::Number(k_eq as f64)),
            ("k_eq_model".to_string(), Cell::Number(1.0)),
            ("k_dv".to_string(), Cell::Number(1.0)),
            ("df_m".to_string(), Cell::Number(out.df_m as f64)),
            ("ll".to_string(), Cell::Number(out.ll)),
            ("chi2".to_string(), Cell::Number(out.chi2)),
            ("p".to_string(), Cell::Number(out.p)),
            ("sigma2".to_string(), Cell::Number(out.sigma2)),
            ("gamma".to_string(), Cell::Number(out.gamma)),
            ("sigma_u".to_string(), Cell::Number(out.sigma_u)),
            ("sigma_v".to_string(), Cell::Number(out.sigma_v)),
            (
                "converged".to_string(),
                Cell::Number(if out.converged { 1.0 } else { 0.0 }),
            ),
        ];
        if let Some(ref tv) = time_var {
            extra.push(("tvar".to_string(), Cell::String(tv.clone())));
        }

        if !quiet {
            if eta_zero {
                println!(" ( 1)  [eta]_cons = 0");
            }
            let title = if is_tvd {
                "Time-varying decay inefficiency model"
            } else {
                "Time-invariant inefficiency model"
            };
            println!(
                "{title:<48}Number of obs     = {:>9}",
                coef_table::fmt_int_commas(out.n_obs)
            );
            println!(
                "{:<48}Number of groups  = {:>9}",
                format!("Group variable: {panel_var}"),
                coef_table::fmt_int_commas(out.n_g)
            );
            if let Some(ref tv) = time_var {
                println!("{:<48}Obs per group:", format!("Time variable: {tv}"));
            } else {
                println!("{:<48}Obs per group:", "");
            }
            println!("{:<48}              min = {:>9}", "", out.g_min);
            println!("{:<48}              avg = {:>9.1}", "", out.g_avg);
            println!("{:<48}              max = {:>9}", "", out.g_max);
            println!(
                "{:<48}Wald chi2({})      = {:>9.2}",
                "", out.df_m, out.chi2
            );
            println!(
                "Log likelihood = {:<31.4}Prob > chi2       = {:>9.4}",
                out.ll, out.p
            );
            let eff_level_fr = level_opt.unwrap_or(self.level);
            let alpha = 1.0 - eff_level_fr / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            println!("{}", "-".repeat(78));
            println!(
                "{dep_name:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "Coefficient",
                "Std. err.",
                "z",
                "P>|z|",
                coef_table::fmt_level(eff_level_fr)
            );
            println!("{}", "-".repeat(78));
            let cons_flag = usize::from(!noconstant);
            for j in 0..(k + cons_flag) {
                let lbl = if j < k { &term_names[j] } else { "_cons" };
                let b = out.coefs[j];
                let se = out.ses[j];
                let z = if se > 0.0 { b / se } else { 0.0 };
                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                print_coef_row(lbl, b, se, z, pv, b - crit * se, b + crit * se);
            }
            // Ancillary parameters displayed as /mu, (/eta), /lnsigma2, /lgtgamma
            let idx_lns2 = k + cons_flag;
            let idx_lgtg = k + cons_flag + 1;
            let idx_mu = k + cons_flag + 2;
            let show_anc = |lbl: &str, idx: usize| {
                if out.omitted[idx] {
                    print_omitted_row(lbl);
                } else {
                    let b = out.coefs[idx];
                    let se = out.ses[idx];
                    let z = if se > 0.0 { b / se } else { 0.0 };
                    let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                    print_coef_row(lbl, b, se, z, pv, b - crit * se, b + crit * se);
                }
            };
            show_anc("/mu", idx_mu);
            if is_tvd {
                show_anc("/eta", k + cons_flag + 3);
            }
            show_anc("/lnsigma2", idx_lns2);
            show_anc("/lgtgamma", idx_lgtg);
            println!("{}", "-".repeat(78));
            let lns2 = out.coefs[idx_lns2];
            let lns2_se = out.ses[idx_lns2];
            let lgtg = out.coefs[idx_lgtg];
            let lgtg_se = out.ses[idx_lgtg];
            println!(
                "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                "sigma2",
                out.sigma2,
                out.se_sigma2,
                (lns2 - crit * lns2_se).exp(),
                (lns2 + crit * lns2_se).exp()
            );
            let lo_g = 1.0 / (1.0 + (-(lgtg - crit * lgtg_se)).exp());
            let hi_g = 1.0 / (1.0 + (-(lgtg + crit * lgtg_se)).exp());
            println!(
                "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                "gamma", out.gamma, out.se_gamma, lo_g, hi_g
            );
            println!(
                "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                "sigma_u2",
                out.sigma_u2,
                out.se_sigma_u2,
                out.sigma_u2 - crit * out.se_sigma_u2,
                out.sigma_u2 + crit * out.se_sigma_u2
            );
            println!(
                "{:>12}   {:>11.7} {:>10.7}                     {:>10.7}  {:>10.7}",
                "sigma_v2",
                out.sigma_v2,
                out.se_sigma_v2,
                out.sigma_v2 - crit * out.se_sigma_v2,
                out.sigma_v2 + crit * out.se_sigma_v2
            );
            println!("{}", "-".repeat(78));
        }

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: pnames,
            terms,
            coefs: out.coefs,
            ses: out.ses,
            vcov: out.vcov,
            noconstant,
            sample_mask,
            n_obs: out.n_obs,
            df_m: out.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: out.sigma_v,
            f_stat: None,
            ll: Some(out.ll),
            ll_0: None,
            chi2: Some(out.chi2),
            r2_p: None,
            rank: k_eq + k - 1, // wait: store full parameter count for estat ic!
            vce: VceMode::Oim,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        let mut ex = extra;
        // Override rank with free parameter count (7 for tvd, 6 for ti) so estat ic computes exact AIC/BIC!
        let k_ic = (k + usize::from(!noconstant) + 3 + if is_tvd && !eta_zero { 1 } else { 0 }) as f64;
        ex.push(("rank".to_string(), Cell::Number(k_ic)));
        self.with_display_level(level_opt, |this| {
            this.commit_xt_regression(fitted, "xtfrontier", format!("xtfrontier {rest}"), ex, Vec::new());
        });
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 9. Postestimation predict hook for linear [XT] commands
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xt_predict(&mut self, rest: &str) -> Result<bool, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        if self.exec_xt_dynamic_predict(rest)? {
            return Ok(true);
        }
        if self.exec_xt_nonlinear_predict(rest)? {
            return Ok(true);
        }
        if self.exec_xtmlogit_predict(rest)? {
            return Ok(true);
        }
        if self.exec_xt_count_cens_predict(rest)? {
            return Ok(true);
        }
        if self.exec_xtstreg_predict(rest)? {
            return Ok(true);
        }
        if self.exec_xtheckman_predict(rest)? {
            return Ok(true);
        }
        if !matches!(
            cmd.as_str(),
            "xtreg" | "xtregar" | "xtgls" | "xtpcse" | "xtrc" | "xtivreg" | "xthtaylor" | "xtfrontier"
        ) {
            return Ok(false);
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let model = self
            .e_results
            .get("model")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let ivar = self
            .e_results
            .get("ivar")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let tvar = self.e_results.get("tvar").and_then(|c| match c {
            Cell::String(s) => Some(s.clone()),
            _ => None,
        });

        let (main, options) = split_comma(rest.trim());
        let (var_s, qualifiers) = split_qualifiers(main)?;
        let (vtype, newvar) = super::parse_xt_single_predict_var(&var_s)?;
        let mut stat = "xb".to_string();
        let mut group_arg: Option<f64> = None;
        let mut nooffset = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "xb" | "stdp" | "ue" | "xbu" | "u" | "e" | "m" | "te" | "d" | "xbd") {
                stat = low;
            } else if low == "nooffset" || low == "nooff" {
                nooffset = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["group"]) {
                stat = "group".to_string();
                group_arg = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid group({inner})")))?,
                );
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        // Validate disallowed stats across linear XT estimators
        if cmd == "xtivreg" && model == "fd" && matches!(stat.as_str(), "ue" | "xbu" | "u") {
            return Err(rc_err(198, format!("option {stat} not allowed after xtivreg, fd")));
        }
        if matches!(stat.as_str(), "m" | "te") && cmd != "xtfrontier" {
            return Err(rc_err(198, format!("option {stat} not allowed")));
        }
        if matches!(stat.as_str(), "u" | "e" | "ue" | "xbu") && matches!(cmd.as_str(), "xtgls" | "xtpcse" | "xtrc") {
            return Err(rc_err(198, format!("option {stat} not allowed")));
        }
        if matches!(stat.as_str(), "d" | "xbd") && !(cmd == "xtreg" && self.last_xt_absorb.is_some()) {
            return Err(rc_err(198, format!("option {stat} not allowed")));
        }
        let has_absvar = self
            .e_results
            .get("absvar")
            .is_some_and(|c| matches!(c, Cell::String(s) if !s.trim().is_empty()));
        if cmd == "xtreg"
            && has_absvar
            && self.last_xt_absorb.is_none()
            && matches!(stat.as_str(), "u" | "e" | "ue" | "xbu")
        {
            return Err(rc_err(198, format!("option {stat} not allowed after nosigmau")));
        }
        if stat == "group" && cmd != "xtrc" {
            return Err(rc_err(198, "option group() not allowed"));
        }

        let k = reg.terms.len();
        let is_cre = cmd == "xtreg" && model == "cre" && reg.coefs.len() == 2 * k + 1;
        let has_cons = reg.coefs.len() > k && !reg.noconstant
            || (reg.term_names.len() > k && reg.term_names[k] == "_cons")
            || is_cre
            || (cmd == "xtfrontier" && reg.coefs.len() > k);
        let cons_idx = k;
        let cons = if has_cons && cons_idx < reg.coefs.len() {
            reg.coefs[cons_idx]
        } else {
            0.0
        };

        let vals = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let n = ds.row_count();
            let pcol = ds.variable_index(&ivar);

            // Helper: evaluate a single term (handling TS ops like `D1.w`, `LD.n`, `L2D.n` directly on `ds`)
            let eval_term_xt = |r: usize, j: usize| -> Option<f64> {
                if let Some(tname) = reg.term_names.get(j) {
                    if let Some((op, ord, base)) = crate::dataset::parse_ts_op(tname) {
                        if let Ok(bcol) = ds.column_index(base) {
                            return crate::dataset::eval_ts_op(
                                ds,
                                r,
                                Some(&ivar),
                                tvar.as_deref(),
                                bcol,
                                op,
                                ord,
                            )
                            .ok()
                            .and_then(|c| c.as_number());
                        }
                    } else if let Some((l_part, base)) = tname.split_once('.') {
                        let ll = l_part.to_ascii_uppercase();
                        if let Some(l_ord_s) = ll.strip_prefix('L').and_then(|s| s.strip_suffix('D')) {
                            let l_ord = if l_ord_s.is_empty() {
                                1usize
                            } else {
                                l_ord_s.parse::<usize>().unwrap_or(1)
                            };
                            if let Ok(bcol) = ds.column_index(base) {
                                let c0 = crate::dataset::eval_ts_op(
                                    ds, r, Some(&ivar), tvar.as_deref(), bcol, 'L', l_ord,
                                )
                                .ok()
                                .and_then(|c| c.as_number())?;
                                let c1 = crate::dataset::eval_ts_op(
                                    ds, r, Some(&ivar), tvar.as_deref(), bcol, 'L', l_ord + 1,
                                )
                                .ok()
                                .and_then(|c| c.as_number())?;
                                return Some(c0 - c1);
                            }
                        }
                    }
                }
                reg.terms.get(j).and_then(|t| t.eval(&ds.rows[r]))
            };

            // For xtreg, cre: precompute panel means xbar_i (from e(sample), fallback for out-of-sample panels)
            let cre_xbar: BTreeMap<PanelKey, Vec<f64>> = if is_cre {
                let pc = pcol.ok_or_else(|| rc_err(459, "panel variable not found"))?;
                let mut acc_es: BTreeMap<PanelKey, (Vec<f64>, usize)> = BTreeMap::new();
                let mut acc_all: BTreeMap<PanelKey, (Vec<f64>, usize)> = BTreeMap::new();
                for r in 0..n {
                    let Some(pk) = PanelKey::from_cell(&ds.rows[r][pc]) else { continue };
                    let mut xr = Vec::with_capacity(k);
                    let mut ok = true;
                    for j in 0..k {
                        if let Some(v) = eval_term_xt(r, j) {
                            xr.push(v);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    if reg.sample_mask.get(r).copied().unwrap_or(false) {
                        let e = acc_es.entry(pk.clone()).or_insert_with(|| (vec![0.0; k], 0));
                        for j in 0..k {
                            e.0[j] += xr[j];
                        }
                        e.1 += 1;
                    }
                    let ea = acc_all.entry(pk).or_insert_with(|| (vec![0.0; k], 0));
                    for j in 0..k {
                        ea.0[j] += xr[j];
                    }
                    ea.1 += 1;
                }
                let mut out_m = BTreeMap::new();
                for (pk, (sums, cnt)) in acc_all {
                    let (s, c) = acc_es.remove(&pk).unwrap_or((sums, cnt));
                    if c > 0 {
                        out_m.insert(pk, s.into_iter().map(|v| v / (c as f64)).collect());
                    }
                }
                out_m
            } else {
                BTreeMap::new()
            };

            // Helper: evaluate xb at row r (or with override coef vector b)
            let eval_xb = |r: usize, b: &[f64], c0: f64| -> Option<f64> {
                let mut s = c0;
                for j in 0..k {
                    s += eval_term_xt(r, j)? * b[j];
                }
                if is_cre {
                    let pc = pcol?;
                    let pk = PanelKey::from_cell(&ds.rows[r][pc])?;
                    let xm = cre_xbar.get(&pk)?;
                    for j in 0..k {
                        s += xm[j] * b[k + 1 + j];
                    }
                }
                if !nooffset {
                    if let Some(oc) = reg.offset_col {
                        s += ds.rows[r][oc].as_number()?;
                    }
                }
                Some(s)
            };

            if stat == "group" && cmd == "xtrc" {
                let gval = group_arg.unwrap_or(1.0);
                let bi_mat = self
                    .e_matrices
                    .get("beta_i")
                    .ok_or_else(|| rc_err(301, "e(beta_i) not found"))?;
                let gi = bi_mat
                    .row_names
                    .iter()
                    .position(|rn| rn.parse::<f64>().is_ok_and(|v| (v - gval).abs() < 1e-9))
                    .ok_or_else(|| rc_err(198, format!("group {gval} not found")))?;
                let row_b = &bi_mat.data[gi * bi_mat.cols..(gi + 1) * bi_mat.cols];
                let c0 = if row_b.len() > k { row_b[k] } else { 0.0 };
                (0..n)
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        match eval_xb(r, row_b, c0) {
                            Some(v) => Cell::Number(v),
                            None => Cell::Missing,
                        }
                    })
                    .collect::<Vec<_>>()
            } else if stat == "stdp" {
                (0..n)
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        let mut x = Vec::with_capacity(if is_cre { 2 * k + 1 } else { k + 1 });
                        for j in 0..k {
                            let Some(v) = eval_term_xt(r, j) else {
                                return Cell::Missing;
                            };
                            x.push(v);
                        }
                        if is_cre {
                            let Some(pc) = pcol else { return Cell::Missing };
                            let Some(pk) = PanelKey::from_cell(&ds.rows[r][pc]) else {
                                return Cell::Missing;
                            };
                            let Some(xm) = cre_xbar.get(&pk) else {
                                return Cell::Missing;
                            };
                            x.push(1.0);
                            x.extend_from_slice(xm);
                        } else if has_cons && x.len() < reg.vcov.len() {
                            x.push(1.0);
                        }
                        let p = x.len().min(reg.vcov.len());
                        let mut q = 0.0;
                        for a in 0..p {
                            for b in 0..p {
                                q += x[a] * reg.vcov[a][b] * x[b];
                            }
                        }
                        Cell::Number(q.max(0.0).sqrt())
                    })
                    .collect::<Vec<_>>()
            } else if cmd == "xtfrontier" && matches!(stat.as_str(), "u" | "m" | "te") {
                let pc = pcol.ok_or_else(|| rc_err(459, "panel variable not found"))?;
                let tc = tvar.as_ref().and_then(|tv| ds.variable_index(tv));
                let is_tvd = model == "tvd";
                let is_cost = matches!(
                    self.e_results.get("function"),
                    Some(Cell::String(s)) if s == "cost"
                );
                let anc_base = k + usize::from(!reg.noconstant);
                let lns2 = reg.coefs[anc_base];
                let lgtg = reg.coefs[anc_base + 1];
                let mu = reg.coefs[anc_base + 2];
                let eta = if is_tvd && reg.coefs.len() > anc_base + 3 {
                    reg.coefs[anc_base + 3]
                } else {
                    0.0
                };
                let sigma2 = lns2.exp();
                let gamma = 1.0 / (1.0 + (-lgtg).exp());
                let sigma_u2 = gamma * sigma2;
                let sigma_v2 = (1.0 - gamma) * sigma2;
                let mut rows_ok = Vec::new();
                let mut yv = Vec::new();
                let mut xv = Vec::new();
                let mut pks = Vec::new();
                let mut tvs = Vec::new();
                for r in 0..n {
                    if !mask[r] {
                        continue;
                    }
                    let Some(yy) = ds.rows[r][reg.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(pk) = PanelKey::from_cell(&ds.rows[r][pc]) else {
                        continue;
                    };
                    let mut xrow = Vec::with_capacity(k);
                    let mut ok = true;
                    for t in &reg.terms {
                        match t.eval(&ds.rows[r]) {
                            Some(v) => xrow.push(v),
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                    rows_ok.push(r);
                    yv.push(yy);
                    xv.push(xrow);
                    pks.push(pk);
                    tvs.push(tc.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(0.0));
                }
                let (u_v, m_v, te_v) = xtfrontier_predict_ume(
                    &yv,
                    &xv,
                    &pks,
                    if tc.is_some() { Some(&tvs) } else { None },
                    &reg.coefs[..k],
                    cons,
                    sigma_u2,
                    sigma_v2,
                    mu,
                    eta,
                    is_tvd,
                    is_cost,
                );
                let mut out = vec![Cell::Missing; n];
                let src = match stat.as_str() {
                    "u" => &u_v,
                    "m" => &m_v,
                    _ => &te_v,
                };
                for (idx, &r) in rows_ok.iter().enumerate() {
                    if src[idx].is_finite() {
                        out[r] = Cell::Number(src[idx]);
                    }
                }
                out
            } else if cmd == "xtivreg" && model == "fd" && stat == "e" {
                // First-differenced residual D.y - xb_fd
                let tc = tvar.as_ref().and_then(|tv| ds.variable_index(tv));
                let mut out = vec![Cell::Missing; n];
                for r in 0..n {
                    if !mask[r] || !reg.sample_mask[r] {
                        continue;
                    }
                    let dy = crate::dataset::eval_ts_op(
                        ds,
                        r,
                        Some(&ivar),
                        tc.map(|_| tvar.as_deref().unwrap()),
                        reg.depvar_col,
                        'D',
                        1,
                    )
                    .ok()
                    .and_then(|c| c.as_number());
                    let xb = eval_xb(r, &reg.coefs, cons);
                    if let (Some(a), Some(b)) = (dy, xb) {
                        out[r] = Cell::Number(a - b);
                    }
                }
                out
            } else if matches!(stat.as_str(), "xb" | "ue" | "xbu" | "u" | "e" | "d" | "xbd") {
                let abs_state = if cmd == "xtreg" { self.last_xt_absorb.as_ref() } else { None };
                // Compute u_i on estimation sample (use APM-decomposed panel_u when absorb() is active)
                let mut u_map: BTreeMap<PanelKey, f64> = BTreeMap::new();
                if matches!(stat.as_str(), "xbu" | "u" | "e") {
                    if let Some(abs) = abs_state {
                        for (pk, &ug) in &abs.panel_u {
                            u_map.insert(pk.clone(), ug);
                        }
                    } else {
                        let pc = pcol.ok_or_else(|| rc_err(459, "panel variable not found"))?;
                        let mut sum_map: BTreeMap<PanelKey, (f64, usize)> = BTreeMap::new();
                        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                            if !in_s {
                                continue;
                            }
                            let Some(pk) = PanelKey::from_cell(&ds.rows[r][pc]) else {
                                continue;
                            };
                            let Some(yv) = ds.rows[r][reg.depvar_col].as_number() else {
                                continue;
                            };
                            let Some(xb) = eval_xb(r, &reg.coefs, cons) else {
                                continue;
                            };
                            let e = sum_map.entry(pk).or_insert((0.0, 0));
                            e.0 += yv - xb;
                            e.1 += 1;
                        }
                        for (pk, (s, c)) in sum_map {
                            u_map.insert(pk, s / (c as f64));
                        }
                    }
                }
                let mut out = vec![Cell::Missing; n];
                for r in 0..n {
                    if !mask[r] {
                        continue;
                    }
                    let starred = matches!(stat.as_str(), "u" | "e" | "d" | "xbd");
                    if starred && !reg.sample_mask[r] {
                        continue;
                    }
                    let Some(xb) = eval_xb(r, &reg.coefs, cons) else {
                        continue;
                    };
                    let d_val = abs_state.and_then(|abs| abs.obs_d.get(r).copied().flatten());
                    let val = match stat.as_str() {
                        "xb" => Some(xb),
                        "d" => d_val,
                        "xbd" => d_val.map(|dv| xb + dv),
                        "ue" => {
                            let yv = ds.rows[r][reg.depvar_col].as_number();
                            if abs_state.is_some() {
                                match (yv, d_val) {
                                    (Some(yy), Some(dv)) => Some(yy - xb - dv),
                                    _ => None,
                                }
                            } else {
                                yv.map(|yy| yy - xb)
                            }
                        }
                        "u" => pcol
                            .and_then(|pc| PanelKey::from_cell(&ds.rows[r][pc]))
                            .and_then(|pk| u_map.get(&pk).copied()),
                        "xbu" => pcol
                            .and_then(|pc| PanelKey::from_cell(&ds.rows[r][pc]))
                            .and_then(|pk| u_map.get(&pk).copied())
                            .map(|u| xb + u),
                        "e" => {
                            let yv = ds.rows[r][reg.depvar_col].as_number();
                            let u = pcol
                                .and_then(|pc| PanelKey::from_cell(&ds.rows[r][pc]))
                                .and_then(|pk| u_map.get(&pk).copied());
                            if abs_state.is_some() {
                                match (yv, u, d_val) {
                                    (Some(yy), Some(uu), Some(dv)) => Some(yy - xb - uu - dv),
                                    _ => None,
                                }
                            } else {
                                match (yv, u) {
                                    (Some(yy), Some(uu)) => Some(yy - xb - uu),
                                    _ => None,
                                }
                            }
                        }
                        _ => None,
                    };
                    if let Some(v) = val {
                        out[r] = Cell::Number(v);
                    }
                }
                out
            } else {
                vec![Cell::Missing; n]
            }
        };

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if ds.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        ds.add_variable(newvar, vtype, vals)?;
        Ok(true)
    }

    /// Return true when a term name (or any `#`-separated factor) carries a Stata TS operator.
    fn term_has_ts_op(name: &str) -> bool {
        name.split('#').any(|part| {
            let clean = part
                .split_once('.')
                .and_then(|(pfx, rest)| {
                    if pfx.eq_ignore_ascii_case("c") {
                        Some(rest)
                    } else {
                        None
                    }
                })
                .unwrap_or(part);
            if crate::dataset::parse_ts_op(clean).is_some() {
                return true;
            }
            if let Some((op, _)) = clean.split_once('.') {
                let up = op.to_ascii_uppercase();
                let mut bytes = up.bytes();
                if matches!(bytes.next(), Some(b'L' | b'F' | b'D' | b'S'))
                    && bytes.all(|b| b.is_ascii_digit() || matches!(b, b'L' | b'F' | b'D' | b'S'))
                {
                    return true;
                }
            }
            false
        })
    }

    /// Materialize TS-operator columns on a temporary dataset clone when `margins`
    /// or `estat summarize` runs after `xtivreg`, `xtabond`/`xtdpd`/`xtdpdsys`, or `xtreg, cre`.
    pub(in crate::interpreter) fn prepare_xt_ts_dataset_for_margins(
        &self,
        reg: &mut FittedRegression,
    ) -> Result<Option<Dataset>, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let model = self
            .e_results
            .get("model")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let is_cre = cmd == "xtreg" && model == "cre" && reg.coefs.len() == 2 * reg.terms.len() + 1;
        let is_dpd = matches!(cmd, "xtabond" | "xtdpd" | "xtdpdsys");
        let is_xtvar = cmd == "xtvar";
        let is_xtiv_fd = cmd == "xtivreg" && model == "fd";
        let is_xtiv_ts = cmd == "xtivreg" && reg.term_names.iter().any(|n| Self::term_has_ts_op(n));
        let is_xt_lin_ts = matches!(
            cmd,
            "xtreg" | "xtregar" | "xtgls" | "xtpcse" | "xtrc" | "xthtaylor" | "xtfrontier"
        ) && (reg.term_names.iter().any(|n| Self::term_has_ts_op(n))
            || Self::term_has_ts_op(&reg.depvar_name));
        if !is_xtiv_fd && !is_xtiv_ts && !is_dpd && !is_cre && !is_xtvar && !is_xt_lin_ts {
            return Ok(None);
        }
        let ivar = self
            .e_results
            .get("ivar")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let tvar = self.e_results.get("tvar").and_then(|c| match c {
            Cell::String(s) => Some(s.clone()),
            _ => None,
        });
        let Some(ds_ro) = self.dataset.as_ref() else {
            return Ok(None);
        };
        let mut ds = ds_ro.clone();
        let n = ds.row_count();
        if is_cre {
            let pc = ds.column_index(&ivar)?;
            let k = reg.terms.len();
            let mut acc_es: BTreeMap<PanelKey, (Vec<f64>, usize)> = BTreeMap::new();
            let mut acc_all: BTreeMap<PanelKey, (Vec<f64>, usize)> = BTreeMap::new();
            for r in 0..n {
                let Some(pk) = PanelKey::from_cell(&ds.rows[r][pc]) else { continue };
                let mut xr = Vec::with_capacity(k);
                let mut ok = true;
                for t in &reg.terms {
                    if let Some(v) = t.eval(&ds.rows[r]) {
                        xr.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    if reg.sample_mask.get(r).copied().unwrap_or(false) {
                        let e = acc_es.entry(pk.clone()).or_insert_with(|| (vec![0.0; k], 0));
                        for j in 0..k {
                            e.0[j] += xr[j];
                        }
                        e.1 += 1;
                    }
                    let ea = acc_all.entry(pk).or_insert_with(|| (vec![0.0; k], 0));
                    for j in 0..k {
                        ea.0[j] += xr[j];
                    }
                    ea.1 += 1;
                }
            }
            let mut acc: BTreeMap<PanelKey, (Vec<f64>, usize)> = BTreeMap::new();
            for (pk, (sums, cnt)) in acc_all {
                acc.insert(pk.clone(), acc_es.remove(&pk).unwrap_or((sums, cnt)));
            }
            for j in 0..k {
                let mut col_vals = vec![Cell::Missing; n];
                for r in 0..n {
                    if let Some(pk) = PanelKey::from_cell(&ds.rows[r][pc]) {
                        if let Some((sums, cnt)) = acc.get(&pk) {
                            if *cnt > 0 {
                                col_vals[r] = Cell::Number(sums[j] / (*cnt as f64));
                            }
                        }
                    }
                }
                let col_idx = ds.variables.len();
                ds.add_variable(format!("__xtm_cre_{j}"), VariableType::Double, col_vals)?;
                reg.terms.push(DesignTerm::Continuous(col_idx));
            }
            reg.noconstant = false;
            return Ok(Some(ds));
        }
        if is_xtiv_fd || is_xt_lin_ts {
            if let Some((pfx, base)) = reg.depvar_name.split_once('.').filter(|(p, _)| parse_compound_ts_prefix(p).is_some()) {
                let (ops, _) = parse_compound_ts_prefix(pfx).unwrap();
                let bcol = ds.column_index(base)?;
                let v = eval_compound_ts_col(&ds, Some(&ivar), tvar.as_deref(), bcol, &ops)?;
                let dep_idx = ds.variables.len();
                ds.add_variable("__xtm_dep_ts".to_string(), VariableType::Double, v)?;
                reg.depvar_col = dep_idx;
            }
        }
        let k = reg.terms.len();
        let strip_eq = |s: &str| -> String {
            s.split_once(':')
                .map(|(_, r)| r.to_string())
                .unwrap_or_else(|| s.to_string())
        };
        for j in 0..k {
            let Some(tname) = reg.term_names.get(j).cloned() else {
                continue;
            };
            let tname_base = if is_xtvar {
                strip_eq(&tname).to_string()
            } else {
                tname.clone()
            };
            let vals: Option<Vec<Cell>> = {
                let clean = tname_base
                    .strip_prefix("c.")
                    .or_else(|| tname_base.strip_prefix("C."))
                    .unwrap_or(&tname_base);
                match clean.split_once('.') {
                    Some((pfx, base)) if !clean.contains('#') => {
                        if let Some((ops, _)) = parse_compound_ts_prefix(pfx) {
                            let bcol = ds.column_index(base)?;
                            Some(eval_compound_ts_col(&ds, Some(&ivar), tvar.as_deref(), bcol, &ops)?)
                        } else {
                            None
                        }
                    }
                    _ => None,
                }
            };
            if let Some(v) = vals {
                let tmp = format!("__xtm_ts_{j}");
                let col_idx = ds.variables.len();
                ds.add_variable(tmp, VariableType::Double, v)?;
                reg.terms[j] = DesignTerm::Continuous(col_idx);
            }
        }
        Ok(Some(ds))
    }

    /// Reject disallowed `margins, predict(...)` options for linear `[XT]` models.
    pub(in crate::interpreter) fn check_xt_margins_predict(
        &self,
        predict_opt: Option<&str>,
    ) -> Result<(), String> {
        let Some(p) = predict_opt else {
            return Ok(());
        };
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let pl = p.trim().to_ascii_lowercase();
        if matches!(
            cmd,
            "xtreg"
                | "xtregar"
                | "xtgls"
                | "xtpcse"
                | "xtrc"
                | "xtivreg"
                | "xthtaylor"
                | "xtfrontier"
                | "xtabond"
                | "xtdpd"
                | "xtdpdsys"
        ) && (pl != "xb" && !pl.is_empty())
        {
            return Err(rc_err(
                198,
                format!("option predict({p}) not allowed with margins after {cmd}"),
            ));
        }
        Ok(())
    }
}

fn terms_len_plus_1(df_m: usize) -> usize {
    df_m + 1
}

/// Suppress unused warnings for helpers reused across waves.
#[allow(dead_code)]
fn _keep_imports() {
    let _ = (chi2_sf, f_sf, diag_sqrt, is_string_var);
}
