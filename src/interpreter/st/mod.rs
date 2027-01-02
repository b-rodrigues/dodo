//! Thin interpreter handlers for Stata 19 `[ST]` Survival Analysis commands.

mod cox;
mod crreg;
mod interval;
mod nonparam;
mod postest;
mod streg;

use std::collections::{BTreeMap, BTreeSet};

use crate::dataset::{Cell, Dataset};
use dta::stata::dta::variable_type::VariableType;
use crate::expression::evaluate;
use crate::interpreter::coef_table::{fmt_g, fmt_int_commas};
use crate::interpreter::parser::split_weight_clause;
use crate::interpreter::{
    parse_numlist, parse_paren_option, rc_err, split_comma, split_names, split_option_tokens,
    split_qualifiers, Interpreter,
};
use crate::output::println;
use crate::regression::WeightKind;
use crate::st::data_mgmt::{
    apply_cttost, apply_stbase, apply_stfill, apply_stjoin, compute_stdescribe, compute_stvary,
    format_stdescribe_table, format_stvary_table,
};
use crate::st::{
    cell_key, clear_all_st_chars, compute_km_table, extract_surv_obs, fmt_cell_labeled,
    format_st_show_lines, get_ds_char, is_st_dataset, require_st_cols, st_id_col, CtSettings,
    StSettings,
};

fn compact_numeric_type(vals: &[Cell]) -> VariableType {
    let mut min_v = f64::INFINITY;
    let mut max_v = f64::NEG_INFINITY;
    let mut all_int = true;
    let mut any_nonmiss = false;
    for c in vals {
        if let Some(v) = c.as_number() {
            any_nonmiss = true;
            if v.fract() != 0.0 || !v.is_finite() {
                all_int = false;
            }
            if v < min_v {
                min_v = v;
            }
            if v > max_v {
                max_v = v;
            }
        }
    }
    if !any_nonmiss {
        return VariableType::Byte;
    }
    if all_int {
        if min_v >= -127.0 && max_v <= 100.0 {
            VariableType::Byte
        } else if min_v >= -32767.0 && max_v <= 32740.0 {
            VariableType::Int
        } else if min_v >= -2_147_483_647.0 && max_v <= 2_147_483_620.0 {
            VariableType::Long
        } else {
            VariableType::Double
        }
    } else {
        VariableType::Double
    }
}

fn fmt_st_val(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    if v.fract().abs() < 1e-10 && v.abs() < 1e12 {
        return format_with_commas_f64(v);
    }
    let s = fmt_g(v, 9);
    if v.abs() >= 1000.0 && !s.contains('e') && !s.contains('E') {
        if let Some((ip, fp)) = s.split_once('.') {
            if let Ok(iv) = ip.replace('-', "").parse::<usize>() {
                let sign = if ip.starts_with('-') { "-" } else { "" };
                return format!("{sign}{}.{}", fmt_int_commas(iv), fp);
            }
        }
    }
    s
}

fn format_with_commas_f64(v: f64) -> String {
    let neg = v < 0.0;
    let iv = v.abs().round() as usize;
    if neg {
        format!("-{}", fmt_int_commas(iv))
    } else {
        fmt_int_commas(iv)
    }
}

fn weight_kind_str(wk: WeightKind) -> &'static str {
    match wk {
        WeightKind::FWeight => "fweight",
        WeightKind::IWeight => "iweight",
        WeightKind::PWeight => "pweight",
        WeightKind::AWeight => "aweight",
    }
}

#[derive(Debug, Clone)]
enum StEventSpec {
    TimeExpr(String),
    VarNonzero(String),
    VarEquals(String, Vec<f64>),
    Failure,
}

fn parse_event_spec(raw: &str, opt_name: &str) -> Result<(StEventSpec, bool), String> {
    let mut t = raw.trim();
    let mut use_min = false;
    if let Some(stripped) = t.strip_suffix(" min") {
        t = stripped.trim();
        use_min = true;
    }
    if opt_name == "exit" && t.eq_ignore_ascii_case("failure") {
        return Ok((StEventSpec::Failure, use_min));
    }
    if let Some((first, after)) = t.split_once(char::is_whitespace) {
        if first.eq_ignore_ascii_case("time") {
            let expr = after.trim();
            if expr.is_empty() {
                return Err(rc_err(
                    198,
                    format!("{opt_name}(time ...) requires an expression"),
                ));
            }
            return Ok((StEventSpec::TimeExpr(expr.to_string()), use_min));
        }
    }
    if let Some((lhs, _)) = t.split_once("!=") {
        let vname = lhs.trim();
        let norm = t.replace(' ', "");
        if norm.ends_with("!=0&") || norm.contains(&format!("{vname}!=0&{vname}<.")) {
            return Ok((StEventSpec::VarNonzero(vname.to_string()), use_min));
        }
    }
    if let Some(p) = t.find(['=', '!', '<', '>', '~']) {
        let op_end = if t[p..].starts_with("==") { p + 2 } else { p + 1 };
        if !t[p..op_end].chars().all(|c| c == '=') {
            return Err(rc_err(
                198,
                format!("invalid {opt_name}({raw}): only = or == numlist is allowed"),
            ));
        }
        let vname = t[..p].trim();
        if vname.is_empty() {
            return Err(rc_err(
                198,
                format!("invalid {opt_name}({raw}): variable name required"),
            ));
        }
        let rhs = t[op_end..].trim();
        let vals = parse_numlist(rhs)
            .and_then(|v| {
                v.iter()
                    .map(|s| s.parse::<f64>().map_err(|e| e.to_string()))
                    .collect::<Result<Vec<f64>, String>>()
            })
            .map_err(|_| rc_err(198, format!("invalid numlist in {opt_name}({raw})")))?;
        if vals.is_empty() {
            return Err(rc_err(198, format!("invalid numlist in {opt_name}({raw})")));
        }
        return Ok((StEventSpec::VarEquals(vname.to_string(), vals), use_min));
    }
    if t.is_empty() {
        return Err(rc_err(198, format!("{opt_name}() requires a specification")));
    }
    Ok((StEventSpec::VarNonzero(t.to_string()), use_min))
}

impl Interpreter {
    fn eval_st_expr_num(&self, ds: &Dataset, row: usize, expr: &str) -> Option<f64> {
        let trimmed = expr.trim();
        if trimmed == "." {
            return None;
        }
        if let Ok(v) = trimmed.parse::<f64>() {
            return Some(v);
        }
        if let Some(col) = ds.variable_index(trimmed) {
            return ds.rows[row][col].as_number();
        }
        let env = self.row_env(ds, row);
        evaluate(trimmed, &env).ok().and_then(|c| c.as_number())
    }

    // -----------------------------------------------------------------------
    // `st` / `stset` / `streset` / `st_is` / `st_show` / `st_ct`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_st_display(&self, quiet: bool) -> Result<(), String> {
        self.exec_stset_v2_display(quiet)
    }

    pub(in crate::interpreter) fn exec_stset_v2_display(&self, quiet: bool) -> Result<(), String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
        let id_col = st_id_col(ds);
        let settings = StSettings::read(ds);
        let n_tot = ds.row_count();
        let mut n_rem = 0usize;
        let mut n_fail = 0usize;
        let mut risk = 0.0_f64;
        let mut min_t0 = f64::INFINITY;
        let mut max_t = f64::NEG_INFINITY;
        let mut subjects = BTreeSet::new();
        let mut multi_rec = false;
        let mut max_fail_per_subj = 0usize;
        let mut fail_by_subj: BTreeMap<String, usize> = BTreeMap::new();
        let w_col = crate::st::st_weight_col(ds).map(|(_, c)| c);
        let mut weighted_obs = 0.0_f64;
        let mut prob_err_same_instant = 0usize;
        if let Some(ic) = id_col {
            let mut seen_t: BTreeSet<(String, i64)> = BTreeSet::new();
            for row in &ds.rows {
                if row[st_col].as_number() == Some(1.0) {
                    continue;
                }
                if let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) {
                    if (t - t0).abs() <= 1e-12 {
                        let k = (cell_key(&row[ic]), (t * 1e6).round() as i64);
                        if seen_t.insert(k) {
                            prob_err_same_instant += 1;
                        }
                    }
                }
            }
            if prob_err_same_instant == 0 {
                // Also detect duplicate raw timevar records for the same id
                if let Some(ref s) = settings {
                    if let Some(tv_col) = ds.variable_index(&s.timevar) {
                        let mut by_id_t: BTreeMap<(String, String), usize> = BTreeMap::new();
                        for row in &ds.rows {
                            if let (Some(t), true) = (row[tv_col].as_number(), row[st_col].as_number() != Some(1.0)) {
                                let k = (cell_key(&row[ic]), format!("{t:.9}"));
                                *by_id_t.entry(k).or_insert(0) += 1;
                            }
                        }
                        prob_err_same_instant = by_id_t
                            .values()
                            .filter(|&&c| c > 1)
                            .sum::<usize>();
                    }
                }
            }
        }

        for (r, row) in ds.rows.iter().enumerate() {
            if row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t), Some(t0)) = (row[t_col].as_number(), row[t0_col].as_number()) else {
                continue;
            };
            let w = w_col
                .and_then(|wc| row[wc].as_number())
                .filter(|&v| v > 0.0 && v.is_finite())
                .unwrap_or(1.0);
            let d = row[d_col].as_number().unwrap_or(0.0) != 0.0;
            n_rem += 1;
            weighted_obs += w;
            if d {
                n_fail += if w_col.is_some() { w.round() as usize } else { 1 };
            }
            risk += (t - t0).max(0.0) * w;
            if t0 < min_t0 {
                min_t0 = t0;
            }
            if t > max_t {
                max_t = t;
            }
            let key = match id_col {
                Some(ic) => cell_key(&row[ic]),
                None => r.to_string(),
            };
            if !subjects.insert(key.clone()) {
                multi_rec = true;
            }
            if d {
                let cnt = fail_by_subj.entry(key).or_insert(0);
                *cnt += 1;
                if *cnt > max_fail_per_subj {
                    max_fail_per_subj = *cnt;
                }
            }
        }
        if !quiet {
            let excl = n_tot.saturating_sub(n_rem);
            let time_var = settings
                .as_ref()
                .map(|s| s.timevar.clone())
                .unwrap_or_else(|| "_t".to_string());
            let fail_desc = settings
                .as_ref()
                .and_then(|s| s.fail_desc.clone())
                .or_else(|| {
                    settings
                        .as_ref()
                        .and_then(|s| s.fail_var.as_ref().map(|v| format!("{v}!=0 & {v}<.")))
                })
                .unwrap_or_else(|| format!("(assumed to fail at time={time_var})"));
            let exit_desc = settings
                .as_ref()
                .and_then(|s| s.exit_desc.clone())
                .unwrap_or_else(|| "failure".to_string());
            let t0_label = settings
                .as_ref()
                .and_then(|s| s.time0_var.clone())
                .unwrap_or_else(|| {
                    if id_col.is_some() {
                        format!("{time_var}[_n-1]")
                    } else {
                        "0".to_string()
                    }
                });
            if let Some(cmd) = settings.as_ref().and_then(|s| s.cmd_desc.as_deref()) {
                println!("-> {cmd}");
            } else {
                println!("-> stset {time_var}");
            }
            println!("Survival-time data settings");
            if let Some(idv) = settings.as_ref().and_then(|s| s.id_var.as_deref()) {
                println!("           ID variable: {idv}");
            }
            println!("         Failure event: {fail_desc}");
            println!("Observed time interval: ({t0_label}, {time_var}]");
            println!("     Exit on or before: {exit_desc}");
            if let Some(orig) = settings.as_ref().and_then(|s| s.origin_desc.as_deref()) {
                println!("                Origin: {orig}");
            }
            if let Some(ent) = settings.as_ref().and_then(|s| s.enter_desc.as_deref()) {
                println!("    Enter on or after: {ent}");
            }
            if let Some(s) = settings.as_ref() {
                if let (Some(wt), Some(wv)) = (&s.weight_type, &s.weight_var) {
                    let wfull = match wt.as_str() {
                        "fw" => "fweight",
                        "iw" => "iweight",
                        "pw" => "pweight",
                        "aw" => "aweight",
                        other => other,
                    };
                    println!("                Weight: [{wfull}={wv}]");
                }
            }
            println!();
            println!("{:>10}  total observations", fmt_int_commas(n_tot));
            if prob_err_same_instant > 0 {
                println!(
                    "{:>10}  multiple records at same instant                  PROBABLE ERROR",
                    fmt_int_commas(prob_err_same_instant)
                );
            } else {
                println!("{:>10}  exclusions", fmt_int_commas(excl));
            }
            println!();
            if w_col.is_some() {
                println!(
                    "{:>10}  physical observations remaining, equal to",
                    fmt_int_commas(n_rem)
                );
                println!(
                    "{:>10}  weighted observations, representing",
                    fmt_st_val(weighted_obs)
                );
            } else {
                println!("{:>10}  observations remaining, representing", fmt_int_commas(n_rem));
            }
            if id_col.is_some() {
                println!("{:>10}  subjects", fmt_int_commas(subjects.len()));
                if max_fail_per_subj > 1 {
                    println!(
                        "{:>10}  failures in multiple-failure-per-subject data",
                        fmt_int_commas(n_fail)
                    );
                } else {
                    println!(
                        "{:>10}  failures in single-failure-per-subject data",
                        fmt_int_commas(n_fail)
                    );
                }
            } else if multi_rec {
                println!("{:>10}  failures", fmt_int_commas(n_fail));
            } else {
                println!(
                    "{:>10}  failures in single-record/single-failure data",
                    fmt_int_commas(n_fail)
                );
            }
            println!(
                "{:>10}  total analysis time at risk and under observation",
                fmt_st_val(risk)
            );
            println!(
                "                                                At risk from t = {:>10}",
                fmt_st_val(if min_t0.is_finite() { min_t0.min(0.0) } else { 0.0 })
            );
            println!(
                "                                     Earliest observed entry t = {:>10}",
                fmt_st_val(if min_t0.is_finite() { min_t0 } else { 0.0 })
            );
            println!(
                "                                          Last observed exit t = {:>10}",
                fmt_st_val(if max_t.is_finite() { max_t } else { 0.0 })
            );
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stset_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut fail_spec: Option<StEventSpec> = None;
        let mut fail_var: Option<String> = None;
        let mut fail_desc: Option<String> = None;
        let mut id_var: Option<String> = None;
        let mut time0_var: Option<String> = None;
        let mut enter_spec: Option<StEventSpec> = None;
        let mut enter_desc: Option<String> = None;
        let mut origin_spec: Option<(StEventSpec, bool)> = None;
        let mut origin_desc: Option<String> = None;
        let mut exit_spec: Option<StEventSpec> = None;
        let mut exit_desc: Option<String> = None;
        let mut scale = 1.0_f64;
        let mut if_exp: Option<String> = None;
        let mut ever_exp: Option<String> = None;
        let mut never_exp: Option<String> = None;
        let mut after_exp: Option<String> = None;
        let mut before_exp: Option<String> = None;
        let mut noshow_opt: Option<bool> = None;
        let mut do_clear = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                do_clear = true;
            } else if low == "noshow" {
                noshow_opt = Some(true);
            } else if low == "show" {
                noshow_opt = Some(false);
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["failure", "failur", "failu", "fail", "fai", "fa", "f"],
            ) {
                let (spec, _) = parse_event_spec(&inner, "failure")?;
                match &spec {
                    StEventSpec::VarNonzero(v) => {
                        fail_var = Some(v.clone());
                        fail_desc = Some(format!("{v}!=0 & {v}<."));
                    }
                    StEventSpec::VarEquals(v, vals) => {
                        fail_var = Some(v.clone());
                        let vs: Vec<String> = vals.iter().map(|x| format!("{x}")).collect();
                        fail_desc = Some(format!("{v}=={}", vs.join(" ")));
                    }
                    _ => return Err(rc_err(198, "invalid failure() specification")),
                }
                fail_spec = Some(spec);
            } else if let Some(inner) = parse_paren_option(&opt, &["id"]) {
                id_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["time0", "t0"]) {
                time0_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["enter"]) {
                let (spec, _) = parse_event_spec(&inner, "enter")?;
                enter_desc = Some(inner.trim().to_string());
                enter_spec = Some(spec);
            } else if let Some(inner) = parse_paren_option(&opt, &["origin"]) {
                let (spec, use_min) = parse_event_spec(&inner, "origin")?;
                origin_desc = Some(inner.trim().to_string());
                origin_spec = Some((spec, use_min));
            } else if let Some(inner) = parse_paren_option(&opt, &["exit"]) {
                let (spec, _) = parse_event_spec(&inner, "exit")?;
                exit_desc = Some(inner.trim().to_string());
                exit_spec = Some(spec);
            } else if let Some(inner) = parse_paren_option(&opt, &["scale"]) {
                let s = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid scale({inner})")))?;
                if s <= 0.0 || !s.is_finite() {
                    return Err(rc_err(198, "scale() must be positive"));
                }
                scale = s;
            } else if let Some(inner) = parse_paren_option(&opt, &["if"]) {
                if_exp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ever"]) {
                ever_exp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["never"]) {
                never_exp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["after"]) {
                after_exp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["before"]) {
                before_exp = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if do_clear {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            for v in ["_st", "_d", "_t", "_t0", "_origin"] {
                let _ = ds.drop_variable(v);
            }
            clear_all_st_chars(ds);
            return Ok(());
        }

        let noshow = noshow_opt.unwrap_or(false);
        let (main_nw, weight_opt) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let pos_vars = split_names(var_str.trim());
        let timevar = pos_vars.first().map(|s| s.as_str()).unwrap_or("");
        if pos_vars.len() >= 2 && fail_spec.is_none() {
            let fv = pos_vars[1].clone();
            fail_spec = Some(StEventSpec::VarNonzero(fv.clone()));
            fail_desc = Some(format!("{fv}!=0 & {fv}<."));
            fail_var = Some(fv);
        }
        if timevar.is_empty() {
            if let Some(ns) = noshow_opt {
                if let Some(ds) = self.dataset.as_mut() {
                    if is_st_dataset(ds).0 {
                        let val = if ns { Some("noshow") } else { None };
                        crate::st::set_ds_char(ds, "st_show", val);
                    }
                }
                if !quiet && options.trim().eq_ignore_ascii_case("noshow") || options.trim().eq_ignore_ascii_case("show") {
                    return Ok(());
                }
            }
            return self.exec_stset_v2_display(quiet);
        }

        let (weight_type, weight_expr) = match weight_opt {
            Some((wt, wexp)) => (Some(weight_kind_str(wt).to_string()), Some(wexp)),
            None => (None, None),
        };

        let (st_col, d_col, t_col, t0_col, orig_col_opt, w_col_opt, w_var_name) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tv_idx = ds.column_index(timevar)?;
            let id_idx = match &id_var {
                Some(v) => Some(ds.column_index(v)?),
                None => None,
            };
            let t0_idx = match &time0_var {
                Some(v) => Some(ds.column_index(v)?),
                None => None,
            };
            let n = ds.row_count();

            let mut row_origins = vec![0.0_f64; n];
            let has_origin = origin_spec.is_some();
            if let Some((ref ospec, use_min)) = origin_spec {
                match ospec {
                    StEventSpec::TimeExpr(expr) => {
                        for (r, slot) in row_origins.iter_mut().enumerate() {
                            *slot = self.eval_st_expr_num(ds, r, expr).unwrap_or(f64::NAN);
                        }
                    }
                    StEventSpec::VarNonzero(v) | StEventSpec::VarEquals(v, _) => {
                        let v_idx = ds.column_index(v)?;
                        if matches!(ospec, StEventSpec::VarNonzero(_)) && id_idx.is_none() {
                            for (r, slot) in row_origins.iter_mut().enumerate() {
                                *slot = ds.rows[r][v_idx].as_number().unwrap_or(f64::NAN);
                            }
                        } else {
                        let targets = match ospec {
                            StEventSpec::VarEquals(_, vals) => Some(vals.as_slice()),
                            _ => None,
                        };
                        let mut subj_orig: BTreeMap<String, f64> = BTreeMap::new();
                        for r in 0..n {
                            let key = match id_idx {
                                Some(ic) => cell_key(&ds.rows[r][ic]),
                                None => r.to_string(),
                            };
                            let Some(tv) = ds.rows[r][tv_idx].as_number() else {
                                continue;
                            };
                            let Some(fv) = ds.rows[r][v_idx].as_number() else {
                                continue;
                            };
                            let hit = match targets {
                                Some(vals) => vals.iter().any(|&x| (x - fv).abs() < 1e-9),
                                None => fv != 0.0,
                            };
                            if hit {
                                subj_orig
                                    .entry(key)
                                    .and_modify(|cur| {
                                        if use_min {
                                            *cur = cur.min(tv);
                                        }
                                    })
                                    .or_insert(tv);
                            }
                        }
                        for (r, slot) in row_origins.iter_mut().enumerate() {
                            let key = match id_idx {
                                Some(ic) => cell_key(&ds.rows[r][ic]),
                                None => r.to_string(),
                            };
                            *slot = subj_orig.get(&key).copied().unwrap_or(f64::NAN);
                        }
                        }
                    }
                    StEventSpec::Failure => {
                        return Err(rc_err(198, "origin(failure) is not valid"));
                    }
                }
            }

            let mut row_enters: Vec<Option<f64>> = vec![None; n];
            if let Some(ref espec) = enter_spec {
                match espec {
                    StEventSpec::TimeExpr(expr) => {
                        for (r, slot) in row_enters.iter_mut().enumerate() {
                            *slot = self.eval_st_expr_num(ds, r, expr);
                        }
                    }
                    StEventSpec::VarNonzero(v) | StEventSpec::VarEquals(v, _) => {
                        let v_idx = ds.column_index(v)?;
                        let targets = match espec {
                            StEventSpec::VarEquals(_, vals) => Some(vals.as_slice()),
                            _ => None,
                        };
                        let mut subj_ent: BTreeMap<String, f64> = BTreeMap::new();
                        for r in 0..n {
                            let key = match id_idx {
                                Some(ic) => cell_key(&ds.rows[r][ic]),
                                None => r.to_string(),
                            };
                            let Some(tv) = ds.rows[r][tv_idx].as_number() else {
                                continue;
                            };
                            let Some(fv) = ds.rows[r][v_idx].as_number() else {
                                continue;
                            };
                            let hit = match targets {
                                Some(vals) => vals.iter().any(|&x| (x - fv).abs() < 1e-9),
                                None => fv != 0.0,
                            };
                            if hit {
                                subj_ent
                                    .entry(key)
                                    .and_modify(|c| *c = c.min(tv))
                                    .or_insert(tv);
                            }
                        }
                        for (r, slot) in row_enters.iter_mut().enumerate() {
                            let key = match id_idx {
                                Some(ic) => cell_key(&ds.rows[r][ic]),
                                None => r.to_string(),
                            };
                            *slot = subj_ent.get(&key).copied();
                        }
                    }
                    StEventSpec::Failure => {
                        return Err(rc_err(198, "enter(failure) is not valid"));
                    }
                }
            }

            let opt_if_mask: Vec<bool> = match &if_exp {
                Some(e) => (0..n)
                    .map(|r| self.eval_st_expr_num(ds, r, e).map(|v| v != 0.0).unwrap_or(false))
                    .collect(),
                None => vec![true; n],
            };

            let allow_multiple_fail = matches!(
                exit_spec,
                Some(StEventSpec::TimeExpr(ref e)) if e.trim() == "."
            );

            let (w_vals, w_name): (Option<Vec<Cell>>, Option<String>) = match &weight_expr {
                Some(wexp) => {
                    let wt_trim = wexp.trim();
                    if ds.variable_index(wt_trim).is_some() {
                        (None, Some(wt_trim.to_string()))
                    } else {
                        let vals = (0..n)
                            .map(|r| {
                                self.eval_st_expr_num(ds, r, wt_trim)
                                    .map(Cell::Number)
                                    .unwrap_or(Cell::Missing)
                            })
                            .collect();
                        (Some(vals), Some("_w".to_string()))
                    }
                }
                None => (None, None),
            };

            let mut order: Vec<usize> = (0..n).collect();
            order.sort_by(|&a, &b| {
                let ka = id_idx
                    .map(|c| cell_key(&ds.rows[a][c]))
                    .unwrap_or_else(|| format!("{a:012}"));
                let kb = id_idx
                    .map(|c| cell_key(&ds.rows[b][c]))
                    .unwrap_or_else(|| format!("{b:012}"));
                ka.cmp(&kb).then_with(|| {
                    let ta = ds.rows[a][tv_idx].as_number().unwrap_or(f64::INFINITY);
                    let tb = ds.rows[b][tv_idx].as_number().unwrap_or(f64::INFINITY);
                    ta.total_cmp(&tb)
                })
            });

            let mut st_vals = vec![Cell::Number(0.0); n];
            let mut d_vals = vec![Cell::Missing; n];
            let mut t_vals = vec![Cell::Missing; n];
            let mut t0_vals = vec![Cell::Missing; n];
            let mut orig_vals = vec![Cell::Missing; n];

            let mut failed_subj: BTreeSet<String> = BTreeSet::new();
            let mut prev_t_by_subj: BTreeMap<String, f64> = BTreeMap::new();
            let mut seen_same_t_id: BTreeSet<(String, String)> = BTreeSet::new();
            let mut dup_instant_pairs: BTreeSet<(String, String)> = BTreeSet::new();
            if let Some(ic) = id_idx {
                let mut counts: BTreeMap<(String, String), usize> = BTreeMap::new();
                for &r in &order {
                    if !mask[r] || !opt_if_mask[r] {
                        continue;
                    }
                    if let Some(tv) = ds.rows[r][tv_idx].as_number() {
                        let k = (cell_key(&ds.rows[r][ic]), format!("{tv:.9}"));
                        *counts.entry(k).or_insert(0) += 1;
                    }
                }
                for (k, c) in counts {
                    if c > 1 {
                        dup_instant_pairs.insert(k);
                    }
                }
            }

            let f_idx = match &fail_spec {
                Some(StEventSpec::VarNonzero(v)) | Some(StEventSpec::VarEquals(v, _)) => {
                    Some(ds.column_index(v)?)
                }
                _ => None,
            };
            let f_targets = match &fail_spec {
                Some(StEventSpec::VarEquals(_, vals)) => Some(vals.as_slice()),
                _ => None,
            };

            for r in order {
                let row = &ds.rows[r];
                let key = match id_idx {
                    Some(ic) => cell_key(&row[ic]),
                    None => format!("{r:012}"),
                };
                if !mask[r] || !opt_if_mask[r] {
                    continue;
                }
                let Some(raw_t) = row[tv_idx].as_number() else {
                    continue;
                };
                // Stata excludes duplicate-instant records for the same subject (PROBABLE ERROR)
                if id_idx.is_some() {
                    let pair = (key.clone(), format!("{raw_t:.9}"));
                    if dup_instant_pairs.contains(&pair) {
                        let _ = seen_same_t_id.insert(pair);
                        continue;
                    }
                }
                let orig = row_origins[r];
                if !orig.is_finite() {
                    continue;
                }
                if id_idx.is_some() && !allow_multiple_fail && failed_subj.contains(&key) {
                    continue;
                }
                let mut raw_t0 = if let Some(c0) = t0_idx {
                    match row[c0].as_number() {
                        Some(v) => v,
                        None => continue,
                    }
                } else if id_idx.is_some() {
                    prev_t_by_subj.get(&key).copied().unwrap_or(orig)
                } else {
                    orig
                };
                if let Some(ent) = row_enters[r] {
                    if ent.is_finite() {
                        raw_t0 = raw_t0.max(ent);
                    }
                }
                let t = (raw_t - orig) / scale;
                let t0 = (raw_t0 - orig) / scale;
                if id_idx.is_some() {
                    prev_t_by_subj.insert(key.clone(), raw_t);
                }
                if !t.is_finite() || !t0.is_finite() || t <= t0 || t <= 0.0 {
                    continue;
                }
                let failed = match f_idx {
                    Some(fc) => match row[fc].as_number() {
                        Some(v) => match f_targets {
                            Some(targets) => targets.iter().any(|&tv| (tv - v).abs() < 1e-9),
                            None => v != 0.0,
                        },
                        None => false,
                    },
                    None => true,
                };
                if failed && id_idx.is_some() && !allow_multiple_fail {
                    failed_subj.insert(key);
                }
                st_vals[r] = Cell::Number(1.0);
                d_vals[r] = Cell::Number(if failed { 1.0 } else { 0.0 });
                t_vals[r] = Cell::Number(t);
                t0_vals[r] = Cell::Number(t0);
                orig_vals[r] = Cell::Number(orig);
            }

            let orig_out = if has_origin { Some(orig_vals) } else { None };
            (st_vals, d_vals, t_vals, t0_vals, orig_out, w_vals, w_name)
        };

        let _ = (ever_exp, never_exp, after_exp, before_exp);

        let ds = self.dataset.as_mut().unwrap();
        for v in ["_st", "_d", "_t", "_t0", "_origin"] {
            let _ = ds.drop_variable(v);
        }
        let t_type = compact_numeric_type(&t_col);
        let t0_type = compact_numeric_type(&t0_col);
        ds.add_variable("_st".to_string(), VariableType::Byte, st_col)?;
        ds.add_variable("_d".to_string(), VariableType::Byte, d_col)?;
        ds.add_variable("_t".to_string(), t_type, t_col)?;
        ds.add_variable("_t0".to_string(), t0_type, t0_col)?;
        if let Some(oc) = orig_col_opt {
            let o_type = compact_numeric_type(&oc);
            ds.add_variable("_origin".to_string(), o_type, oc)?;
        }
        if let Some(wc) = w_col_opt {
            let _ = ds.drop_variable("_w");
            ds.add_variable("_w".to_string(), VariableType::Double, wc)?;
        }

        let cmd_desc = format!("stset {}", rest.trim());
        let settings = StSettings {
            timevar: timevar.to_string(),
            fail_spec: fail_desc.clone(),
            fail_var,
            id_var,
            weight_type,
            weight_var: w_var_name,
            origin_spec: origin_desc.clone(),
            enter_spec: enter_desc.clone(),
            exit_spec: exit_desc.clone(),
            time0_var,
            scale,
            if_exp,
            ever_exp: None,
            never_exp: None,
            after_exp: None,
            before_exp: None,
            show: !noshow,
            full: true,
            single_record: get_ds_char(ds, "st_id").is_none(),
            single_failure: true,
            cmd_desc: Some(cmd_desc),
            fail_desc,
            exit_desc,
            origin_desc,
            enter_desc,
        };
        settings.write(ds);

        self.exec_stset_v2_display(quiet)
    }

    pub(in crate::interpreter) fn exec_streset(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let prev = StSettings::read(ds).ok_or_else(|| rc_err(119, "data not st"))?;
        let (_, new_opts) = split_comma(rest);
        let mut rebuilt = prev.timevar.clone();
        let mut opts_parts = Vec::new();
        if let Some(ref f) = prev.fail_spec.as_deref().or(prev.fail_var.as_deref()) {
            opts_parts.push(format!("failure({f})"));
        }
        if let Some(ref id) = prev.id_var {
            opts_parts.push(format!("id({id})"));
        }
        if let Some(ref t0) = prev.time0_var {
            opts_parts.push(format!("time0({t0})"));
        }
        if !new_opts.trim().is_empty() {
            opts_parts.push(new_opts.trim().to_string());
        }
        if !opts_parts.is_empty() {
            rebuilt.push_str(", ");
            rebuilt.push_str(&opts_parts.join(" "));
        }
        self.exec_stset_v2(&rebuilt, quiet)
    }

    pub(in crate::interpreter) fn exec_st_is(
        &mut self,
        rest: &str,
        _quiet: bool,
    ) -> Result<(), String> {
        let toks = split_names(rest.trim());
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let (has_vars, has_chars) = is_st_dataset(ds);
        let mode = toks
            .get(1)
            .map(|s| s.to_ascii_lowercase())
            .unwrap_or_default();
        if !has_vars {
            return Err(rc_err(119, "data not st"));
        }
        if mode == "full" && !has_chars {
            return Err(rc_err(119, "data not st"));
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_st_show(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        if rest.to_ascii_lowercase().contains("noshow") {
            return Ok(());
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        if !quiet {
            for ln in format_st_show_lines(ds) {
                println!("{ln}");
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_st_ct(
        &mut self,
        _rest: &str,
        _quiet: bool,
    ) -> Result<(), String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let _ = CtSettings::read(ds).ok_or_else(|| rc_err(119, "data not ct"))?;
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stdescribe` / `stsum` / `stvary` / `stfill` / `stgen`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stdescribe_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let mut noshow = false;
        for opt in split_option_tokens(opts) {
            if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            }
        }
        let (_, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let stats = compute_stdescribe(ds, &mask)?;
        self.r_results.clear();
        self.r_results
            .insert("N_sub".to_string(), Cell::Number(stats.n_sub as f64));
        self.r_results
            .insert("N_total".to_string(), Cell::Number(stats.n_records as f64));
        self.r_results
            .insert("N_fail".to_string(), Cell::Number(stats.fail_total));
        self.r_results
            .insert("tr".to_string(), Cell::Number(stats.tr_total));
        self.r_results
            .insert("N_gap".to_string(), Cell::Number(stats.gap_count as f64));
        self.r_results
            .insert("gap".to_string(), Cell::Number(stats.gap_total));
        if stats.n_sub > 0 {
            for (k, v) in [
                ("N_min", stats.rec_min),
                ("N_mean", stats.rec_mean),
                ("N_med", stats.rec_med),
                ("N_max", stats.rec_max),
                ("t0_min", stats.t0_min),
                ("t0_mean", stats.t0_mean),
                ("t0_med", stats.t0_med),
                ("t0_max", stats.t0_max),
                ("t1_min", stats.t1_min),
                ("t1_mean", stats.t1_mean),
                ("t1_med", stats.t1_med),
                ("t1_max", stats.t1_max),
                ("tr_min", stats.tr_min),
                ("tr_mean", stats.tr_mean),
                ("tr_med", stats.tr_med),
                ("tr_max", stats.tr_max),
                ("f_min", stats.fail_min),
                ("f_mean", stats.fail_mean),
                ("f_med", stats.fail_med),
                ("f_max", stats.fail_max),
            ] {
                self.r_results.insert(k.to_string(), Cell::Number(v));
            }
            if stats.has_gaps {
                for (k, v) in [
                    ("gap_min", stats.gap_min),
                    ("gap_mean", stats.gap_mean),
                    ("gap_med", stats.gap_med),
                    ("gap_max", stats.gap_max),
                ] {
                    self.r_results.insert(k.to_string(), Cell::Number(v));
                }
            }
        }
        if !quiet {
            let lines = format_stdescribe_table(ds, &stats);
            let skip_header = noshow
                && lines.first().map(|l| l.trim_start().starts_with("Failure")).unwrap_or(false);
            let mut skipping = skip_header;
            for ln in lines {
                if skipping {
                    if ln.trim().is_empty() {
                        skipping = false;
                    }
                    continue;
                }
                println!("{ln}");
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stsum_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut noshow = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            }
        }
        let (_, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let all_obs = extract_surv_obs(ds, &mask)?;

        let summarize = |obs: &[crate::st::SurvObs]| -> (f64, f64, f64, usize, f64, f64, f64) {
            let risk: f64 = obs.iter().map(|o| (o.t - o.t0) * o.w).sum();
            let n_fail: f64 = obs.iter().filter(|o| o.d).map(|o| o.w).sum();
            let ir = if risk > 0.0 { n_fail / risk } else { f64::NAN };
            let subjs: BTreeSet<&str> = obs.iter().map(|o| o.id_key.as_str()).collect();
            let km = compute_km_table(obs, 95.0);
            let pct = |q: f64| -> f64 {
                let target = 1.0 - q;
                km.iter()
                    .find(|s| s.surv <= target + 1e-12)
                    .map(|s| s.t)
                    .unwrap_or(f64::NAN)
            };
            (risk, ir, n_fail, subjs.len(), pct(0.25), pct(0.50), pct(0.75))
        };

        let (tot_risk, tot_ir, tot_fail, tot_sub, p25, p50, p75) = summarize(&all_obs);
        self.r_results.clear();
        self.r_results
            .insert("risk".to_string(), Cell::Number(tot_risk));
        self.r_results.insert(
            "ir".to_string(),
            if tot_ir.is_finite() {
                Cell::Number(tot_ir)
            } else {
                Cell::Missing
            },
        );
        self.r_results
            .insert("N_sub".to_string(), Cell::Number(tot_sub as f64));
        self.r_results
            .insert("N_fail".to_string(), Cell::Number(tot_fail));
        for (k, v) in [("p25", p25), ("p50", p50), ("p75", p75)] {
            self.r_results.insert(
                k.to_string(),
                if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                },
            );
        }

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            println!(
                "{:>14} | {:>12} {:>14} {:>8} {:>9} {:>9} {:>9}",
                by_var.as_deref().unwrap_or(""),
                "Time at risk",
                "Incidence rate",
                "Subjects",
                "25%",
                "50%",
                "75%"
            );
            println!("{}+{}", "-".repeat(15), "-".repeat(66));
            let fmt_p = |v: f64| {
                if v.is_finite() {
                    fmt_g(v, 9)
                } else {
                    ".".to_string()
                }
            };
            if let Some(ref bv) = by_var {
                let bcol = ds.column_index(bv)?;
                let mut groups: BTreeMap<String, Vec<crate::st::SurvObs>> = BTreeMap::new();
                for o in &all_obs {
                    let gkey = fmt_cell_labeled(ds, bcol, &ds.rows[o.row_idx][bcol]);
                    groups.entry(gkey).or_default().push(o.clone());
                }
                for (gk, gobs) in &groups {
                    let (r, ir, _, ns, gp25, gp50, gp75) = summarize(gobs);
                    println!(
                        "{gk:>14} | {:>12} {:>14} {:>8} {:>9} {:>9} {:>9}",
                        fmt_st_val(r),
                        fmt_g(ir, 9),
                        fmt_int_commas(ns),
                        fmt_p(gp25),
                        fmt_p(gp50),
                        fmt_p(gp75),
                    );
                }
                println!("{}+{}", "-".repeat(15), "-".repeat(66));
            }
            println!(
                "{:>14} | {:>12} {:>14} {:>8} {:>9} {:>9} {:>9}",
                "Total",
                fmt_st_val(tot_risk),
                fmt_g(tot_ir, 9),
                fmt_int_commas(tot_sub),
                fmt_p(p25),
                fmt_p(p50),
                fmt_p(p75),
            );
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stvary(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let noshow = split_option_tokens(opts)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("noshow"));
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&vars_raw);
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let rows = compute_stvary(ds, &vars, &mask)?;
        if let Some(last) = rows.last() {
            self.r_results.clear();
            self.r_results
                .insert("cons".to_string(), Cell::Number(last.cons as f64));
            self.r_results
                .insert("varies".to_string(), Cell::Number(last.varies as f64));
            self.r_results
                .insert("never".to_string(), Cell::Number(last.never as f64));
            self.r_results
                .insert("always".to_string(), Cell::Number(last.always as f64));
            self.r_results
                .insert("miss".to_string(), Cell::Number(last.miss as f64));
        }
        if !quiet {
            if noshow {
                println!(
                    "{:>16} | {:>9} {:>9} {:>9} {:>9} {:>9}",
                    "Variable", "Constant", "Varying", "Never", "Always", "Sometimes"
                );
                println!("{}+{}", "-".repeat(17), "-".repeat(52));
                for r in &rows {
                    println!(
                        "{:>16} | {:>9} {:>9} {:>9} {:>9} {:>9}",
                        r.varname, r.cons, r.varies, r.never, r.always, r.miss
                    );
                }
            } else {
                for ln in format_stvary_table(ds, &rows) {
                    println!("{ln}");
                }
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stfill(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut baseline = false;
        let mut forward = false;
        let mut noshow = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low.starts_with("base") {
                baseline = true;
            } else if low.starts_with("forw") {
                forward = true;
            } else if low == "noshow" {
                noshow = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if !baseline && !forward {
            return Err(rc_err(198, "stfill requires baseline or forward option"));
        }
        let vars = split_names(main.trim());
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        if !quiet && !noshow {
            for ln in format_st_show_lines(ds) {
                println!("{ln}");
            }
        }
        let changes = apply_stfill(ds, &vars, baseline, forward)?;
        if !quiet {
            if baseline {
                println!("Replacing all values with value at earliest observed time:");
            } else {
                println!("Replacing missing values with previously observed values:");
            }
            for (v, n) in changes {
                println!("  {v}: {n} real changes made");
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stgen(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noshow = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            }
        }
        let Some((lhs, rhs)) = main.split_once('=') else {
            return Err(rc_err(198, "stgen requires newvar = func(args)"));
        };
        let lhs_toks = split_names(lhs.trim());
        if lhs_toks.is_empty() {
            return Err(rc_err(198, "stgen requires a variable name"));
        }
        let newvar = lhs_toks.last().unwrap().clone();
        let rhs_t = rhs.trim();
        let Some(lp) = rhs_t.find('(') else {
            return Err(rc_err(198, format!("invalid stgen function: {rhs_t}")));
        };
        let Some(rp) = rhs_t.rfind(')') else {
            return Err(rc_err(198, format!("invalid stgen function: {rhs_t}")));
        };
        let fname = rhs_t[..lp].trim().to_ascii_lowercase();
        let farg = rhs_t[lp + 1..rp].trim();

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        if ds.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
        let id_col = st_id_col(ds);
        let n = ds.row_count();

        let mut groups: BTreeMap<String, Vec<usize>> = BTreeMap::new();
        for (r, row) in ds.rows.iter().enumerate() {
            if row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let key = match id_col {
                Some(ic) => cell_key(&row[ic]),
                None => format!("{r:012}"),
            };
            groups.entry(key).or_default().push(r);
        }
        for id_rows in groups.values_mut() {
            id_rows.sort_by(|&a, &b| {
                let t0a = ds.rows[a][t0_col].as_number().unwrap_or(0.0);
                let t0b = ds.rows[b][t0_col].as_number().unwrap_or(0.0);
                let ta = ds.rows[a][t_col].as_number().unwrap_or(0.0);
                let tb = ds.rows[b][t_col].as_number().unwrap_or(0.0);
                t0a.total_cmp(&t0b).then(ta.total_cmp(&tb))
            });
        }

        let eval_arg = |r: usize| -> Option<f64> {
            if farg.is_empty() {
                None
            } else {
                self.eval_st_expr_num(ds, r, farg)
            }
        };

        let mut out = vec![Cell::Missing; n];
        for id_rows in groups.values() {
            match fname.as_str() {
                "ever" => {
                    let hit = id_rows.iter().any(|&r| eval_arg(r).unwrap_or(0.0) != 0.0);
                    let val = if hit { 1.0 } else { 0.0 };
                    for &r in id_rows {
                        out[r] = Cell::Number(val);
                    }
                }
                "never" => {
                    let hit = id_rows.iter().all(|&r| eval_arg(r).unwrap_or(0.0) == 0.0);
                    let val = if hit { 1.0 } else { 0.0 };
                    for &r in id_rows {
                        out[r] = Cell::Number(val);
                    }
                }
                "always" => {
                    let hit = id_rows.iter().all(|&r| eval_arg(r).unwrap_or(0.0) != 0.0);
                    let val = if hit { 1.0 } else { 0.0 };
                    for &r in id_rows {
                        out[r] = Cell::Number(val);
                    }
                }
                "min" => {
                    let mv = id_rows
                        .iter()
                        .filter_map(|&r| eval_arg(r))
                        .fold(f64::INFINITY, f64::min);
                    let c = if mv.is_finite() {
                        Cell::Number(mv)
                    } else {
                        Cell::Missing
                    };
                    for &r in id_rows {
                        out[r] = c.clone();
                    }
                }
                "max" => {
                    let mv = id_rows
                        .iter()
                        .filter_map(|&r| eval_arg(r))
                        .fold(f64::NEG_INFINITY, f64::max);
                    let c = if mv.is_finite() {
                        Cell::Number(mv)
                    } else {
                        Cell::Missing
                    };
                    for &r in id_rows {
                        out[r] = c.clone();
                    }
                }
                "when" => {
                    let wt = id_rows
                        .iter()
                        .find(|&&r| eval_arg(r).unwrap_or(0.0) != 0.0)
                        .and_then(|&r| ds.rows[r][t_col].as_number());
                    let c = wt.map(Cell::Number).unwrap_or(Cell::Missing);
                    for &r in id_rows {
                        out[r] = c.clone();
                    }
                }
                "when0" => {
                    let wt = id_rows
                        .iter()
                        .find(|&&r| eval_arg(r).unwrap_or(0.0) != 0.0)
                        .and_then(|&r| ds.rows[r][t0_col].as_number());
                    let c = wt.map(Cell::Number).unwrap_or(Cell::Missing);
                    for &r in id_rows {
                        out[r] = c.clone();
                    }
                }
                "count" => {
                    let mut cnt = 0.0;
                    for &r in id_rows {
                        if eval_arg(r).unwrap_or(0.0) != 0.0 {
                            cnt += 1.0;
                        }
                        out[r] = Cell::Number(cnt);
                    }
                }
                "count0" => {
                    let mut cnt = 0.0;
                    for &r in id_rows {
                        out[r] = Cell::Number(cnt);
                        if eval_arg(r).unwrap_or(0.0) != 0.0 {
                            cnt += 1.0;
                        }
                    }
                }
                "nfailures" => {
                    let mut nf = 0.0;
                    for &r in id_rows {
                        out[r] = Cell::Number(nf);
                        if ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0 {
                            nf += 1.0;
                        }
                    }
                }
                "ngaps" => {
                    let mut ng = 0.0;
                    for (i, &r) in id_rows.iter().enumerate() {
                        if i > 0 {
                            let prev_t = ds.rows[id_rows[i - 1]][t_col].as_number().unwrap_or(0.0);
                            let cur_t0 = ds.rows[r][t0_col].as_number().unwrap_or(0.0);
                            if cur_t0 - prev_t > 1e-12 {
                                ng += 1.0;
                            }
                        }
                        out[r] = Cell::Number(ng);
                    }
                }
                "gaplen" => {
                    for (i, &r) in id_rows.iter().enumerate() {
                        let gl = if i > 0 {
                            let prev_t = ds.rows[id_rows[i - 1]][t_col].as_number().unwrap_or(0.0);
                            let cur_t0 = ds.rows[r][t0_col].as_number().unwrap_or(0.0);
                            (cur_t0 - prev_t).max(0.0)
                        } else {
                            0.0
                        };
                        out[r] = Cell::Number(gl);
                    }
                }
                "hasgap" => {
                    let has = id_rows.windows(2).any(|w| {
                        let prev_t = ds.rows[w[0]][t_col].as_number().unwrap_or(0.0);
                        let cur_t0 = ds.rows[w[1]][t0_col].as_number().unwrap_or(0.0);
                        cur_t0 - prev_t > 1e-12
                    });
                    let val = if has { 1.0 } else { 0.0 };
                    for &r in id_rows {
                        out[r] = Cell::Number(val);
                    }
                }
                "minage" | "maxage" => {
                    let vals: Vec<f64> = id_rows.iter().filter_map(|&r| eval_arg(r)).collect();
                    let v = if fname == "minage" {
                        vals.into_iter().fold(f64::INFINITY, f64::min)
                    } else {
                        vals.into_iter().fold(f64::NEG_INFINITY, f64::max)
                    };
                    let c = if v.is_finite() {
                        Cell::Number(v)
                    } else {
                        Cell::Missing
                    };
                    for &r in id_rows {
                        out[r] = c.clone();
                    }
                }
                other => {
                    return Err(rc_err(198, format!("unknown stgen function {other}()")));
                }
            }
        }

        let ds = self.dataset.as_mut().unwrap();
        let vtype = compact_numeric_type(&out);
        ds.add_variable(newvar, vtype, out)?;
        if !quiet && !noshow {
            for ln in format_st_show_lines(ds) {
                println!("{ln}");
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stsplit` / `stjoin` / `stbase`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stsplit_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let newvar = main.trim();
        let is_failures_split = options.to_ascii_lowercase().contains("at(failures)")
            || options.to_ascii_lowercase().contains("at(failure)")
            || options.to_ascii_lowercase().contains("at(fail)");
        if newvar.is_empty() && !is_failures_split {
            return Err(rc_err(100, "stsplit requires a new variable name"));
        }
        let mut at_raw: Option<String> = None;
        let mut every_val: Option<f64> = None;
        let mut after_expr: Option<String> = None;
        let mut riskset_var: Option<String> = None;
        let mut trim = false;
        let mut noshow = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["every"]) {
                every_val = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid every({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["after"]) {
                after_expr = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["riskset", "risk"]) {
                riskset_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("trim") {
                trim = true;
            } else if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            } else if opt.eq_ignore_ascii_case("nopreserve") {
                // accepted
            } else {
                return Err(rc_err(198, format!("stsplit option not implemented: {opt}")));
            }
        }
        let is_failures_mode = at_raw
            .as_deref()
            .map(|s| s.eq_ignore_ascii_case("failures") || s.eq_ignore_ascii_case("fail"))
            .unwrap_or(false);
        if newvar.is_empty() && !is_failures_mode {
            return Err(rc_err(100, "stsplit requires a new variable name"));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        if !newvar.is_empty() && ds.variable_index(newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;

        let orig_rows = ds.row_count();
        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(orig_rows * 2);
        let mut split_vals: Vec<Cell> = Vec::with_capacity(orig_rows * 2);
        let mut n_trimmed_lo = 0usize;
        let mut n_trimmed_hi = 0usize;
        let mut n_fail_times = 0usize;
        let mut riskset_vals: Vec<Cell> = Vec::with_capacity(orig_rows * 2);

        if is_failures_mode {
            let mut fail_times: Vec<f64> = Vec::new();
            for row in &ds.rows {
                if row[st_col].as_number() == Some(1.0)
                    && row[d_col].as_number().unwrap_or(0.0) != 0.0
                {
                    if let Some(t) = row[t_col].as_number() {
                        fail_times.push(t);
                    }
                }
            }
            fail_times.sort_by(|a, b| a.total_cmp(b));
            fail_times.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
            n_fail_times = fail_times.len();
            for row in &ds.rows {
                if row[st_col].as_number() != Some(1.0) {
                    new_rows.push(row.clone());
                    split_vals.push(Cell::Missing);
                    riskset_vals.push(Cell::Missing);
                    continue;
                }
                let (Some(t0), Some(t)) = (row[t0_col].as_number(), row[t_col].as_number()) else {
                    new_rows.push(row.clone());
                    split_vals.push(Cell::Missing);
                    riskset_vals.push(Cell::Missing);
                    continue;
                };
                let orig_d = row[d_col].clone();
                let mut pts = vec![t0];
                for &ft in &fail_times {
                    if ft > t0 + 1e-12 && ft < t - 1e-12 {
                        pts.push(ft);
                    }
                }
                pts.push(t);
                for w in 0..(pts.len() - 1) {
                    let s0 = pts[w];
                    let s1 = pts[w + 1];
                    let mut ep = row.clone();
                    ep[t0_col] = Cell::Number(s0);
                    ep[t_col] = Cell::Number(s1);
                    ep[d_col] = if w + 2 == pts.len() {
                        orig_d.clone()
                    } else {
                        Cell::Number(0.0)
                    };
                    new_rows.push(ep);
                    split_vals.push(Cell::Number(s1));
                    let rs_cell = match fail_times.iter().position(|&ft| (ft - s1).abs() <= 1e-12) {
                        Some(k) => Cell::Number((k + 1) as f64),
                        None => Cell::Missing,
                    };
                    riskset_vals.push(rs_cell);
                }
            }
        } else {
            let mut at_cuts: Vec<f64> = Vec::new();
            if let Some(ref raw) = at_raw {
                let norm = raw.replace(',', " ");
                at_cuts = parse_numlist(&norm)?
                    .into_iter()
                    .map(|s| {
                        s.parse::<f64>()
                            .map_err(|_| rc_err(121, format!("invalid stsplit at({s})")))
                    })
                    .collect::<Result<Vec<_>, _>>()?;
            } else if let Some(ev) = every_val {
                if ev <= 0.0 || !ev.is_finite() {
                    return Err(rc_err(198, "every() must be positive"));
                }
                let max_t = ds
                    .rows
                    .iter()
                    .filter(|r| r[st_col].as_number() == Some(1.0))
                    .filter_map(|r| r[t_col].as_number())
                    .fold(0.0_f64, f64::max);
                let mut cur = ev;
                while cur < max_t + ev {
                    at_cuts.push(cur);
                    cur += ev;
                }
            } else {
                return Err(rc_err(198, "stsplit requires at() or every()"));
            }
            at_cuts.sort_by(|a, b| a.total_cmp(b));
            at_cuts.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
            let mut all_bounds = vec![f64::NEG_INFINITY];
            if at_cuts.first().copied().unwrap_or(0.0) > 0.0 {
                all_bounds[0] = 0.0;
            }
            all_bounds.extend(at_cuts.iter().copied());
            let min_cut = at_cuts.first().copied().unwrap_or(f64::NEG_INFINITY);
            let max_cut = at_cuts.last().copied().unwrap_or(f64::INFINITY);

            for (r, row) in ds.rows.iter().enumerate() {
                if row[st_col].as_number() != Some(1.0) {
                    new_rows.push(row.clone());
                    split_vals.push(Cell::Missing);
                    continue;
                }
                let (Some(t0), Some(t)) = (row[t0_col].as_number(), row[t_col].as_number()) else {
                    new_rows.push(row.clone());
                    split_vals.push(Cell::Missing);
                    continue;
                };
                let shift = if let Some(ref ae) = after_expr {
                    let ae_clean = ae
                        .strip_prefix("time=")
                        .or_else(|| ae.strip_prefix("time "))
                        .or_else(|| ae.strip_prefix("TIME="))
                        .or_else(|| ae.strip_prefix("TIME "))
                        .unwrap_or(ae)
                        .trim();
                    let st_scale = get_ds_char(ds, "st_bs")
                        .and_then(|s| s.parse::<f64>().ok())
                        .filter(|&v| v > 0.0 && v.is_finite())
                        .unwrap_or(1.0);
                    let orig = ds
                        .variable_index("_origin")
                        .and_then(|oc| row[oc].as_number())
                        .unwrap_or(0.0);
                    let a_val = self.eval_st_expr_num(ds, r, ae_clean).unwrap_or(0.0);
                    (a_val - orig) / st_scale
                } else {
                    0.0
                };
                let st_scale = get_ds_char(ds, "st_bs")
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|&v| v > 0.0 && v.is_finite())
                    .unwrap_or(1.0);
                let orig_raw = ds
                    .variable_index("_origin")
                    .and_then(|oc| row[oc].as_number())
                    .unwrap_or(0.0);
                let bt_col = get_ds_char(ds, "st_bt").and_then(|v| ds.variable_index(&v));
                let bd_col = get_ds_char(ds, "st_bd").and_then(|v| ds.variable_index(&v));
                let orig_d = row[d_col].clone();
                let mut pts = vec![t0];
                for &c in &at_cuts {
                    let ct = c + shift;
                    if ct > t0 + 1e-12 && ct < t - 1e-12 {
                        pts.push(ct);
                    }
                }
                pts.push(t);
                for w in 0..(pts.len() - 1) {
                    let s0 = pts[w];
                    let s1 = pts[w + 1];
                    let rel_s0 = s0 - shift;
                    let rel_s1 = s1 - shift;
                    let is_last = w + 2 == pts.len();
                    let mut ep = row.clone();
                    ep[t0_col] = Cell::Number(s0);
                    ep[t_col] = Cell::Number(s1);
                    ep[d_col] = if is_last {
                        orig_d.clone()
                    } else {
                        Cell::Number(0.0)
                    };
                    if !is_last {
                        if let Some(tc) = bt_col {
                            ep[tc] = Cell::Number(orig_raw + s1 * st_scale);
                        }
                        if let Some(dc) = bd_col {
                            ep[dc] = Cell::Missing;
                        }
                    }
                    if trim && (rel_s1 <= min_cut + 1e-12 || rel_s0 >= max_cut - 1e-12) {
                        if rel_s1 <= min_cut + 1e-12 {
                            n_trimmed_lo += 1;
                        } else {
                            n_trimmed_hi += 1;
                        }
                        ep[st_col] = Cell::Number(0.0);
                        ep[t_col] = Cell::Missing;
                        ep[t0_col] = Cell::Missing;
                        ep[d_col] = Cell::Missing;
                        new_rows.push(ep);
                        split_vals.push(Cell::Missing);
                    } else {
                        let lbl = all_bounds
                            .iter()
                            .rev()
                            .find(|&&b| b <= rel_s0 + 1e-12)
                            .copied()
                            .unwrap_or(0.0);
                        new_rows.push(ep);
                        split_vals.push(if lbl.is_finite() {
                            Cell::Number(lbl)
                        } else {
                            Cell::Missing
                        });
                    }
                }
            }
        }

        let created = new_rows.len().saturating_sub(orig_rows);
        let ds = self.dataset.as_mut().unwrap();
        ds.rows = new_rows;
        if !newvar.is_empty() {
            let vt = compact_numeric_type(&split_vals);
            ds.add_variable(newvar.to_string(), vt, split_vals)?;
        }
        if let Some(ref rv) = riskset_var {
            let _ = ds.drop_variable(rv);
            let vt = compact_numeric_type(&riskset_vals);
            ds.add_variable(rv.clone(), vt, riskset_vals)?;
        }
        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
            }
            if n_fail_times > 0 {
                println!("({n_fail_times} failure times)");
            }
            if n_trimmed_lo > 0 {
                println!("{n_trimmed_lo} observations trimmed because of lower bound");
            }
            if n_trimmed_hi > 0 {
                println!("{n_trimmed_hi} observations trimmed because of upper bound");
            }
            println!("({created} observations (episodes) created)");
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stjoin(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut censored_vals = vec![0.0_f64];
        let mut explicit_cens = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["censored", "c"]) {
                explicit_cens = true;
                let norm = inner.replace(',', " ");
                censored_vals = parse_numlist(&norm)?
                    .into_iter()
                    .map(|s| s.parse::<f64>().map_err(|e| rc_err(198, e.to_string())))
                    .collect::<Result<Vec<_>, _>>()?;
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let eliminated = apply_stjoin(ds, &censored_vals)?;
        if !quiet {
            if !explicit_cens {
                println!("(option censored(0) assumed)");
            }
            if eliminated == 0 {
                println!("(no observations eliminated)");
            } else {
                println!("({eliminated} observations eliminated)");
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stbase(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut at_time: Option<f64> = None;
        let mut gap_var: Option<String> = None;
        let mut noshow = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_time = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid at({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["gap"]) {
                gap_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            } else if opt.eq_ignore_ascii_case("replace") || opt.eq_ignore_ascii_case("clear") {
                // accepted
            } else {
                return Err(rc_err(198, format!("stbase option not implemented: {opt}")));
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        if !quiet && !noshow {
            for ln in format_st_show_lines(ds) {
                println!("{ln}");
            }
        }
        let info = apply_stbase(ds, at_time, gap_var.as_deref())?;
        if !quiet {
            if info.cross_sec {
                println!("Converting multiple-record data to cross-sectional data ...");
                println!("Cross-sectional data");
                println!(
                    "  recording each subject status at time {}",
                    at_time.unwrap_or(0.0)
                );
                println!("        Variable      Description");
                println!("{:>16}      Subject identifier", info.id_name);
                println!("{:>16}      First entry time", info.t0_name);
                println!("{:>16}      Time on gap", info.gap_name);
                println!("{:>16}      Time at risk", info.t_name);
                println!(
                    "{:>16}      Number of failures during time at risk",
                    info.d_name
                );
                println!(
                    "{:>16}   {:>8}   {:>10}   {:>10}   {:>10}   {:>10}",
                    "Variable", "Obs", "Mean", "Std. dev.", "Min", "Max"
                );
                for (nm, n, mean, sd, mn, mx) in &info.summary {
                    println!(
                        "{nm:>16}   {n:>8}   {:>10}   {:>10}   {:>10}   {:>10}",
                        fmt_g(*mean, 9),
                        fmt_g(*sd, 9),
                        fmt_g(*mn, 9),
                        fmt_g(*mx, 9)
                    );
                }
            } else {
                println!("Converting multiple-record data to baseline data ...");
                println!("Notes:");
                println!(
                    "    1. {}",
                    if info.has_gaps {
                        "There were gaps."
                    } else {
                        "No gaps."
                    }
                );
                println!(
                    "    2. {}",
                    if info.has_mult_fail {
                        "There were multiple failures or reentries after failures."
                    } else {
                        "No multiple failures or reentries after failures."
                    }
                );
                println!(
                    "    3. {}",
                    if info.has_mult_rec {
                        format!(
                            "Baseline data have multiple records per ID ({}).",
                            info.id_name
                        )
                    } else {
                        "Baseline data have single record per ID.".to_string()
                    }
                );
                println!("    4. All records have covariate values at baseline.");
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `ctset` / `cttost` / `snapspan` / `sttocc` / `sttoct`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_ct_display(&mut self, quiet: bool) -> Result<(), String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let settings = CtSettings::read(ds).ok_or_else(|| rc_err(119, "data not ct"))?;
        if !quiet {
            println!("Count-time data settings");
            println!("          Time: {}", settings.t);
            println!("      Failures: {}", settings.nfail);
            println!(
                "   Number lost: {}",
                settings.ncens.as_deref().unwrap_or("<none>")
            );
            println!(
                "Number entered: {}",
                settings.nent.as_deref().unwrap_or("All enter at time 0")
            );
            if settings.by.len() == 1 {
                println!("Group variable: {}", settings.by[0]);
            } else if settings.by.len() > 1 {
                println!("Group variables: {}", settings.by.join(" "));
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_ctset(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        let mut do_clear = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("clear") {
                do_clear = true;
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        if do_clear {
            crate::st::clear_all_ct_chars(ds);
            return Ok(());
        }
        let toks = split_names(main.trim());
        let settings = if toks.is_empty() {
            CtSettings::read(ds).ok_or_else(|| rc_err(119, "data not ct"))?
        } else {
            if toks.len() < 2 {
                return Err(rc_err(
                    198,
                    "ctset requires timevar nfailvar [ncensvar [nentvar]]",
                ));
            }
            let _ = ds.column_index(&toks[0])?;
            let _ = ds.column_index(&toks[1])?;
            if let Some(v) = toks.get(2) {
                let _ = ds.column_index(v)?;
            }
            if let Some(v) = toks.get(3) {
                let _ = ds.column_index(v)?;
            }
            for bv in &by_vars {
                let _ = ds.column_index(bv)?;
            }
            let s = CtSettings {
                t: toks[0].clone(),
                nfail: toks[1].clone(),
                ncens: toks.get(2).cloned(),
                nent: toks.get(3).cloned(),
                by: by_vars,
            };
            s.write(ds);
            s
        };
        if !quiet {
            println!("Count-time data settings");
            println!("          Time: {}", settings.t);
            println!("      Failures: {}", settings.nfail);
            println!(
                "   Number lost: {}",
                settings.ncens.as_deref().unwrap_or("<none>")
            );
            println!(
                "Number entered: {}",
                settings.nent.as_deref().unwrap_or("All enter at time 0")
            );
            if settings.by.len() == 1 {
                println!("Group variable: {}", settings.by[0]);
            } else if settings.by.len() > 1 {
                println!("Group variables: {}", settings.by.join(" "));
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_cttost(
        &mut self,
        _rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        if !quiet {
            self.exec_ct_display(false)?;
            println!();
            println!("Converting count-time data to survival-time data");
        }
        let (t_name, fail_name) = {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let ct = CtSettings::read(ds).ok_or_else(|| rc_err(119, "data not ct"))?;
            let (orig_n, n_new) = apply_cttost(ds)?;
            if !quiet {
                println!(
                    "({orig_n} count-time observations converted to {n_new} survival-time observations)"
                );
            }
            (ct.t, ct.nfail)
        };
        let st_cmd = format!("{t_name} [fw=w], failure({fail_name})");
        self.exec_stset_v2(&st_cmd, quiet)
    }

    pub(in crate::interpreter) fn exec_snapspan(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let toks = split_names(main.trim());
        if toks.len() < 2 {
            return Err(rc_err(198, "snapspan requires idvar timevar [varlist]"));
        }
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                gen_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("replace") {
                // accepted
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let id_col = ds.column_index(&toks[0])?;
        let t_col = ds.column_index(&toks[1])?;
        let mut order: Vec<usize> = (0..ds.row_count()).collect();
        order.sort_by(|&a, &b| {
            cell_key(&ds.rows[a][id_col])
                .cmp(&cell_key(&ds.rows[b][id_col]))
                .then_with(|| {
                    let ta = ds.rows[a][t_col].as_number().unwrap_or(f64::INFINITY);
                    let tb = ds.rows[b][t_col].as_number().unwrap_or(f64::INFINITY);
                    ta.total_cmp(&tb)
                })
        });
        let mut new_rows = Vec::with_capacity(order.len());
        let mut t0_vals = Vec::with_capacity(order.len());
        let mut prev_id: Option<String> = None;
        let mut prev_t: Cell = Cell::Missing;
        for r in order {
            let cur_id = cell_key(&ds.rows[r][id_col]);
            let t0 = if prev_id.as_deref() == Some(cur_id.as_str()) {
                prev_t.clone()
            } else {
                Cell::Missing
            };
            prev_t = ds.rows[r][t_col].clone();
            prev_id = Some(cur_id);
            new_rows.push(ds.rows[r].clone());
            t0_vals.push(t0);
        }
        ds.rows = new_rows;
        if let Some(gv) = gen_var {
            let vt = compact_numeric_type(&t0_vals);
            ds.add_variable(gv, vt, t0_vals)?;
        }
        if !quiet {
            println!("(note: snapshot data converted to time-span data)");
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_sttocc(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut match_vars: Vec<String> = Vec::new();
        let mut n_ctrl = 1usize;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["match", "m"]) {
                match_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["n", "number"]) {
                n_ctrl = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid n({inner})")))?;
            } else if opt.eq_ignore_ascii_case("nodots") || opt.eq_ignore_ascii_case("noshow") {
                // accepted
            }
        }
        let (out_rows, case_col, set_col, time_col, n_cases, tied_sets) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
            let id_col = st_id_col(ds);
            let m_cols: Vec<usize> = match_vars
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<_, _>>()?;

            let mut cases: Vec<(f64, usize)> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if row[st_col].as_number() == Some(1.0)
                    && row[d_col].as_number().unwrap_or(0.0) != 0.0
                {
                    if let Some(t) = row[t_col].as_number() {
                        cases.push((t, r));
                    }
                }
            }
            cases.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

            let mut tied_sets = 0usize;
            let mut i = 0;
            while i < cases.len() {
                let mut j = i + 1;
                while j < cases.len() && (cases[j].0 - cases[i].0).abs() <= 1e-12 {
                    j += 1;
                }
                if j - i > 1 {
                    tied_sets += 1;
                }
                i = j;
            }

            let mut out_rows: Vec<Vec<Cell>> = Vec::new();
            let mut case_col: Vec<Cell> = Vec::new();
            let mut set_col: Vec<Cell> = Vec::new();
            let mut time_col: Vec<Cell> = Vec::new();

            for (set_idx, &(ft, case_r)) in cases.iter().enumerate() {
                let set_id = (set_idx + 1) as f64;
                let case_key = id_col.map(|ic| cell_key(&ds.rows[case_r][ic]));
                let m_keys: Vec<String> = m_cols
                    .iter()
                    .map(|&mc| cell_key(&ds.rows[case_r][mc]))
                    .collect();
                let mut pool: Vec<usize> = Vec::new();
                for (r, row) in ds.rows.iter().enumerate() {
                    if row[st_col].as_number() != Some(1.0) || r == case_r {
                        continue;
                    }
                    if let (Some(ck), Some(ic)) = (&case_key, id_col) {
                        if &cell_key(&row[ic]) == ck {
                            continue;
                        }
                    }
                    let (Some(t0), Some(t)) = (row[t0_col].as_number(), row[t_col].as_number())
                    else {
                        continue;
                    };
                    if t0 >= ft || t < ft - 1e-12 {
                        continue;
                    }
                    let m_ok = m_cols
                        .iter()
                        .zip(&m_keys)
                        .all(|(&mc, mk)| &cell_key(&row[mc]) == mk);
                    if m_ok {
                        pool.push(r);
                    }
                }
                let take = n_ctrl.min(pool.len());
                for k in 0..take {
                    let rem = (pool.len() - k) as i64;
                    let off = self
                        .rng_state
                        .borrow_mut()
                        .uniform_int(0, rem - 1)
                        .map(|v| v as usize)
                        .unwrap_or(0);
                    pool.swap(k, k + off);
                }
                for &ctrl_r in &pool[..take] {
                    out_rows.push(ds.rows[ctrl_r].clone());
                    case_col.push(Cell::Number(0.0));
                    set_col.push(Cell::Number(set_id));
                    time_col.push(Cell::Number(ft));
                }
                out_rows.push(ds.rows[case_r].clone());
                case_col.push(Cell::Number(1.0));
                set_col.push(Cell::Number(set_id));
                time_col.push(Cell::Number(ft));
            }
            (out_rows, case_col, set_col, time_col, cases.len(), tied_sets)
        };

        let ds_mut = self.dataset.as_mut().unwrap();
        ds_mut.rows = out_rows;
        ds_mut.add_variable("_case".to_string(), VariableType::Byte, case_col)?;
        ds_mut.add_variable("_set".to_string(), VariableType::Int, set_col)?;
        ds_mut.add_variable("_time".to_string(), VariableType::Double, time_col)?;
        for v in ["_st", "_d", "_t", "_t0", "_origin"] {
            let _ = ds_mut.drop_variable(v);
        }
        if let (Some(is), Some(ic)) = (
            ds_mut.variable_index("_set"),
            ds_mut.variable_index("_case"),
        ) {
            ds_mut.sort_order = vec![is as u32, ic as u32];
        }
        if let Some(v) = ds_mut.variables.iter_mut().find(|v| v.name == "_case") {
            v.label = "Case-control indicator".to_string();
        }
        if let Some(v) = ds_mut.variables.iter_mut().find(|v| v.name == "_set") {
            v.label = "Case-control ID".to_string();
        }
        if let Some(v) = ds_mut.variables.iter_mut().find(|v| v.name == "_time") {
            v.label = "Analysis time of the case's failure".to_string();
        }

        if !quiet {
            if tied_sets > 0 {
                println!(
                    "note: {tied_sets} sets of tied failure times detected; splitting at random."
                );
            }
            if !match_vars.is_empty() {
                println!("Matching for: {}", match_vars.join(" "));
            }
            println!("Sampling {n_ctrl} controls for each of {n_cases} cases");
            println!("  _case  Case-control indicator");
            println!("  _set   Case-control ID");
            println!("  _time  Analysis time of the case's failure");
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_sttoct(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        #[allow(clippy::type_complexity)]
        let mut agg: BTreeMap<(String, String), (f64, Vec<Cell>, f64, f64, f64)> = BTreeMap::new();
        for row in &ds.rows {
            if row[st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t0), Some(t)) = (row[t0_col].as_number(), row[t_col].as_number()) else {
                continue;
            };
            let d = row[d_col].as_number().unwrap_or(0.0) != 0.0;
            let bkey = by_cols
                .iter()
                .map(|&c| cell_key(&row[c]))
                .collect::<Vec<_>>()
                .join("|");
            let bcells: Vec<Cell> = by_cols.iter().map(|&c| row[c].clone()).collect();
            let e_fail = agg
                .entry((bkey.clone(), format!("{t:.12}")))
                .or_insert_with(|| (t, bcells.clone(), 0.0, 0.0, 0.0));
            if d {
                e_fail.2 += 1.0;
            } else {
                e_fail.3 += 1.0;
            }
            if t0 > 0.0 {
                let e_ent = agg
                    .entry((bkey, format!("{t0:.12}")))
                    .or_insert_with(|| (t0, bcells, 0.0, 0.0, 0.0));
                e_ent.4 += 1.0;
            }
        }
        let mut out_ds = Dataset::empty();
        for &bc in &by_cols {
            out_ds.variables.push(ds.variables[bc].clone());
        }
        let mut rows_out = Vec::with_capacity(agg.len());
        let mut t_out = Vec::with_capacity(agg.len());
        let mut d_out = Vec::with_capacity(agg.len());
        let mut c_out = Vec::with_capacity(agg.len());
        let mut e_out = Vec::with_capacity(agg.len());
        for (_, (t, bc, nf, nc, ne)) in agg {
            rows_out.push(bc);
            t_out.push(Cell::Number(t));
            d_out.push(Cell::Number(nf));
            c_out.push(Cell::Number(nc));
            e_out.push(Cell::Number(ne));
        }
        out_ds.rows = rows_out;
        out_ds.add_variable("_t".to_string(), VariableType::Double, t_out)?;
        out_ds.add_variable("_d".to_string(), VariableType::Double, d_out)?;
        out_ds.add_variable("_c".to_string(), VariableType::Double, c_out)?;
        out_ds.add_variable("_e".to_string(), VariableType::Double, e_out)?;
        let ct = CtSettings {
            t: "_t".to_string(),
            nfail: "_d".to_string(),
            ncens: Some("_c".to_string()),
            nent: Some("_e".to_string()),
            by: by_vars,
        };
        ct.write(&mut out_ds);
        *ds = out_ds;
        if !quiet {
            println!("(survival-time data converted to count-time data)");
        }
        Ok(())
    }
}
