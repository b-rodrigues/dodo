#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity
)]

//! Interpreter handlers for Stata 19 Choice Models (`[CM]`):
//! - Data & descriptive: `cmset`, `cmsample`, `cmchoiceset`, `cmsummarize`, `cmtab`
//! - Logit family: `cmclogit`, `cmrologit`, `nlogitgen`, `nlogittree`, `nlogit`
//! - Mixed logit: `cmmixlogit`, `cmxtmixlogit` (Phase 5)
//! - Probit: `cmmprobit`, `cmroprobit` (Phase 6)
//! - Postestimation: `predict`, `estat`, `[CM] margins` (Phases 4-7)

use std::collections::{BTreeMap, BTreeSet, HashMap};

use dta::stata::dta::variable_type::VariableType;

use super::*;
use crate::output::println;
use crate::choice::{
    build_logit_param_layout, build_probit_cov_matrix, build_probit_factor_matrix, cell_to_key,
    clear_cm_settings, collect_alt_levels, compute_model_wald, count_mix_cov_params,
    default_mixlogit_burn, default_mixlogit_intpoints, default_probit_intpoints, eval_cmclogit,
    eval_mixlogit_case_probs, eval_mixlogit_fg, eval_mprobit_choice_prob, eval_nlogit_case,
    eval_roprobit_strict_prob, expand_rank_orders, fit_cmclogit, fit_cmmprobit, fit_cmrologit,
    fit_cmroprobit, fit_mixlogit, fit_nlogit, generate_draws, generate_probit_case_draws,
    get_cm_settings, group_rows_by_case, mixlogit_transform_scores, precompute_mix_eta_draws,
    probit_cov_param_names, set_cm_settings, set_dataset_char, structural_cov_and_cor, AltLevel,
    AntitheticMode, ChoiceCase, ChoiceModelKind, ChoiceModelState, CmSettings, ConstraintBasis,
    IntMethod, MixCorrMetric, MixDist, MixGroupSpec, MixLogitState, MixPanel, NlogitCase,
    NlogitLevelSpec, NlogitState, ProbitCovSpec, ProbitState, RoCase, RoProbitCaseOrders,
};
use crate::regression::{
    chi2_sf, expand_rhs_design_with_cons, normal_cdf, normal_inv_cdf, DesignTerm,
    FittedRegression, ModelKind, VceMode, WeightKind, WeightSpec,
};

// ---------------------------------------------------------------------------
// Shared parsing & formatting helpers
// ---------------------------------------------------------------------------

fn fmt_int_comma(n: usize) -> String {
    bayes_cmds::fmt_comma_usize(n)
}

fn cm_fmt_g(v: f64, width: usize) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    coef_table::fmt_g(v, width)
}

/// Drop a variable only when an exact variable name matches (preventing prefix
/// abbreviation in `Dataset::drop_variable`, e.g., `p` dropping `purchase`).
fn drop_var_if_exact(ds: &mut Dataset, name: &str) {
    if ds.variables.iter().any(|v| v.name == name) {
        let _ = ds.drop_variable(name);
    }
}

/// Evaluate `if`/`in` qualifiers into a boolean mask over all dataset rows.
fn cm_qual_mask(ds: &Dataset, qualifiers: &Qualifiers, interp: &Interpreter) -> Result<Vec<bool>, String> {
    interp.selected_mask(ds, qualifiers)
}

fn parse_cm_weight(ds: &Dataset, weight_raw: Option<&(WeightKind, String)>) -> Result<Option<WeightSpec>, String> {
    let Some((kind, expr)) = weight_raw else {
        return Ok(None);
    };
    if *kind == WeightKind::AWeight {
        return Err(rc_err(101, "aweights not allowed"));
    }
    let col = ds.column_index(expr.trim())?;
    Ok(Some(WeightSpec { kind: *kind, col }))
}

fn cm_weight_meta(weight_raw: Option<&(WeightKind, String)>) -> (Option<String>, Option<String>) {
    let Some((kind, expr)) = weight_raw else {
        return (None, None);
    };
    let wtype = match kind {
        WeightKind::FWeight => "fweight",
        WeightKind::PWeight => "pweight",
        WeightKind::IWeight => "iweight",
        WeightKind::AWeight => "aweight",
    };
    (Some(wtype.to_string()), Some(format!("= {}", expr.trim())))
}

fn validate_cm_weights_and_vce(
    ds: &Dataset,
    w_spec: Option<&WeightSpec>,
    sample_mask: &[bool],
    case_col: usize,
    panel_col: Option<usize>,
    vce_opt: Option<VceMode>,
    default_vce: VceMode,
) -> Result<(VceMode, bool, Vec<bool>), String> {
    let mut out_mask = sample_mask.to_vec();
    let mut is_fweight = false;
    if let Some(ws) = w_spec {
        if ws.kind == WeightKind::AWeight {
            return Err(rc_err(101, "aweights not allowed"));
        }
        is_fweight = ws.kind == WeightKind::FWeight;
        let groups = group_rows_by_case(ds, case_col, &out_mask);
        let mut panel_w: HashMap<String, f64> = HashMap::new();
        for (_, rows) in &groups {
            let Some(wv) = ds.rows[rows[0]][ws.col].as_number() else {
                for &r in rows {
                    out_mask[r] = false;
                }
                continue;
            };
            if !wv.is_finite() || wv < 0.0 {
                return Err(rc_err(402, "negative weights encountered"));
            }
            if is_fweight && (wv - wv.round()).abs() > 1e-9 {
                return Err(rc_err(401, "may not use noninteger frequency weights"));
            }
            if wv == 0.0 {
                for &r in rows {
                    out_mask[r] = false;
                }
                continue;
            }
            if let Some(pc) = panel_col {
                let pk = cell_to_key(&ds.rows[rows[0]][pc]);
                if let Some(&prev) = panel_w.get(&pk) {
                    if (prev - wv).abs() > 1e-12 {
                        return Err(rc_err(407, "weights must be constant within panel"));
                    }
                } else {
                    panel_w.insert(pk, wv);
                }
            }
        }
        if ws.kind == WeightKind::PWeight && matches!(vce_opt, Some(VceMode::Oim)) {
            return Err(rc_err(198, "vce(oim) not allowed with pweights"));
        }
        if ws.kind == WeightKind::IWeight {
            let eff_vce = vce_opt.as_ref().unwrap_or(&default_vce);
            if matches!(eff_vce, VceMode::Robust | VceMode::Cluster(_)) {
                return Err(rc_err(198, "vce(robust) and vce(cluster) not allowed with iweights"));
            }
        }
    }
    let vce = match (w_spec.map(|w| w.kind), vce_opt) {
        (Some(WeightKind::PWeight), Some(VceMode::Oim)) => unreachable!(),
        (Some(WeightKind::PWeight), Some(v)) => v,
        (Some(WeightKind::PWeight), None) => match default_vce {
            VceMode::Cluster(c) => VceMode::Cluster(c),
            _ => VceMode::Robust,
        },
        (_, Some(v)) => v,
        (_, None) => default_vce,
    };
    Ok((vce, is_fweight, out_mask))
}

fn cm_vce_label(vce: &VceMode) -> &'static str {
    match vce {
        VceMode::Robust => "Robust",
        VceMode::Cluster(_) => "Cluster",
        _ => "OIM",
    }
}

fn split_top_level_comma(s: &str) -> (&str, &str) {
    let mut depth = 0usize;
    let mut in_quote = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_quote = !in_quote,
            '(' | '[' if !in_quote => depth += 1,
            ')' | ']' if !in_quote => depth = depth.saturating_sub(1),
            ',' if !in_quote && depth == 0 => return (&s[..i], s[i + 1..].trim()),
            _ => {}
        }
    }
    (s, "")
}

/// Split Stata option tokens respecting parentheses and quotes.
fn cm_opt_tokens(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    let mut in_quote = false;
    for ch in s.chars() {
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
            c if c.is_whitespace() && !in_quote && depth == 0 => {
                if !cur.trim().is_empty() {
                    out.push(cur.trim().to_string());
                }
                cur.clear();
            }
            _ => cur.push(ch),
        }
    }
    if !cur.trim().is_empty() {
        out.push(cur.trim().to_string());
    }
    out
}

fn cm_opt_paren<'a>(tok: &'a str, prefixes: &[&str]) -> Option<&'a str> {
    let lp = tok.find('(')?;
    let rp = tok.rfind(')')?;
    if rp < lp {
        return None;
    }
    let key = tok[..lp].trim().to_ascii_lowercase();
    if prefixes.iter().any(|p| key == *p) {
        Some(tok[lp + 1..rp].trim())
    } else {
        None
    }
}

fn cell_display_label(ds: &Dataset, col: usize, cell: &Cell) -> String {
    if cell.is_missing() {
        return match cell {
            Cell::ExtendedMissing(c) => format!(".{c}"),
            _ => ".".to_string(),
        };
    }
    let meta = &ds.variables[col];
    match cell {
        Cell::String(s) => s.clone(),
        Cell::Number(v) => {
            if !meta.value_label.is_empty() && v.fract() == 0.0 && v.abs() < i32::MAX as f64 {
                let iv = v.round() as i32;
                if let Some(vl) = ds.value_labels.iter().find(|s| s.name() == meta.value_label) {
                    if let Some(e) = vl.entries().iter().find(|e| e.value() == iv) {
                        return e.label().to_string();
                    }
                }
            }
            if v.fract() == 0.0 && v.abs() < 1e15 {
                format!("{}", *v as i64)
            } else {
                cm_fmt_g(*v, 9)
            }
        }
        _ => ".".to_string(),
    }
}

fn cell_sort_cmp(a: &Cell, b: &Cell) -> std::cmp::Ordering {
    match (a, b) {
        (Cell::Number(x), Cell::Number(y)) => x.total_cmp(y),
        (Cell::String(x), Cell::String(y)) => x.cmp(y),
        (Cell::Missing, Cell::Missing) => std::cmp::Ordering::Equal,
        (Cell::Missing, Cell::ExtendedMissing(_)) => std::cmp::Ordering::Less,
        (Cell::ExtendedMissing(_), Cell::Missing) => std::cmp::Ordering::Greater,
        (Cell::ExtendedMissing(x), Cell::ExtendedMissing(y)) => {
            format!("{x}").cmp(&format!("{y}"))
        }
        (Cell::Number(_), _) => std::cmp::Ordering::Less,
        (_, Cell::Number(_)) => std::cmp::Ordering::Greater,
        (Cell::String(_), _) => std::cmp::Ordering::Less,
        (_, Cell::String(_)) => std::cmp::Ordering::Greater,
    }
}

fn require_cmset(ds: &Dataset) -> Result<CmSettings, String> {
    get_cm_settings(ds).ok_or_else(|| rc_err(459, "data not cmset\nUse cmset to declare your choice-model data."))
}

fn cm_alt_stats(ds: &Dataset, case_col: usize, mask: &[bool]) -> (usize, usize, f64, usize) {
    let groups = group_rows_by_case(ds, case_col, mask);
    let n_cases = groups.len();
    if n_cases == 0 {
        return (0, 0, 0.0, 0);
    }
    let mut min_a = usize::MAX;
    let mut max_a = 0usize;
    let mut sum_a = 0usize;
    for (_, rows) in &groups {
        let m = rows.len();
        if m < min_a {
            min_a = m;
        }
        if m > max_a {
            max_a = m;
        }
        sum_a += m;
    }
    (n_cases, min_a, (sum_a as f64) / (n_cases as f64), max_a)
}

fn parse_alt_value_to_idx(alts: &[AltLevel], raw: &str) -> Result<usize, String> {
    let t = raw.trim().trim_matches('"');
    // Exact label match (case-sensitive first, then insensitive)
    if let Some(i) = alts.iter().position(|a| a.label == t) {
        return Ok(i);
    }
    if let Some(i) = alts.iter().position(|a| a.label.eq_ignore_ascii_case(t)) {
        return Ok(i);
    }
    // Numeric match
    if let Ok(v) = t.parse::<f64>() {
        if let Some(i) = alts.iter().position(|a| a.numeric_val.map(|nv| (nv - v).abs() < 1e-12).unwrap_or(false)) {
            return Ok(i);
        }
    }
    Err(rc_err(198, format!("alternative '{raw}' not found")))
}

/// Format a display name for a design term (e.g. `1.gender` -> `Male` if value-labeled).
fn cm_term_display_label(ds: &Dataset, name: &str) -> String {
    if name == "_cons" {
        return "_cons".to_string();
    }
    if let Some((lvl_s, var)) = name.split_once('.') {
        let lvl_clean = lvl_s.trim_end_matches('b');
        if let Ok(iv) = lvl_clean.parse::<i32>() {
            if let Ok(col) = ds.column_index(var) {
                let vl_name = &ds.variables[col].value_label;
                if !vl_name.is_empty() {
                    if let Some(vl) = ds.value_labels.iter().find(|s| s.name() == vl_name) {
                        if let Some(e) = vl.entries().iter().find(|e| e.value() == iv) {
                            return e.label().to_string();
                        }
                    }
                }
            }
        }
    }
    name.to_string()
}

/// Extract plain variable column indices referenced by a factor/continuous varlist (e.g. `i.gender income`).
fn cm_factor_base_cols(ds: &Dataset, tokens: &[String]) -> Result<Vec<usize>, String> {
    let mut cols = Vec::new();
    for tok in tokens {
        for part in tok.split("##").flat_map(|p| p.split('#')) {
            let mut s = part.trim();
            while let Some((prefix, rest)) = s.split_once('.') {
                let pl = prefix.to_ascii_lowercase();
                if pl == "c"
                    || pl == "i"
                    || pl == "o"
                    || pl == "l"
                    || pl == "f"
                    || pl == "d"
                    || pl == "s"
                    || pl.starts_with('l')
                    || pl.starts_with('f')
                    || pl.starts_with('i')
                    || pl.starts_with('b')
                    || pl.starts_with("ib")
                    || pl.chars().all(|c| c.is_ascii_digit() || c == 'b' || c == 'o')
                {
                    s = rest;
                } else {
                    break;
                }
            }
            if s.is_empty() {
                continue;
            }
            let c = ds.column_index(s)?;
            if !cols.contains(&c) {
                cols.push(c);
            }
        }
    }
    Ok(cols)
}

/// Extract `(var_col)` tokens preserving wildcards or abbreviations.
fn cm_expand_varlist(ds: &Dataset, text: &str) -> Result<Vec<String>, String> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for raw in trimmed.split_whitespace() {
        if raw.contains('#') || raw.contains('.') || raw.contains('(') || raw.contains(')') {
            // Keep factor/interaction expressions verbatim (expand parens below)
            out.push(raw.to_string());
        } else {
            let cols = expand_varlist_columns(ds, raw)?;
            for c in cols {
                out.push(ds.variables[c].name.clone());
            }
        }
    }
    Ok(out)
}

/// Expand parenthesized factor-var lists such as `c.firmsize#(1.edufit 1.grades)`
/// or `job##(i.female i.grades i.edufit i.workexp)` into individual space-separated tokens.
fn cm_expand_fv_tokens(ds: &Dataset, raw: &str) -> Result<Vec<String>, String> {
    let s = raw.trim();
    if s.is_empty() {
        return Ok(Vec::new());
    }
    let raw_toks = cm_opt_tokens(s);
    let mut out = Vec::new();
    for tok in raw_toks {
        // Check pattern `lhs##(a b c)` or `lhs#(a b c)`
        let mut expanded = false;
        for op in ["##(", "#("] {
            if let Some(pos) = tok.find(op) {
                if let Some(end) = tok.rfind(')') {
                    let lhs = tok[..pos].trim();
                    let inner = tok[pos + op.len()..end].trim();
                    let op_sym = if op == "##(" { "##" } else { "#" };
                    for item in inner.split_whitespace() {
                        out.push(format!("{lhs}{op_sym}{item}"));
                    }
                    expanded = true;
                    break;
                }
            }
        }
        if expanded {
            continue;
        }
        if tok.contains('#') || tok.contains('.') {
            out.push(tok);
        } else {
            let cols = expand_varlist_columns(ds, &tok)?;
            for c in cols {
                out.push(ds.variables[c].name.clone());
            }
        }
    }
    Ok(out)
}

/// Build `(eq_name, col_name, full_name)` stripes into `StataMatrix` rows/cols.
fn build_cm_matrix_b_v(
    eqs: &[String],
    names: &[String],
    b: &[f64],
    v: &[Vec<f64>],
) -> (StataMatrix, StataMatrix) {
    let p = b.len();
    let b_mat = StataMatrix {
        rows: 1,
        cols: p,
        data: b.to_vec(),
        row_names: vec!["y1".to_string()],
        col_names: names.to_vec(),
        row_eqs: vec![String::new()],
        col_eqs: eqs.to_vec(),
    };
    let v_mat = StataMatrix {
        rows: p,
        cols: p,
        data: v.iter().flatten().copied().collect(),
        row_names: names.to_vec(),
        col_names: names.to_vec(),
        row_eqs: eqs.to_vec(),
        col_eqs: eqs.to_vec(),
    };
    (b_mat, v_mat)
}

fn build_cm_fitted_regression(
    depvar_col: usize,
    depvar_name: String,
    full_names: Vec<String>,
    coefs: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    sample_mask: Vec<bool>,
    n_obs: usize,
    ll: f64,
    ll_0: Option<f64>,
    chi2: f64,
    df_m: usize,
    vce: VceMode,
    n_clust: Option<usize>,
    rank: usize,
    extra_e: HashMap<String, Cell>,
) -> FittedRegression {
    let p = coefs.len();
    let ses: Vec<f64> = (0..p)
        .map(|i| vcov.get(i).and_then(|r| r.get(i)).copied().unwrap_or(0.0).max(0.0).sqrt())
        .collect();
    FittedRegression {
        kind: ModelKind::Clogit,
        depvar_col,
        depvar_name,
        term_names: full_names,
        terms: Vec::new(),
        coefs,
        ses,
        vcov,
        noconstant: true,
        sample_mask,
        n_obs,
        df_m,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(ll),
        ll_0,
        chi2: Some(chi2),
        r2_p: ll_0.map(|l0| if l0 != 0.0 { 1.0 - ll / l0 } else { 0.0 }),
        rank,
        vce,
        n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e,
    }
}

/// Core `cmsample` classifier returning `(flags: Vec<i32>, counts: [usize; 17], n_cases_included: usize)`.
#[allow(clippy::too_many_arguments)]
fn compute_cmsample_flags(
    ds: &Dataset,
    cm: &CmSettings,
    qual_mask: &[bool],
    var_cols: &[usize],
    casevar_cols: &[usize],
    weight_col: Option<usize>,
    choice_col: Option<usize>,
    altwise: bool,
    ranks: bool,
) -> Result<(Vec<i32>, [usize; 17], usize), String> {
    let n = ds.rows.len();
    let case_col = ds.column_index(&cm.caseid)?;
    let alt_col = match &cm.altvar {
        Some(a) => Some(ds.column_index(a)?),
        None => None,
    };
    let time_col = match &cm.timevar {
        Some(t) => Some(ds.column_index(t)?),
        None => None,
    };

    let mut flags = vec![0i32; n];
    // Pass 1: row-level missing identifiers & if/in
    // Track which observations pass identifier checks into cases
    let mut case_rows: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for r in 0..n {
        if !qual_mask[r] {
            flags[r] = 1;
            continue;
        }
        if ds.rows[r][case_col].is_missing() {
            flags[r] = 2;
            continue;
        }
        if let Some(tc) = time_col {
            if ds.rows[r][tc].is_missing() {
                flags[r] = 3;
                continue;
            }
        }
        if let Some(ac) = alt_col {
            if ds.rows[r][ac].is_missing() {
                flags[r] = 4;
                if altwise {
                    continue;
                }
            }
        }
        let ck = cell_to_key(&ds.rows[r][case_col]);
        case_rows.entry(ck).or_default().push(r);
    }

    // Pass 2: case-by-case checks (reasons 4..=16)
    // Order mirrors Stata `[CM] cmsample` table!
    let mut n_cases_inc = 0usize;
    for rows in case_rows.values() {
        // If any row in the case has missing alternatives variable (and !altwise),
        // propagate reason 4 to the whole case (matching Stata cmsample).
        if !altwise && rows.iter().any(|&r| flags[r] == 4) {
            for &r in rows {
                flags[r] = 4;
            }
            continue;
        }
        // First check if any row had if/in exclusion in casewise mode? Wait: in Stata cmsample,
        // `if or in exclusion` is counted strictly for excluded rows (79 in carchoice_missing).
        // Now check varlist(5), weight(6), casevars(7), choice(8).
        let row_has_var_miss = |r: usize| var_cols.iter().any(|&c| ds.rows[r][c].is_missing());
        let row_has_w_miss = |r: usize| weight_col.map(|c| ds.rows[r][c].is_missing()).unwrap_or(false);
        let row_has_cv_miss = |r: usize| casevar_cols.iter().any(|&c| ds.rows[r][c].is_missing());
        let row_has_ch_miss = |r: usize| choice_col.map(|c| ds.rows[r][c].is_missing()).unwrap_or(false);

        let active: Vec<usize> = if altwise {
            let mut keep = Vec::new();
            for &r in rows {
                if row_has_var_miss(r) {
                    flags[r] = 5;
                } else if row_has_w_miss(r) {
                    flags[r] = 6;
                } else if row_has_cv_miss(r) {
                    flags[r] = 7;
                } else if row_has_ch_miss(r) {
                    flags[r] = 8;
                } else {
                    keep.push(r);
                }
            }
            keep
        } else {
            if rows.iter().any(|&r| row_has_var_miss(r)) {
                for &r in rows {
                    flags[r] = 5;
                }
                continue;
            }
            if rows.iter().any(|&r| row_has_w_miss(r)) {
                for &r in rows {
                    flags[r] = 6;
                }
                continue;
            }
            if rows.iter().any(|&r| row_has_cv_miss(r)) {
                for &r in rows {
                    flags[r] = 7;
                }
                continue;
            }
            if rows.iter().any(|&r| row_has_ch_miss(r)) {
                for &r in rows {
                    flags[r] = 8;
                }
                continue;
            }
            rows.clone()
        };

        if active.is_empty() {
            continue;
        }
        // Reason 9: choice sets of size one
        if active.len() == 1 {
            flags[active[0]] = 9;
            continue;
        }
        // Choice variable checks (10..=13)
        if let Some(cc) = choice_col {
            if !ranks {
                let mut not01 = false;
                let mut n_ones = 0usize;
                for &r in &active {
                    let v = ds.rows[r][cc].as_number().unwrap_or(f64::NAN);
                    if (v - 0.0).abs() > 1e-12 && (v - 1.0).abs() > 1e-12 {
                        not01 = true;
                        break;
                    }
                    if (v - 1.0).abs() <= 1e-12 {
                        n_ones += 1;
                    }
                }
                if not01 {
                    for &r in &active {
                        flags[r] = 10;
                    }
                    continue;
                }
                if n_ones == 0 {
                    for &r in &active {
                        flags[r] = 11;
                    }
                    continue;
                }
                if n_ones == active.len() {
                    for &r in &active {
                        flags[r] = 12;
                    }
                    continue;
                }
                if n_ones > 1 {
                    for &r in &active {
                        flags[r] = 13;
                    }
                    continue;
                }
            } else {
                let first_v = ds.rows[active[0]][cc].as_number().unwrap_or(f64::NAN);
                let all_same = first_v.is_finite()
                    && active.iter().skip(1).all(|&r| {
                        ds.rows[r][cc]
                            .as_number()
                            .map(|v| (v - first_v).abs() <= 1e-12)
                            .unwrap_or(false)
                    });
                if all_same {
                    let code = if first_v.abs() <= 1e-12 { 11 } else { 12 };
                    for &r in &active {
                        flags[r] = code;
                    }
                    continue;
                }
            }
        }
        // Reason 14: weight not constant within case
        if let Some(wc) = weight_col {
            let first = cell_to_key(&ds.rows[active[0]][wc]);
            if active.iter().skip(1).any(|&r| cell_to_key(&ds.rows[r][wc]) != first) {
                for &r in &active {
                    flags[r] = 14;
                }
                continue;
            }
        }
        // Reason 15: repeated alternatives within case
        if let Some(ac) = alt_col {
            let mut seen = BTreeSet::new();
            let mut dup = false;
            for &r in &active {
                if !seen.insert(cell_to_key(&ds.rows[r][ac])) {
                    dup = true;
                    break;
                }
            }
            if dup {
                for &r in &active {
                    flags[r] = 15;
                }
                continue;
            }
        }
        // Reason 16: casevars not constant within case
        let mut cv_bad = false;
        for &cvc in casevar_cols {
            let first = cell_to_key(&ds.rows[active[0]][cvc]);
            if active.iter().skip(1).any(|&r| cell_to_key(&ds.rows[r][cvc]) != first) {
                cv_bad = true;
                break;
            }
        }
        if cv_bad {
            for &r in &active {
                flags[r] = 16;
            }
            continue;
        }
        n_cases_inc += 1;
    }

    let mut counts = [0usize; 17];
    for &f in &flags {
        if (0..17).contains(&f) {
            counts[f as usize] += 1;
        }
    }
    Ok((flags, counts, n_cases_inc))
}

const CMSAMPLE_LABELS: [&str; 17] = [
    "observations included",
    "if or in exclusion",
    "caseid variable missing",
    "time variable missing",
    "alternatives variable missing",
    "varlist missing",
    "weight missing",
    "casevars missing",
    "choice variable missing",
    "choice sets of size one",
    "choice variable not 0/1*",
    "choice variable all 0",
    "choice variable all 1",
    "choice variable multiple 1s",
    "weight not constant within case*",
    "repeated alternatives within case*",
    "casevars not constant within case*",
];

/// Print a Stata-style choice-model estimation table using `e_b`, `e_v`, eqs, names, and optional eform/OR.
#[allow(clippy::too_many_arguments)]
fn print_cm_coef_table(
    ds: &Dataset,
    depvar: &str,
    eqs: &[String],
    names: &[String],
    b: &[f64],
    vcov: &[Vec<f64>],
    base_eq_label: Option<(&str, usize)>, // (label, insert_before_eq_name_pos)
    level: f64,
    eform_label: Option<&str>,
    special_eq_note: Option<&[(&str, &str)]>,
) {
    let alpha = 1.0 - level / 100.0;
    let crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let coef_hdr = eform_label.unwrap_or("Coefficient");
    let ci_hdr = format!("[{}% conf. interval]", coef_table::fmt_level(level));
    println!("{}", "-".repeat(78));
    println!(
        "{:>15} | {:>11} {:>10} {:>7} {:>8}     {ci_hdr}",
        depvar, coef_hdr, "Std. err.", "z", "P>|z|"
    );
    println!("{}+{}", "-".repeat(16), "-".repeat(61));

    let p = b.len();
    let mut prev_eq: Option<&str> = None;
    let mut eq_idx_seen = 0usize;
    let mut printed_base = false;
    let mut first_eq = true;

    for i in 0..p {
        let cur_eq = eqs[i].as_str();
        if prev_eq != Some(cur_eq) {
            if !first_eq {
                println!("{}+{}", "-".repeat(16), "-".repeat(61));
            }
            first_eq = false;
            eq_idx_seen += 1;
            if let Some((blbl, b_pos)) = base_eq_label {
                if !printed_base && eq_idx_seen == b_pos {
                    println!("{:>15}   (base alternative)", blbl);
                    println!("{}+{}", "-".repeat(16), "-".repeat(61));
                    printed_base = true;
                }
            }
            let _ = special_eq_note;
            println!("{:<15} |", cur_eq);
            prev_eq = Some(cur_eq);
        }
        let est = b[i];
        let var = vcov.get(i).and_then(|r| r.get(i)).copied().unwrap_or(0.0).max(0.0);
        let se = var.sqrt();
        let is_eform = eform_label.is_some();
        let z = if se > 0.0 { est / se } else { f64::NAN };
        let pv = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        let (d_est, d_se, d_ll, d_ul) = if is_eform {
            let eb = est.exp();
            (eb, eb * se, (est - crit * se).exp(), (est + crit * se).exp())
        } else {
            (est, se, est - crit * se, est + crit * se)
        };
        let lbl = cm_term_display_label(ds, &names[i]);
        let z_s = if z.is_finite() { format!("{z:7.2}") } else { "      .".to_string() };
        let p_s = if pv.is_finite() { format!("{pv:8.3}") } else { "       .".to_string() };
        println!(
            "{:>15} | {:>11} {:>10} {z_s} {p_s} {:>11} {:>11}",
            lbl,
            cm_fmt_g(d_est, 9),
            cm_fmt_g(d_se, 9),
            cm_fmt_g(d_ll, 9),
            cm_fmt_g(d_ul, 9)
        );
    }
    if let Some((blbl, _)) = base_eq_label {
        if !printed_base {
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
            println!("{:>15}   (base alternative)", blbl);
        }
    }
    println!("{}", "-".repeat(78));
    if eform_label.map(|s| s.eq_ignore_ascii_case("Odds ratio")).unwrap_or(false) {
        println!("Note: Exponentiated coefficients represent odds ratios.");
    }
}

/// Parse constraint specifications like `constraints(1 2)` into `(C, r)` against `full_names`.
fn parse_cm_constraints(
    constraints: &HashMap<usize, String>,
    raw: Option<&str>,
    full_names: &[String],
) -> Result<(Vec<Vec<f64>>, Vec<f64>), String> {
    let Some(s) = raw else {
        return Ok((Vec::new(), Vec::new()));
    };
    let p = full_names.len();
    let mut c_rows = Vec::new();
    let mut r_vals = Vec::new();
    for tok in s.split_whitespace() {
        let id: usize = tok
            .parse()
            .map_err(|_| rc_err(198, format!("invalid constraint number '{tok}'")))?;
        let def = constraints
            .get(&id)
            .ok_or_else(|| rc_err(111, format!("constraint {id} not found")))?;
        // Simple linear constraint parser: `[eq]var = num` or `[eq]var1 = [eq]var2`
        let (lhs, rhs) = def
            .split_once('=')
            .ok_or_else(|| rc_err(198, format!("invalid constraint {id}: {def}")))?;
        let mut row = vec![0.0; p];
        let mut r_val = 0.0;
        let find_idx = |spec: &str| -> Result<usize, String> {
            let st = spec.trim();
            if let Some(pos) = full_names.iter().position(|n| n == st) {
                return Ok(pos);
            }
            if let Some(rp) = st.find(']') {
                if let Some(lp) = st.find('[') {
                    let eq = st[lp + 1..rp].trim();
                    let vn = st[rp + 1..].trim();
                    let target = if vn.is_empty() {
                        format!("{eq}:_cons")
                    } else {
                        format!("{eq}:{vn}")
                    };
                    if let Some(pos) = full_names.iter().position(|n| n == &target) {
                        return Ok(pos);
                    }
                    // Also handle `/eq` naming
                    let target_slash = format!("/{eq}:{vn}");
                    if let Some(pos) = full_names.iter().position(|n| n == &target_slash) {
                        return Ok(pos);
                    }
                    let target_slash_c = format!("/{eq}:_cons");
                    if let Some(pos) = full_names.iter().position(|n| n == &target_slash_c) {
                        return Ok(pos);
                    }
                }
            }
            // Match bare name if unique
            let matches: Vec<usize> = full_names
                .iter()
                .enumerate()
                .filter(|(_, n)| n.split(':').nth(1) == Some(st))
                .map(|(i, _)| i)
                .collect();
            if matches.len() == 1 {
                return Ok(matches[0]);
            }
            Err(rc_err(111, format!("constraint {id}: term '{st}' not found")))
        };
        // Parse LHS sum of optional signed coefficients * terms
        let parse_side = |side: &str, sign: f64, row: &mut [f64], r_val: &mut f64| -> Result<(), String> {
            let mut normalized = String::new();
            let mut bracket = 0usize;
            for ch in side.chars() {
                match ch {
                    '[' => { bracket += 1; normalized.push(ch); }
                    ']' => { bracket = bracket.saturating_sub(1); normalized.push(ch); }
                    '+' if bracket == 0 => normalized.push_str(" + "),
                    '-' if bracket == 0 => normalized.push_str(" - "),
                    _ => normalized.push(ch),
                }
            }
            let mut cur_sign = sign;
            for part in normalized.split_whitespace() {
                if part == "+" {
                    cur_sign = sign;
                } else if part == "-" {
                    cur_sign = -sign;
                } else if let Ok(num) = part.parse::<f64>() {
                    *r_val -= cur_sign * num;
                } else if let Some((c_s, t_s)) = part.split_once('*') {
                    let coef: f64 = c_s.trim().parse().map_err(|_| rc_err(198, format!("invalid constraint term '{part}'")))?;
                    let idx = find_idx(t_s)?;
                    row[idx] += cur_sign * coef;
                } else {
                    let idx = find_idx(part)?;
                    row[idx] += cur_sign;
                }
            }
            Ok(())
        };
        parse_side(lhs, 1.0, &mut row, &mut r_val)?;
        parse_side(rhs, -1.0, &mut row, &mut r_val)?;
        c_rows.push(row);
        r_vals.push(r_val);
    }
    Ok((c_rows, r_vals))
}

/// Evaluate `cmclogit`/`cmmixlogit`/`cmmprobit` case list from dataset & design terms.
#[allow(clippy::too_many_arguments)]
fn build_choice_cases(
    ds: &Dataset,
    cm: &CmSettings,
    sample_mask: &[bool],
    dep_col: usize,
    alts: &[AltLevel],
    ind_terms: &[DesignTerm],
    rand_terms: &[DesignTerm],
    case_terms: &[DesignTerm],
    offset_col: Option<usize>,
    cluster_col: Option<usize>,
    weight_col: Option<usize>,
    require_choice: bool,
) -> Result<Vec<ChoiceCase>, String> {
    let case_col = ds.column_index(&cm.caseid)?;
    let alt_col = cm
        .altvar
        .as_deref()
        .map(|a| ds.column_index(a))
        .transpose()?
        .ok_or_else(|| rc_err(459, "alternatives variable required"))?;
    let panel_col = cm.panelvar.as_deref().map(|p| ds.column_index(p)).transpose()?;

    let groups = group_rows_by_case(ds, case_col, sample_mask);
    let mut cases = Vec::with_capacity(groups.len());
    for (ck, rows) in groups {
        // Resolve alternative indices and sort rows within case by `alt_idx` so GHK/nopivot
        // is invariant to input row order.
        let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(rows.len());
        let mut ok = true;
        for &r in &rows {
            let a_cell = &ds.rows[r][alt_col];
            let Some(aidx) = alts.iter().position(|a| a.matches_cell(a_cell)) else {
                ok = false;
                break;
            };
            pairs.push((aidx, r));
        }
        if !ok || pairs.is_empty() {
            continue;
        }
        pairs.sort_by_key(|&(a, _)| a);
        let sorted_rows: Vec<usize> = pairs.iter().map(|&(_, r)| r).collect();
        let first_r = sorted_rows[0];
        if let Some(cc) = cluster_col {
            if ds.rows[first_r][cc].is_missing() {
                continue;
            }
        }
        let case_weight = match weight_col {
            Some(wc) => match ds.rows[first_r][wc].as_number() {
                Some(w) if w.is_finite() && w > 0.0 => w,
                _ => continue,
            },
            None => 1.0,
        };
        let mut alt_indices = Vec::with_capacity(sorted_rows.len());
        let mut chosen_pos = None;
        let mut x_ind = Vec::with_capacity(sorted_rows.len());
        let mut x_rand = Vec::with_capacity(sorted_rows.len());
        let mut offsets = Vec::with_capacity(sorted_rows.len());
        for (pos, &(aidx, r)) in pairs.iter().enumerate() {
            alt_indices.push(aidx);
            if let Some(dv) = ds.rows[r][dep_col].as_number() {
                if (dv - 1.0).abs() < 1e-12 {
                    chosen_pos = Some(pos);
                }
            }
            let mut xi = Vec::with_capacity(ind_terms.len());
            for t in ind_terms {
                match t.eval(&ds.rows[r]) {
                    Some(v) => xi.push(v),
                    None => { ok = false; break; }
                }
            }
            if !ok { break; }
            x_ind.push(xi);
            let mut xr = Vec::with_capacity(rand_terms.len());
            for t in rand_terms {
                match t.eval(&ds.rows[r]) {
                    Some(v) => xr.push(v),
                    None => { ok = false; break; }
                }
            }
            if !ok { break; }
            x_rand.push(xr);
            let off = match offset_col {
                Some(oc) => match ds.rows[r][oc].as_number() {
                    Some(v) if v.is_finite() => v,
                    _ => { ok = false; break; }
                },
                None => 0.0,
            };
            offsets.push(off);
        }
        if !ok || (require_choice && chosen_pos.is_none()) {
            continue;
        }
        let mut z_case = Vec::with_capacity(case_terms.len());
        let mut z_ok = true;
        for t in case_terms {
            let mut val_opt = None;
            for &r in &sorted_rows {
                match t.eval(&ds.rows[r]) {
                    Some(v) => {
                        if val_opt.is_none() {
                            val_opt = Some(v);
                        }
                    }
                    None => {
                        z_ok = false;
                        break;
                    }
                }
            }
            if !z_ok {
                break;
            }
            if let Some(v) = val_opt {
                z_case.push(v);
            } else {
                z_ok = false;
                break;
            }
        }
        if !z_ok {
            continue;
        }
        let cluster_key = cluster_col.map(|cc| cell_to_key(&ds.rows[first_r][cc]));
        let panel_key = panel_col.map(|pc| cell_to_key(&ds.rows[first_r][pc]));
        cases.push(ChoiceCase {
            case_key: ck,
            rows: sorted_rows,
            alt_indices,
            chosen_pos,
            x_ind,
            x_rand,
            z_case,
            offsets,
            weight: case_weight,
            cluster_key,
            panel_key,
        });
    }
    Ok(cases)
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // Phase 3: cmset, cmsample, cmchoiceset, cmsummarize, cmtab
    // -----------------------------------------------------------------------

    pub(super) fn exec_cmset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let opts = cm_opt_tokens(options);
        let mut clear = false;
        let mut force = false;
        let mut noalternatives = false;
        let mut delta = 1.0_f64;
        for opt in &opts {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                clear = true;
            } else if low == "force" {
                force = true;
            } else if low == "noalternatives" || low == "noalternative" || low == "noalt" {
                noalternatives = true;
            } else if let Some(inner) = cm_opt_paren(opt, &["delta"]) {
                delta = inner.parse::<f64>().unwrap_or(1.0);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if clear {
            if let Some(ds) = self.dataset.as_mut() {
                clear_cm_settings(ds);
            }
            return Ok(());
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let toks: Vec<String> = main.split_whitespace().map(|s| s.to_string()).collect();

        if toks.is_empty() {
            let cm = require_cmset(ds)?;
            self.print_and_store_cmset(&cm, None, quiet)?;
            return Ok(());
        }

        let mut panel_gen_note = Vec::new();
        let cm = if toks.len() == 1 && !noalternatives {
            return Err(rc_err(
                198,
                "alternatives variable required unless option noalternatives is specified",
            ));
        } else if toks.len() == 3 && noalternatives {
            return Err(rc_err(
                198,
                "option noalternatives not allowed when alternatives variable is specified",
            ));
        } else if toks.len() > 3 {
            return Err(rc_err(103, "too many variables specified"));
        } else if toks.len() == 1 || (toks.len() == 2 && !noalternatives) {
            // Cross-sectional: `cmset caseid [altvar]`
            let case_col = ds.column_index(&toks[0])?;
            let case_name = ds.variables[case_col].name.clone();
            let alt_name = if toks.len() == 2 {
                let ac = ds.column_index(&toks[1])?;
                Some(ds.variables[ac].name.clone())
            } else {
                None
            };
            if !force && !noalternatives {
                if let Some(ref an) = alt_name {
                    let alt_col = ds.column_index(an)?;
                    let mut all_mask = vec![true; ds.rows.len()];
                    for (r, m) in all_mask.iter_mut().enumerate() {
                        if ds.rows[r][case_col].is_missing() {
                            *m = false;
                        }
                    }
                    let groups = group_rows_by_case(ds, case_col, &all_mask);
                    let mut size_one = 0usize;
                    let mut miss_alt_cases = 0usize;
                    let mut dup_alt_cases = 0usize;
                    for (_, rows) in &groups {
                        if rows.iter().any(|&r| ds.rows[r][alt_col].is_missing()) {
                            miss_alt_cases += 1;
                            continue;
                        }
                        if rows.len() == 1 {
                            size_one += 1;
                        }
                        let mut seen = BTreeSet::new();
                        if rows.iter().any(|&r| !seen.insert(cell_to_key(&ds.rows[r][alt_col]))) {
                            dup_alt_cases += 1;
                        }
                    }
                    if size_one > 0 && !quiet {
                        let word = if size_one == 1 { "case" } else { "cases" };
                        println!("note: {size_one} {word} ignored because it has only one alternative");
                    }
                    if miss_alt_cases > 0 && !quiet {
                        let word = if miss_alt_cases == 1 { "case has" } else { "cases have" };
                        println!("note: {miss_alt_cases} {word} missing values of {an}");
                    }
                    if dup_alt_cases > 0 {
                        return Err(rc_err(
                            459,
                            "at least one choice set has more than one instance of the same alternative",
                        ));
                    }
                }
            }
            CmSettings {
                caseid: case_name,
                altvar: if noalternatives { None } else { alt_name },
                panelvar: None,
                timevar: None,
                panelaltid: None,
                noalternatives,
            }
        } else if (toks.len() == 2 && noalternatives) || toks.len() == 3 {
            // Panel: `cmset panelvar timevar [altvar]`
            let p_col = ds.column_index(&toks[0])?;
            let t_col = ds.column_index(&toks[1])?;
            let p_name = ds.variables[p_col].name.clone();
            let t_name = ds.variables[t_col].name.clone();
            let alt_name = if toks.len() == 3 && !noalternatives {
                let ac = ds.column_index(&toks[2])?;
                Some(ds.variables[ac].name.clone())
            } else {
                None
            };

            // Generate `_caseid` from (panelvar, timevar) sorted ascending
            let n = ds.rows.len();
            let mut pt_keys: Vec<(String, Cell, Cell)> = Vec::new();
            let mut seen_pt = BTreeSet::new();
            for r in 0..n {
                let cp = &ds.rows[r][p_col];
                let ct = &ds.rows[r][t_col];
                if cp.is_missing() || ct.is_missing() {
                    continue;
                }
                let k = format!("{}|{}", cell_to_key(cp), cell_to_key(ct));
                if seen_pt.insert(k.clone()) {
                    pt_keys.push((k, cp.clone(), ct.clone()));
                }
            }
            pt_keys.sort_by(|a, b| cell_sort_cmp(&a.1, &b.1).then_with(|| cell_sort_cmp(&a.2, &b.2)));
            let mut pt_map: HashMap<String, i32> = HashMap::new();
            for (i, (k, _, _)) in pt_keys.iter().enumerate() {
                pt_map.insert(k.clone(), (i + 1) as i32);
            }
            let caseid_vals: Vec<Cell> = (0..n)
                .map(|r| {
                    let cp = &ds.rows[r][p_col];
                    let ct = &ds.rows[r][t_col];
                    if cp.is_missing() || ct.is_missing() {
                        Cell::Missing
                    } else {
                        let k = format!("{}|{}", cell_to_key(cp), cell_to_key(ct));
                        Cell::Number(pt_map[&k] as f64)
                    }
                })
                .collect();

            // Optionally generate `_panelaltid` from (panelvar, altvar)
            let panelalt_vals = if let Some(ref an) = alt_name {
                let ac = ds.column_index(an)?;
                let mut pa_keys: Vec<(String, Cell, Cell)> = Vec::new();
                let mut seen_pa = BTreeSet::new();
                for r in 0..n {
                    let cp = &ds.rows[r][p_col];
                    let ca = &ds.rows[r][ac];
                    if cp.is_missing() || ca.is_missing() {
                        continue;
                    }
                    let k = format!("{}|{}", cell_to_key(cp), cell_to_key(ca));
                    if seen_pa.insert(k.clone()) {
                        pa_keys.push((k, cp.clone(), ca.clone()));
                    }
                }
                pa_keys.sort_by(|a, b| cell_sort_cmp(&a.1, &b.1).then_with(|| cell_sort_cmp(&a.2, &b.2)));
                let mut pa_map: HashMap<String, i32> = HashMap::new();
                for (i, (k, _, _)) in pa_keys.iter().enumerate() {
                    pa_map.insert(k.clone(), (i + 1) as i32);
                }
                Some(
                    (0..n)
                        .map(|r| {
                            let cp = &ds.rows[r][p_col];
                            let ca = &ds.rows[r][ac];
                            if cp.is_missing() || ca.is_missing() {
                                Cell::Missing
                            } else {
                                let k = format!("{}|{}", cell_to_key(cp), cell_to_key(ca));
                                Cell::Number(pa_map[&k] as f64)
                            }
                        })
                        .collect::<Vec<Cell>>(),
                )
            } else {
                None
            };

            let ds_mut = self.dataset.as_mut().unwrap();
            drop_var_if_exact(ds_mut, "_caseid");
            ds_mut.add_variable("_caseid".to_string(), VariableType::Long, caseid_vals)?;
            panel_gen_note.push(format!(
                "note: case identifier _caseid generated from {p_name} and {t_name}."
            ));

            let panelalt_name = if let Some(pav) = panelalt_vals {
                let an = alt_name.as_deref().unwrap();
                drop_var_if_exact(ds_mut, "_panelaltid");
                ds_mut.add_variable("_panelaltid".to_string(), VariableType::Long, pav)?;
                panel_gen_note.push(format!(
                    "note: panel by alternatives identifier _panelaltid generated from {p_name} and {an}."
                ));
                self.panel_var = Some("_panelaltid".to_string());
                self.time_var = Some(t_name.clone());
                set_dataset_char(ds_mut, "_TSpanel", "_panelaltid");
                set_dataset_char(ds_mut, "_TStvar", &t_name);
                Some("_panelaltid".to_string())
            } else {
                self.panel_var = None;
                self.time_var = None;
                set_dataset_char(ds_mut, "_TSpanel", "");
                set_dataset_char(ds_mut, "_TStvar", "");
                None
            };

            CmSettings {
                caseid: "_caseid".to_string(),
                altvar: alt_name,
                panelvar: Some(p_name),
                timevar: Some(t_name),
                panelaltid: panelalt_name,
                noalternatives,
            }
        } else {
            return Err(rc_err(198, "invalid cmset syntax"));
        };

        let ds_mut = self.dataset.as_mut().unwrap();
        set_cm_settings(ds_mut, &cm);
        if !quiet {
            for note in &panel_gen_note {
                println!("{note}");
            }
        }
        self.print_and_store_cmset(&cm, Some(delta), quiet)?;
        Ok(())
    }

    fn print_and_store_cmset(
        &mut self,
        cm: &CmSettings,
        delta_opt: Option<f64>,
        quiet: bool,
    ) -> Result<(), String> {
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let case_col = ds.column_index(&cm.caseid)?;
        let n = ds.rows.len();
        let all_mask = vec![true; n];
        let (n_cases, alt_min, alt_avg, alt_max) = cm_alt_stats(ds, case_col, &all_mask);

        self.r_results.clear();
        self.r_results.insert("caseid".to_string(), Cell::String(cm.caseid.clone()));
        self.r_results.insert("n_cases".to_string(), Cell::Number(n_cases as f64));
        self.r_results.insert("n_alt_min".to_string(), Cell::Number(alt_min as f64));
        self.r_results.insert("n_alt_avg".to_string(), Cell::Number(alt_avg));
        self.r_results.insert("n_alt_max".to_string(), Cell::Number(alt_max as f64));

        if let Some(ref an) = cm.altvar {
            self.r_results.insert("altvar".to_string(), Cell::String(an.clone()));
            if let Ok(ac) = ds.column_index(an) {
                let mut amin = f64::INFINITY;
                let mut amax = f64::NEG_INFINITY;
                for r in 0..n {
                    if let Some(v) = ds.rows[r][ac].as_number() {
                        if v < amin { amin = v; }
                        if v > amax { amax = v; }
                    }
                }
                if amin.is_finite() {
                    self.r_results.insert("altvar_min".to_string(), Cell::Number(amin));
                    self.r_results.insert("altvar_max".to_string(), Cell::Number(amax));
                }
            }
        }

        if cm.is_panel() {
            let p_name = cm.panelvar.as_deref().unwrap();
            let t_name = cm.timevar.as_deref().unwrap();
            let t_col = ds.column_index(t_name)?;
            let delta = delta_opt.unwrap_or(1.0);
            let mut t_vals = BTreeSet::new();
            let mut t_min = f64::INFINITY;
            let mut t_max = f64::NEG_INFINITY;
            for r in 0..n {
                if let Some(v) = ds.rows[r][t_col].as_number() {
                    if v < t_min { t_min = v; }
                    if v > t_max { t_max = v; }
                    t_vals.insert((v / delta).round() as i64);
                }
            }
            let mut imin = f64::INFINITY;
            let mut imax = f64::NEG_INFINITY;
            let mut balanced = "strongly balanced";
            let mut gaps = 0usize;
            if let Some(ref paid) = cm.panelaltid {
                let pa_col = ds.column_index(paid)?;
                let mut by_pa: BTreeMap<i64, BTreeSet<i64>> = BTreeMap::new();
                for r in 0..n {
                    if let (Some(iv), Some(tv)) = (ds.rows[r][pa_col].as_number(), ds.rows[r][t_col].as_number()) {
                        if iv < imin { imin = iv; }
                        if iv > imax { imax = iv; }
                        by_pa.entry(iv.round() as i64).or_default().insert((tv / delta).round() as i64);
                    }
                }
                let full_len = t_vals.len();
                let mut any_short = false;
                let mut any_gap = false;
                for ts in by_pa.values() {
                    if ts.len() != full_len {
                        any_short = true;
                    }
                    let lo = *ts.iter().next().unwrap_or(&0);
                    let hi = *ts.iter().next_back().unwrap_or(&0);
                    if (hi - lo + 1) as usize != ts.len() {
                        any_gap = true;
                    }
                }
                if any_gap {
                    gaps = 1;
                }
                if any_short {
                    balanced = "unbalanced";
                } else if any_gap {
                    balanced = "weakly balanced";
                }
                self.r_results.insert("panelvar".to_string(), Cell::String(paid.clone()));
                self.r_results.insert("imin".to_string(), Cell::Number(imin));
                self.r_results.insert("imax".to_string(), Cell::Number(imax));
            }
            self.r_results.insert("origpanelvar".to_string(), Cell::String(p_name.to_string()));
            self.r_results.insert("timevar".to_string(), Cell::String(t_name.to_string()));
            self.r_results.insert("balanced".to_string(), Cell::String(balanced.to_string()));
            self.r_results.insert("tmin".to_string(), Cell::Number(t_min));
            self.r_results.insert("tmax".to_string(), Cell::Number(t_max));
            self.r_results.insert("tdelta".to_string(), Cell::Number(delta));
            self.r_results.insert("gaps".to_string(), Cell::Number(gaps as f64));

            if !quiet {
                println!("\nPanel data: Panels {p_name} and time {t_name}");
                println!("Case ID variable: {}", cm.caseid);
                match &cm.altvar {
                    Some(an) => println!("Alternatives variable: {an}"),
                    None => println!("Alternatives variable: <none>"),
                }
                if let Some(ref paid) = cm.panelaltid {
                    println!("Panel by alternatives variable: {paid} ({balanced})");
                }
                let gap_suffix = if gaps == 1 { ", but with gaps" } else { "" };
                println!(
                    "Time variable: {t_name}, {} to {}{gap_suffix}",
                    cm_fmt_g(t_min, 9),
                    cm_fmt_g(t_max, 9)
                );
                let u = if (delta - 1.0).abs() < 1e-12 { "unit" } else { "units" };
                println!("Delta: {} {u}", cm_fmt_g(delta, 9));
                if cm.panelaltid.is_some() {
                    println!("\nNote: Data have been xtset.");
                }
            }
        } else {
            if !quiet {
                if alt_min != alt_max && cm.altvar.is_some() {
                    println!("note: alternatives are unbalanced across choice sets.");
                }
                println!("\n{:>24} {}", "Case ID variable:", cm.caseid);
                match &cm.altvar {
                    Some(an) => println!("{:>24} {an}", "Alternatives variable:"),
                    None => println!("{:>24} <none>", "Alternatives variable:"),
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_cmsample(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut choice_var: Option<String> = None;
        let mut casevars_raw: Option<String> = None;
        let mut gen_spec: Option<(String, bool)> = None;
        let mut altwise = false;
        let mut ranks = false;
        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["choice"]) {
                choice_var = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["casevars", "casevar"]) {
                casevars_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["generate", "gen", "generat", "genera", "gener", "gene"]) {
                let (vname, gopt) = split_top_level_comma(inner);
                let replace = gopt.split_whitespace().any(|t| t.eq_ignore_ascii_case("replace"));
                gen_spec = Some((vname.trim().to_string(), replace));
            } else if low == "altwise" {
                altwise = true;
            } else if low == "ranks" || low == "rank" {
                ranks = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let var_tokens = cm_expand_fv_tokens(ds, &varlist_s)?;
        let var_cols = cm_factor_base_cols(ds, &var_tokens)?;
        let cv_tokens = match &casevars_raw {
            Some(raw) => cm_expand_fv_tokens(ds, raw)?,
            None => Vec::new(),
        };
        let cv_cols = cm_factor_base_cols(ds, &cv_tokens)?;
        let w_spec = parse_cm_weight(ds, weight_raw.as_ref())?;
        let w_col = w_spec.map(|w| w.col);
        let c_col = match &choice_var {
            Some(cv) => Some(ds.column_index(cv)?),
            None => None,
        };

        let (flags, counts, n_cases_inc) =
            compute_cmsample_flags(ds, &cm, &qual_mask, &var_cols, &cv_cols, w_col, c_col, altwise, ranks)?;
        let total = ds.rows.len();

        if !quiet {
            println!("\n{:>34} | {:>10} {:>10} {:>10}", "Reason for exclusion", "Freq.", "Percent", "Cum.");
            println!("{}+{}", "-".repeat(35), "-".repeat(35));
            let mut cum = 0usize;
            for (code, &cnt) in counts.iter().enumerate() {
                if cnt == 0 {
                    continue;
                }
                cum += cnt;
                let pct = if total > 0 { 100.0 * (cnt as f64) / (total as f64) } else { 0.0 };
                let cpct = if total > 0 { 100.0 * (cum as f64) / (total as f64) } else { 0.0 };
                println!(
                    "{:>34} | {:>10} {:>10.2} {:>10.2}",
                    CMSAMPLE_LABELS[code], cnt, pct, cpct
                );
            }
            println!("{}+{}", "-".repeat(35), "-".repeat(35));
            println!("{:>34} | {:>10} {:>10.2}", "Total", total, 100.00);
        }

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(total as f64));
        self.r_results.insert("N_included".to_string(), Cell::Number(counts[0] as f64));
        self.r_results.insert("nc_included".to_string(), Cell::Number(n_cases_inc as f64));

        if let Some((newvar, replace)) = gen_spec {
            let ds_mut = self.dataset.as_mut().unwrap();
            if ds_mut.column_index(&newvar).is_ok() {
                if replace {
                    drop_var_if_exact(ds_mut, &newvar);
                } else {
                    return Err(rc_err(110, format!("variable {newvar} already defined")));
                }
            }
            let vals: Vec<Cell> = flags.into_iter().map(|f| Cell::Number(f as f64)).collect();
            ds_mut.add_variable(newvar.clone(), VariableType::Byte, vals)?;
            let pairs: Vec<(i32, String)> = CMSAMPLE_LABELS
                .iter()
                .enumerate()
                .map(|(i, s)| (i as i32, (*s).to_string()))
                .collect();
            ds_mut.define_value_label(&newvar, &pairs, false);
            ds_mut.set_value_label_name(&newvar, &newvar)?;
        }
        Ok(())
    }

    pub(super) fn exec_cmchoiceset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (varlist_s, qualifiers) = split_qualifiers(main)?;
        let mut observations = false;
        let mut missing = false;
        let mut altwise = false;
        let mut transpose = false;
        let mut time_opt = false;
        let mut gen_var: Option<String> = None;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "observations" | "obs" | "obse" | "obser" | "observ" | "observa" | "observat" | "observati" | "observatio" | "observation") {
                observations = true;
            } else if matches!(low.as_str(), "missing" | "miss" | "missi" | "missin" | "mi") {
                missing = true;
            } else if low == "altwise" {
                altwise = true;
            } else if low == "transpose" || low == "trans" {
                transpose = true;
            } else if low == "time" {
                time_opt = true;
            } else if let Some(inner) = cm_opt_paren(&opt, &["generate", "gen", "generat"]) {
                gen_var = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let case_col = ds.column_index(&cm.caseid)?;
        let alt_name = cm.altvar.as_deref().ok_or_else(|| rc_err(459, "alternatives variable not set"))?;
        let alt_col = ds.column_index(alt_name)?;
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;

        let var_tokens = cm_expand_varlist(ds, &varlist_s)?;
        if time_opt && !var_tokens.is_empty() {
            return Err(rc_err(198, "cannot specify both varname and time"));
        }
        let by_col_opt = if time_opt {
            let tv = cm.timevar.as_deref().ok_or_else(|| rc_err(459, "data not cmset as panel data"))?;
            Some(ds.column_index(tv)?)
        } else if let Some(vn) = var_tokens.first() {
            Some(ds.column_index(vn)?)
        } else {
            None
        };

        // Determine active rows respecting casewise vs altwise deletion
        let mut active_mask = qual_mask.clone();
        for (r, m) in active_mask.iter_mut().enumerate() {
            if ds.rows[r][case_col].is_missing() || ds.rows[r][alt_col].is_missing() {
                *m = false;
            }
        }
        let raw_groups = group_rows_by_case(ds, case_col, &active_mask);

        // Build filtered case rows and validate constant-within-case for 2-way case tables
        let mut cases: Vec<(String, Vec<usize>, String)> = Vec::new();
        let mut bad_cases = 0usize;
        let mut bad_obs = 0usize;
        for (ck, rows) in raw_groups {
            let mut keep_rows = Vec::new();
            if let Some(bc) = by_col_opt {
                if !missing && !observations {
                    if altwise {
                        for &r in &rows {
                            if !ds.rows[r][bc].is_missing() {
                                keep_rows.push(r);
                            }
                        }
                    } else if rows.iter().any(|&r| ds.rows[r][bc].is_missing()) {
                        continue;
                    } else {
                        keep_rows = rows.clone();
                    }
                } else {
                    keep_rows = rows.clone();
                }
            } else {
                keep_rows = rows.clone();
            }
            if keep_rows.len() <= 1 && !observations {
                // Skip singleton choice sets in case-level tabulations? Wait: keep if not altwise?
                // In carchoice.dta all active sets have >=2 alts.
                continue;
            }
            // Check constancy of by_col within case when !observations
            if let Some(bc) = by_col_opt {
                if !observations {
                    let first_k = cell_to_key(&ds.rows[keep_rows[0]][bc]);
                    if keep_rows.iter().skip(1).any(|&r| cell_to_key(&ds.rows[r][bc]) != first_k) {
                        bad_cases += 1;
                        bad_obs += keep_rows.len();
                        continue;
                    }
                }
            }
            // Compute choice-set string: sorted numeric codes joined by space
            let mut alt_cells: Vec<Cell> = keep_rows.iter().map(|&r| ds.rows[r][alt_col].clone()).collect();
            alt_cells.sort_by(cell_sort_cmp);
            let cs_str = alt_cells
                .iter()
                .map(|c| match c {
                    Cell::Number(v) if v.fract() == 0.0 => format!("{}", *v as i64),
                    Cell::Number(v) => cm_fmt_g(*v, 9),
                    Cell::String(s) => s.clone(),
                    _ => ".".to_string(),
                })
                .collect::<Vec<_>>()
                .join(" ");
            cases.push((ck, keep_rows, cs_str));
        }

        if bad_cases > 0 {
            let vn = ds.variables[by_col_opt.unwrap()].name.clone();
            return Err(rc_err(
                459,
                format!(
                    "casevar not constant within case\nCasevar {vn} is not constant within case for {bad_cases} cases ({bad_obs} obs)."
                ),
            ));
        }

        // Assign sorted choice-set integer codes 1..=K for generate() and display ordering
        let mut unique_cs: Vec<String> = cases.iter().map(|(_, _, s)| s.clone()).collect();
        unique_cs.sort();
        unique_cs.dedup();
        let cs_to_code: HashMap<String, i32> = unique_cs
            .iter()
            .enumerate()
            .map(|(i, s)| (s.clone(), (i + 1) as i32))
            .collect();

        if let Some(bc) = by_col_opt {
            let by_name = ds.variables[bc].name.clone();
            // Collect sorted unique column keys
            let mut col_map: Vec<(Cell, String)> = Vec::new();
            let mut seen_ck = BTreeSet::new();
            let mut table: HashMap<(String, String), usize> = HashMap::new();
            for (_, rows, cs_str) in &cases {
                if observations {
                    for &r in rows {
                        let cell = ds.rows[r][bc].clone();
                        if !missing && cell.is_missing() {
                            continue;
                        }
                        let ck = cell_to_key(&cell);
                        if seen_ck.insert(ck.clone()) {
                            col_map.push((cell, ck.clone()));
                        }
                        *table.entry((cs_str.clone(), ck)).or_insert(0) += 1;
                    }
                } else {
                    let cell = ds.rows[rows[0]][bc].clone();
                    if !missing && cell.is_missing() {
                        continue;
                    }
                    let ck = cell_to_key(&cell);
                    if seen_ck.insert(ck.clone()) {
                        col_map.push((cell, ck.clone()));
                    }
                    *table.entry((cs_str.clone(), ck)).or_insert(0) += 1;
                }
            }
            col_map.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));

            let (row_labels, col_labels, mat): (Vec<String>, Vec<String>, Vec<Vec<usize>>) = if transpose {
                let rl: Vec<String> = col_map.iter().map(|(c, _)| cell_display_label(ds, bc, c)).collect();
                let cl: Vec<String> = unique_cs.clone();
                let mut m = vec![vec![0usize; cl.len()]; rl.len()];
                for (ri, (_, ck)) in col_map.iter().enumerate() {
                    for (ci, cs) in unique_cs.iter().enumerate() {
                        m[ri][ci] = *table.get(&(cs.clone(), ck.clone())).unwrap_or(&0);
                    }
                }
                (rl, cl, m)
            } else {
                let rl = unique_cs.clone();
                let cl: Vec<String> = col_map.iter().map(|(c, _)| cell_display_label(ds, bc, c)).collect();
                let mut m = vec![vec![0usize; cl.len()]; rl.len()];
                for (ri, cs) in unique_cs.iter().enumerate() {
                    for (ci, (_, ck)) in col_map.iter().enumerate() {
                        m[ri][ci] = *table.get(&(cs.clone(), ck.clone())).unwrap_or(&0);
                    }
                }
                (rl, cl, m)
            };
            let n_tot: usize = mat.iter().flat_map(|r| r.iter()).sum();
            let nr = row_labels.len();
            let nc = col_labels.len();

            if !quiet {
                let title = if time_opt {
                    format!("Tabulation of choice-set possibilities by time {by_name}")
                } else if transpose {
                    format!("Tabulation of {by_name} by choice-set possibilities")
                } else {
                    format!("Tabulation of choice-set possibilities by {by_name}")
                };
                println!("\n{title}");
                let mut hdr = format!("{:>15} |", "");
                for cl in &col_labels {
                    hdr.push_str(&format!(" {:>9}", cl));
                }
                hdr.push_str(&format!(" | {:>9}", "Total"));
                println!("{hdr}");
                println!("{}+{}+{}", "-".repeat(16), "-".repeat(10 * nc + 1), "-".repeat(10));
                let mut col_tot = vec![0usize; nc];
                for (ri, rl) in row_labels.iter().enumerate() {
                    let mut line = format!("{:>15} |", rl);
                    let mut rt = 0usize;
                    for (ci, &v) in mat[ri].iter().enumerate() {
                        line.push_str(&format!(" {:>9}", v));
                        rt += v;
                        col_tot[ci] += v;
                    }
                    line.push_str(&format!(" | {:>9}", rt));
                    println!("{line}");
                }
                println!("{}+{}+{}", "-".repeat(16), "-".repeat(10 * nc + 1), "-".repeat(10));
                let mut tline = format!("{:>15} |", "Total");
                for ct in col_tot {
                    tline.push_str(&format!(" {:>9}", ct));
                }
                tline.push_str(&format!(" | {:>9}", n_tot));
                println!("{tline}");
                let unit = if observations { "observations" } else { "cases" };
                println!("\nNote: Total is number of {unit}.");
            }
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n_tot as f64));
            self.r_results.insert("r".to_string(), Cell::Number(nr as f64));
            self.r_results.insert("c".to_string(), Cell::Number(nc as f64));
        } else {
            // One-way choice-set tabulation
            let mut counts: BTreeMap<String, usize> = BTreeMap::new();
            let mut total = 0usize;
            for (_, rows, cs_str) in &cases {
                let inc = if observations { rows.len() } else { 1 };
                *counts.entry(cs_str.clone()).or_insert(0) += inc;
                total += inc;
            }
            if !quiet {
                println!("\nTabulation of choice-set possibilities");
                println!("{:>15} | {:>10} {:>10} {:>10}", "Choice set", "Freq.", "Percent", "Cum.");
                println!("{}+{}", "-".repeat(16), "-".repeat(33));
                let mut cum = 0usize;
                for (cs, &cnt) in &counts {
                    cum += cnt;
                    let pct = if total > 0 { 100.0 * (cnt as f64) / (total as f64) } else { 0.0 };
                    let cpct = if total > 0 { 100.0 * (cum as f64) / (total as f64) } else { 0.0 };
                    println!("{:>15} | {:>10} {:>10.2} {:>10.2}", cs, cnt, pct, cpct);
                }
                println!("{}+{}", "-".repeat(16), "-".repeat(33));
                println!("{:>15} | {:>10} {:>10.2}", "Total", total, 100.00);
                let unit = if observations { "observations" } else { "cases" };
                println!("\nNote: Total is number of {unit}.");
            }
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(total as f64));
            self.r_results.insert("r".to_string(), Cell::Number(counts.len() as f64));
            self.r_results.insert("c".to_string(), Cell::Number(1.0));
        }

        if let Some(gv) = gen_var {
            let n_rows = ds.rows.len();
            let mut vals = vec![Cell::Missing; n_rows];
            for (_, rows, cs_str) in &cases {
                let code = cs_to_code[cs_str] as f64;
                for &r in rows {
                    vals[r] = Cell::Number(code);
                }
            }
            let ds_mut = self.dataset.as_mut().unwrap();
            drop_var_if_exact(ds_mut, &gv);
            ds_mut.add_variable(gv.clone(), VariableType::Byte, vals)?;
            if let Ok(col) = ds_mut.column_index(&gv) {
                ds_mut.variables[col].format = "%8.0g".to_string();
            }
            let pairs: Vec<(i32, String)> = unique_cs
                .iter()
                .enumerate()
                .map(|(i, s)| ((i + 1) as i32, s.clone()))
                .collect();
            ds_mut.define_value_label(&gv, &pairs, false);
            ds_mut.set_value_label_name(&gv, &gv)?;
        }
        Ok(())
    }

    pub(super) fn exec_cmsummarize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (varlist_s, qualifiers) = split_qualifiers(main)?;
        let mut choice_var: Option<String> = None;
        let mut stats: Vec<String> = vec!["mean".to_string()];
        let mut fmt: Option<String> = None;
        let mut time_opt = false;
        let mut altwise = false;
        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["choice"]) {
                choice_var = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["statistics", "stats", "stat", "s"]) {
                stats = inner.split_whitespace().map(|s| s.to_ascii_lowercase()).collect();
            } else if let Some(inner) = cm_opt_paren(&opt, &["format", "fmt"]) {
                fmt = Some(inner.trim().to_string());
            } else if low == "time" {
                time_opt = true;
            } else if low == "altwise" {
                altwise = true;
            } else if low == "longstub" || low.starts_with("columns(") {
                // accepted formatting hints
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let choice_name = choice_var.ok_or_else(|| rc_err(198, "option choice() required"))?;
        let c_col = ds.column_index(&choice_name)?;
        let case_col = ds.column_index(&cm.caseid)?;
        let alt_name = cm.altvar.as_deref().ok_or_else(|| rc_err(459, "alternatives variable not set"))?;
        let alt_col = ds.column_index(alt_name)?;
        let time_col = if time_opt {
            let tv = cm.timevar.as_deref().ok_or_else(|| rc_err(459, "data not cmset as panel data"))?;
            Some(ds.column_index(tv)?)
        } else {
            None
        };
        let var_names = cm_expand_varlist(ds, &varlist_s)?;
        let var_cols: Vec<usize> = var_names.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let (flags, _, _) = compute_cmsample_flags(ds, &cm, &qual_mask, &var_cols, &[], None, Some(c_col), altwise, false)?;
        let sample_mask: Vec<bool> = flags.iter().map(|&f| f == 0).collect();

        // Identify variables constant within case
        let mut const_vars = Vec::new();
        let groups = group_rows_by_case(ds, case_col, &sample_mask);
        for (&vc, vn) in var_cols.iter().zip(var_names.iter()) {
            let is_const = groups.iter().all(|(_, rows)| {
                let first = cell_to_key(&ds.rows[rows[0]][vc]);
                rows.iter().skip(1).all(|&r| cell_to_key(&ds.rows[r][vc]) == first)
            });
            if is_const {
                const_vars.push(vn.clone());
            }
        }

        let chosen_rows: Vec<usize> = (0..ds.rows.len())
            .filter(|&r| sample_mask[r] && ds.rows[r][c_col].as_number().map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false))
            .collect();
        let alts = collect_alt_levels(ds, alt_col, &chosen_rows);

        let calc_stat = |vals: &[f64], st: &str| -> f64 {
            let n = vals.len();
            if n == 0 {
                return f64::NAN;
            }
            match st {
                "n" | "count" => n as f64,
                "sum" => vals.iter().sum(),
                "mean" => vals.iter().sum::<f64>() / (n as f64),
                "min" => vals.iter().copied().fold(f64::INFINITY, f64::min),
                "max" => vals.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                "sd" => {
                    if n <= 1 { return f64::NAN; }
                    let m = vals.iter().sum::<f64>() / (n as f64);
                    (vals.iter().map(|x| (x - m) * (x - m)).sum::<f64>() / ((n - 1) as f64)).sqrt()
                }
                "median" | "p50" => {
                    let mut s = vals.to_vec();
                    s.sort_by(|a, b| a.total_cmp(b));
                    if n % 2 == 1 { s[n / 2] } else { 0.5 * (s[n / 2 - 1] + s[n / 2]) }
                }
                _ => vals.iter().sum::<f64>() / (n as f64),
            }
        };
        fn stat_title(st: &str) -> &str {
            match st {
                "n" | "count" => "N",
                "mean" => "Mean",
                "sd" => "SD",
                "min" => "Min",
                "max" => "Max",
                "median" | "p50" => "p50",
                "sum" => "Sum",
                _ => st,
            }
        }
        let fmt_val = |v: f64, st: &str| -> String {
            if !v.is_finite() {
                return ".".to_string();
            }
            if st == "n" || st == "count" {
                return format!("{}", v.round() as i64);
            }
            if let Some(ref f) = fmt {
                parser::format_cell_with_stata_fmt(&Cell::Number(v), f)
            } else {
                cm_fmt_g(v, 9)
            }
        };

        if !quiet {
            println!("\nStatistics by chosen alternatives ({choice_name} = 1)");
            if const_vars.len() == 1 {
                println!("note: {} is constant within case.", const_vars[0]);
            } else if const_vars.len() > 1 {
                println!("note: variables constant within case: {}", const_vars.join(" "));
            }
            let st_titles: Vec<&str> = stats.iter().map(|s| stat_title(s)).collect();
            println!("Summary statistics: {}", st_titles.join(", "));

            let time_slices: Vec<(Option<Cell>, Vec<usize>)> = if let Some(tc) = time_col {
                let mut t_keys: Vec<(Cell, String)> = Vec::new();
                let mut seen = BTreeSet::new();
                for &r in &chosen_rows {
                    let c = ds.rows[r][tc].clone();
                    let k = cell_to_key(&c);
                    if seen.insert(k.clone()) {
                        t_keys.push((c, k));
                    }
                }
                t_keys.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));
                let mut slices: Vec<(Option<Cell>, Vec<usize>)> = t_keys
                    .into_iter()
                    .map(|(tc_val, tk)| {
                        let sub: Vec<usize> = chosen_rows
                            .iter()
                            .copied()
                            .filter(|&r| cell_to_key(&ds.rows[r][tc]) == tk)
                            .collect();
                        (Some(tc_val), sub)
                    })
                    .collect();
                slices.push((None, chosen_rows.clone()));
                slices
            } else {
                vec![(None, chosen_rows.clone())]
            };

            let tv_name = cm.timevar.as_deref().unwrap_or("");
            let horiz_stats = var_names.len() == 1 && stats.len() > 1;
            for (t_lbl, rows_t) in time_slices {
                if let Some(ref tv) = t_lbl {
                    println!("\ntime {tv_name} = {}", cell_display_label(ds, time_col.unwrap(), tv));
                }
                if horiz_stats {
                    let vc = var_cols[0];
                    let mut hdr = format!("{:>12} |", alt_name);
                    for st in &stats {
                        hdr.push_str(&format!(" {:>10}", stat_title(st)));
                    }
                    println!("{hdr}");
                    println!("{}+{}", "-".repeat(13), "-".repeat(11 * stats.len() + 1));
                    let print_hrow = |lbl: &str, sub_rows: &[usize]| {
                        let vals: Vec<f64> = sub_rows
                            .iter()
                            .filter_map(|&r| ds.rows[r][vc].as_number())
                            .collect();
                        let mut line = format!("{:>12} |", lbl);
                        for st in &stats {
                            let v = calc_stat(&vals, st);
                            line.push_str(&format!(" {:>10}", fmt_val(v, st)));
                        }
                        println!("{line}");
                    };
                    for alt in &alts {
                        let sub: Vec<usize> = rows_t
                            .iter()
                            .copied()
                            .filter(|&r| alt.matches_cell(&ds.rows[r][alt_col]))
                            .collect();
                        print_hrow(&alt.label, &sub);
                    }
                    println!("{}+{}", "-".repeat(13), "-".repeat(11 * stats.len() + 1));
                    print_hrow("Total", &rows_t);
                } else {
                    let mut hdr = format!("{:>12} |", alt_name);
                    for vn in &var_names {
                        hdr.push_str(&format!(" {:>11}", vn));
                    }
                    println!("{hdr}");
                    println!("{}+{}", "-".repeat(13), "-".repeat(12 * var_names.len() + 1));

                    let print_block = |lbl: &str, sub_rows: &[usize]| {
                        for (si, st) in stats.iter().enumerate() {
                            let row_lbl = if si == 0 { lbl } else { "" };
                            let mut line = format!("{:>12} |", row_lbl);
                            for &vc in &var_cols {
                                let vals: Vec<f64> = sub_rows
                                    .iter()
                                    .filter_map(|&r| ds.rows[r][vc].as_number())
                                    .collect();
                                let v = calc_stat(&vals, st);
                                line.push_str(&format!(" {:>11}", fmt_val(v, st)));
                            }
                            println!("{line}");
                        }
                    };
                    for alt in &alts {
                        let sub: Vec<usize> = rows_t
                            .iter()
                            .copied()
                            .filter(|&r| alt.matches_cell(&ds.rows[r][alt_col]))
                            .collect();
                        print_block(&alt.label, &sub);
                        if stats.len() > 1 {
                            println!("{}+{}", "-".repeat(13), "-".repeat(12 * var_names.len() + 1));
                        }
                    }
                    if stats.len() == 1 {
                        println!("{}+{}", "-".repeat(13), "-".repeat(12 * var_names.len() + 1));
                    }
                    print_block("Total", &rows_t);
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_cmtab(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (varlist_s, qualifiers) = split_qualifiers(main)?;
        let mut choice_var: Option<String> = None;
        let mut show_row = false;
        let mut show_col = false;
        let mut show_cell = false;
        let mut show_chi2 = false;
        let mut show_lrchi2 = false;
        let mut nokey = false;
        let mut transpose = false;
        let mut time_opt = false;
        let mut timelast = false;
        let mut compact = false;
        let mut missing = false;
        let mut altwise = false;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["choice"]) {
                choice_var = Some(inner.trim().to_string());
            } else if low == "row" {
                show_row = true;
            } else if low == "column" || low == "col" || low == "colum" || low == "colu" {
                show_col = true;
            } else if low == "cell" || low == "cel" || low == "ce" {
                show_cell = true;
            } else if low == "chi2" || low == "chi" {
                show_chi2 = true;
            } else if low == "lrchi2" || low == "lrchi" {
                show_lrchi2 = true;
            } else if low == "nokey" {
                nokey = true;
            } else if low == "key" {
                nokey = false;
            } else if low == "transpose" || low == "trans" {
                transpose = true;
            } else if low == "time" {
                time_opt = true;
            } else if low == "timelast" {
                timelast = true;
            } else if low == "compact" {
                compact = true;
            } else if low == "missing" || low == "miss" {
                missing = true;
            } else if low == "altwise" {
                altwise = true;
            } else if matches!(low.as_str(), "sort" | "rowsort" | "colsort") {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let choice_name = choice_var.ok_or_else(|| rc_err(198, "option choice() required"))?;
        let c_col = ds.column_index(&choice_name)?;
        let case_col = ds.column_index(&cm.caseid)?;
        let alt_name = cm.altvar.as_deref().ok_or_else(|| rc_err(459, "alternatives variable not set"))?;
        let alt_col = ds.column_index(alt_name)?;
        let time_col = if time_opt {
            let tv = cm.timevar.as_deref().ok_or_else(|| rc_err(459, "data not cmset as panel data"))?;
            Some(ds.column_index(tv)?)
        } else {
            None
        };
        let var_names = cm_expand_varlist(ds, &varlist_s)?;
        let var_col = var_names.first().map(|v| ds.column_index(v)).transpose()?;
        let check_cols: Vec<usize> = if missing {
            Vec::new()
        } else {
            var_col.into_iter().collect()
        };
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let (flags, _, _) = compute_cmsample_flags(ds, &cm, &qual_mask, &check_cols, &[], None, Some(c_col), altwise, false)?;
        let sample_mask: Vec<bool> = flags.iter().map(|&f| f == 0).collect();

        let chosen_rows: Vec<usize> = (0..ds.rows.len())
            .filter(|&r| sample_mask[r] && ds.rows[r][c_col].as_number().map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false))
            .collect();
        let alts = collect_alt_levels(ds, alt_col, &chosen_rows);

        let print_2way = |title: Option<&str>, rows_sub: &[usize], row_col: usize, col_col: usize, do_row: bool, do_col: bool, do_cell: bool, do_chi2: bool, do_lr: bool, show_key: bool| -> (usize, usize, usize, f64, f64) {
            let mut r_vals: Vec<(Cell, String)> = Vec::new();
            let mut c_vals: Vec<(Cell, String)> = Vec::new();
            let mut sr = BTreeSet::new();
            let mut sc = BTreeSet::new();
            let mut tab: HashMap<(String, String), usize> = HashMap::new();
            for &r in rows_sub {
                let rv = ds.rows[r][row_col].clone();
                let cv = ds.rows[r][col_col].clone();
                let rk = cell_to_key(&rv);
                let ck = cell_to_key(&cv);
                if sr.insert(rk.clone()) { r_vals.push((rv, rk.clone())); }
                if sc.insert(ck.clone()) { c_vals.push((cv, ck.clone())); }
                *tab.entry((rk, ck)).or_insert(0) += 1;
            }
            r_vals.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));
            c_vals.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));
            let nr = r_vals.len();
            let nc = c_vals.len();
            let mut mat = vec![vec![0usize; nc]; nr];
            let mut rtot = vec![0usize; nr];
            let mut ctot = vec![0usize; nc];
            let mut ntot = 0usize;
            for (i, (_, rk)) in r_vals.iter().enumerate() {
                for (j, (_, ck)) in c_vals.iter().enumerate() {
                    let v = *tab.get(&(rk.clone(), ck.clone())).unwrap_or(&0);
                    mat[i][j] = v;
                    rtot[i] += v;
                    ctot[j] += v;
                    ntot += v;
                }
            }
            let df = nr.saturating_sub(1) * nc.saturating_sub(1);
            let mut chi2 = 0.0;
            let mut lrchi2 = 0.0;
            if ntot > 0 && df > 0 {
                for i in 0..nr {
                    for j in 0..nc {
                        let exp = (rtot[i] as f64) * (ctot[j] as f64) / (ntot as f64);
                        if exp > 0.0 {
                            let obs = mat[i][j] as f64;
                            chi2 += (obs - exp) * (obs - exp) / exp;
                            if obs > 0.0 {
                                lrchi2 += 2.0 * obs * (obs / exp).ln();
                            }
                        }
                    }
                }
            }
            let p_chi2 = if df > 0 { chi2_sf(chi2, df as f64) } else { f64::NAN };
            let p_lr = if df > 0 { chi2_sf(lrchi2, df as f64) } else { f64::NAN };

            if !quiet {
                if let Some(t) = title {
                    println!("\n{t}");
                }
                if show_key && (do_row || do_col || do_cell) {
                    println!("+----------------+");
                    println!("| Key            |");
                    println!("|----------------|");
                    println!("| frequency      |");
                    if do_row { println!("| row percentage |"); }
                    if do_col { println!("| col percentage |"); }
                    if do_cell { println!("| cell percentage|"); }
                    println!("+----------------+");
                }
                let mut hdr = format!("{:>12} |", ds.variables[row_col].name);
                for (cv, _) in &c_vals {
                    hdr.push_str(&format!(" {:>9}", cell_display_label(ds, col_col, cv)));
                }
                hdr.push_str(&format!(" | {:>9}", "Total"));
                println!("{hdr}");
                println!("{}+{}+{}", "-".repeat(13), "-".repeat(10 * nc + 1), "-".repeat(10));
                for (i, (rv, _)) in r_vals.iter().enumerate() {
                    let mut l1 = format!("{:>12} |", cell_display_label(ds, row_col, rv));
                    for j in 0..nc {
                        l1.push_str(&format!(" {:>9}", mat[i][j]));
                    }
                    l1.push_str(&format!(" | {:>9}", rtot[i]));
                    println!("{l1}");
                    if do_row {
                        let mut lr = format!("{:>12} |", "");
                        for j in 0..nc {
                            let pct = if rtot[i] > 0 { 100.0 * (mat[i][j] as f64) / (rtot[i] as f64) } else { 0.0 };
                            lr.push_str(&format!(" {:>9.2}", pct));
                        }
                        lr.push_str(&format!("   {:>9.2}", 100.00));
                        println!("{lr}");
                    }
                    if do_col {
                        let mut lc = format!("{:>12} |", "");
                        for j in 0..nc {
                            let pct = if ctot[j] > 0 { 100.0 * (mat[i][j] as f64) / (ctot[j] as f64) } else { 0.0 };
                            lc.push_str(&format!(" {:>9.2}", pct));
                        }
                        let tp = if ntot > 0 { 100.0 * (rtot[i] as f64) / (ntot as f64) } else { 0.0 };
                        lc.push_str(&format!(" | {:>9.2}", tp));
                        println!("{lc}");
                    }
                    if do_cell {
                        let mut lce = format!("{:>12} |", "");
                        for j in 0..nc {
                            let pct = if ntot > 0 { 100.0 * (mat[i][j] as f64) / (ntot as f64) } else { 0.0 };
                            lce.push_str(&format!(" {:>9.2}", pct));
                        }
                        let tp = if ntot > 0 { 100.0 * (rtot[i] as f64) / (ntot as f64) } else { 0.0 };
                        lce.push_str(&format!(" | {:>9.2}", tp));
                        println!("{lce}");
                    }
                    if do_row || do_col || do_cell {
                        println!("{}+{}+{}", "-".repeat(13), "-".repeat(10 * nc + 1), "-".repeat(10));
                    }
                }
                let mut tl = format!("{:>12} |", "Total");
                for j in 0..nc {
                    tl.push_str(&format!(" {:>9}", ctot[j]));
                }
                tl.push_str(&format!(" | {:>9}", ntot));
                println!("{tl}");
                if do_col {
                    let mut tc = format!("{:>12} |", "");
                    for _ in 0..nc {
                        tc.push_str(&format!(" {:>9.2}", 100.00));
                    }
                    tc.push_str(&format!(" | {:>9.2}", 100.00));
                    println!("{tc}");
                }
                if do_chi2 {
                    println!("\n          Pearson chi2({df}) = {chi2:8.4}   Pr = {p_chi2:5.3}");
                }
                if do_lr {
                    println!(" likelihood-ratio chi2({df}) = {lrchi2:8.4}   Pr = {p_lr:5.3}");
                }
            }
            (ntot, nr, nc, chi2, p_chi2)
        };

        self.r_results.clear();
        if let (Some(vc), Some(tc)) = (var_col, time_col) {
            let vname = ds.variables[vc].name.clone();
            let tname = ds.variables[tc].name.clone();
            if compact && timelast {
                // Compact cross-tab: alt rows, (var x time) columns
                let mut v_keys: Vec<(Cell, String)> = Vec::new();
                let mut t_keys: Vec<(Cell, String)> = Vec::new();
                let mut sv = BTreeSet::new();
                let mut st = BTreeSet::new();
                let mut tab: HashMap<(String, String, String), usize> = HashMap::new();
                for &r in &chosen_rows {
                    let ak = cell_to_key(&ds.rows[r][alt_col]);
                    let vc_val = ds.rows[r][vc].clone();
                    let tc_val = ds.rows[r][tc].clone();
                    let vk = cell_to_key(&vc_val);
                    let tk = cell_to_key(&tc_val);
                    if sv.insert(vk.clone()) { v_keys.push((vc_val, vk.clone())); }
                    if st.insert(tk.clone()) { t_keys.push((tc_val, tk.clone())); }
                    *tab.entry((ak, vk, tk)).or_insert(0) += 1;
                }
                v_keys.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));
                t_keys.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));
                if !quiet {
                    println!("\nTabulation of chosen alternatives ({choice_name} = 1) by {vname} and {tname}");
                    let mut hdr = format!("{:>12} |", alt_name);
                    for (vv, _) in &v_keys {
                        for (tv, _) in &t_keys {
                            hdr.push_str(&format!(" {:>6}", format!("{}#{}", cell_display_label(ds, vc, vv), cell_display_label(ds, tc, tv))));
                        }
                    }
                    println!("{hdr}");
                    for alt in &alts {
                        let ak = match (alt.numeric_val, &alt.string_val) {
                            (Some(v), _) => cell_to_key(&Cell::Number(v)),
                            (_, Some(s)) => format!("S:{s}"),
                            _ => String::new(),
                        };
                        let mut line = format!("{:>12} |", alt.label);
                        for (_, vk) in &v_keys {
                            for (_, tk) in &t_keys {
                                let cnt = *tab.get(&(ak.clone(), vk.clone(), tk.clone())).unwrap_or(&0);
                                line.push_str(&format!(" {:>6}", cnt));
                            }
                        }
                        println!("{line}");
                    }
                }
                self.r_results.insert("N".to_string(), Cell::Number(chosen_rows.len() as f64));
                self.r_results.insert("r".to_string(), Cell::Number(alts.len() as f64));
                self.r_results.insert("c".to_string(), Cell::Number((v_keys.len() * t_keys.len()) as f64));
            } else {
                // Separate 2-way tables sliced by time (or by var if timelast)
                let (slice_col, slice_name, inner_col) = if timelast {
                    (vc, vname.clone(), tc)
                } else {
                    (tc, format!("time {tname}"), vc)
                };
                let mut s_keys: Vec<(Cell, String)> = Vec::new();
                let mut seen = BTreeSet::new();
                for &r in &chosen_rows {
                    let c = ds.rows[r][slice_col].clone();
                    let k = cell_to_key(&c);
                    if seen.insert(k.clone()) { s_keys.push((c, k)); }
                }
                s_keys.sort_by(|a, b| cell_sort_cmp(&a.0, &b.0));
                let (rc, cc) = if transpose { (inner_col, alt_col) } else { (alt_col, inner_col) };
                for (sv, sk) in s_keys {
                    let sub: Vec<usize> = chosen_rows
                        .iter()
                        .copied()
                        .filter(|&r| cell_to_key(&ds.rows[r][slice_col]) == sk)
                        .collect();
                    let sv_s = match &sv {
                        Cell::Number(v) if v.fract() == 0.0 && v.abs() < 1e15 => {
                            format!("{}", *v as i64)
                        }
                        _ => cell_display_label(ds, slice_col, &sv),
                    };
                    let t_lbl = format!("{slice_name} = {sv_s}");
                    let (nt, nr, nc, ch, pv) = print_2way(
                        Some(&t_lbl), &sub, rc, cc, show_row, show_col, show_cell, show_chi2, show_lrchi2, !nokey,
                    );
                    self.r_results.insert("N".to_string(), Cell::Number(nt as f64));
                    self.r_results.insert("r".to_string(), Cell::Number(nr as f64));
                    self.r_results.insert("c".to_string(), Cell::Number(nc as f64));
                    if show_chi2 {
                        self.r_results.insert("chi2".to_string(), Cell::Number(ch));
                        self.r_results.insert("p".to_string(), Cell::Number(pv));
                    }
                }
            }
        } else if let Some(vc) = var_col {
            let groups = group_rows_by_case(ds, case_col, &sample_mask);
            let is_const = groups.iter().all(|(_, rows)| {
                let first = cell_to_key(&ds.rows[rows[0]][vc]);
                rows.iter().skip(1).all(|&r| cell_to_key(&ds.rows[r][vc]) == first)
            });
            if is_const && !quiet {
                println!("note: {} is constant within case.", ds.variables[vc].name);
            }
            let (rc, cc) = if transpose { (vc, alt_col) } else { (alt_col, vc) };
            let (nt, nr, nc, ch, pv) = print_2way(
                Some(&format!("Tabulation of chosen alternatives ({choice_name} = 1)")),
                &chosen_rows, rc, cc, show_row, show_col, show_cell, show_chi2, show_lrchi2, !nokey,
            );
            self.r_results.insert("N".to_string(), Cell::Number(nt as f64));
            self.r_results.insert("r".to_string(), Cell::Number(nr as f64));
            self.r_results.insert("c".to_string(), Cell::Number(nc as f64));
            if show_chi2 {
                self.r_results.insert("chi2".to_string(), Cell::Number(ch));
                self.r_results.insert("p".to_string(), Cell::Number(pv));
            }
        } else if let Some(tc) = time_col {
            let (rc, cc) = if transpose { (tc, alt_col) } else { (alt_col, tc) };
            let (nt, nr, nc, ch, pv) = print_2way(
                Some(&format!("Tabulation of chosen alternatives ({choice_name} = 1)")),
                &chosen_rows, rc, cc, show_row, show_col, show_cell, show_chi2, show_lrchi2, !nokey,
            );
            self.r_results.insert("N".to_string(), Cell::Number(nt as f64));
            self.r_results.insert("r".to_string(), Cell::Number(nr as f64));
            self.r_results.insert("c".to_string(), Cell::Number(nc as f64));
            if show_chi2 {
                self.r_results.insert("chi2".to_string(), Cell::Number(ch));
                self.r_results.insert("p".to_string(), Cell::Number(pv));
            }
        } else {
            // One-way tabulation of chosen alternatives
            let total = chosen_rows.len();
            let mut counts: Vec<(String, usize)> = Vec::new();
            for alt in &alts {
                let cnt = chosen_rows.iter().filter(|&&r| alt.matches_cell(&ds.rows[r][alt_col])).count();
                counts.push((alt.label.clone(), cnt));
            }
            if !quiet {
                println!("\nTabulation of chosen alternatives ({choice_name} = 1)");
                println!("{:>15} | {:>10} {:>10} {:>10}", alt_name, "Freq.", "Percent", "Cum.");
                println!("{}+{}", "-".repeat(16), "-".repeat(33));
                let mut cum = 0usize;
                for (lbl, cnt) in &counts {
                    cum += *cnt;
                    let pct = if total > 0 { 100.0 * (*cnt as f64) / (total as f64) } else { 0.0 };
                    let cpct = if total > 0 { 100.0 * (cum as f64) / (total as f64) } else { 0.0 };
                    println!("{:>15} | {:>10} {:>10.2} {:>10.2}", lbl, cnt, pct, cpct);
                }
                println!("{}+{}", "-".repeat(16), "-".repeat(33));
                println!("{:>15} | {:>10} {:>10.2}", "Total", total, 100.00);
            }
            self.r_results.insert("N".to_string(), Cell::Number(total as f64));
            self.r_results.insert("r".to_string(), Cell::Number(counts.len() as f64));
            self.r_results.insert("c".to_string(), Cell::Number(1.0));
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Phase 4: cmclogit, cmrologit, nlogitgen, nlogittree, nlogit
    // -----------------------------------------------------------------------

    pub(super) fn exec_cmclogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut casevars_raw: Option<String> = None;
        let mut basealt_raw: Option<String> = None;
        let mut noconstant = false;
        let mut altwise = false;
        let mut offset_var: Option<String> = None;
        let mut cns_raw: Option<String> = None;
        let mut vce_opt: Option<VceMode> = None;
        let mut show_or = false;
        let mut noheader = false;
        let mut nolog = false;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["casevars", "casevar", "casev", "case"]) {
                casevars_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["basealternative", "basealt", "base"]) {
                basealt_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["offset", "off"]) {
                offset_var = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["constraints", "constraint", "cons", "c"]) {
                cns_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let kind = toks.next().unwrap_or("").to_ascii_lowercase();
                if kind == "oim" {
                    vce_opt = Some(VceMode::Oim);
                } else if kind == "robust" || kind == "rob" || kind == "r" {
                    vce_opt = Some(VceMode::Robust);
                } else if kind == "cluster" || kind == "cl" || kind == "clust" {
                    let cv = toks.next().ok_or_else(|| rc_err(198, "vce(cluster) requires variable"))?;
                    vce_opt = Some(VceMode::Cluster(cv.to_string()));
                } else {
                    return Err(rc_err(198, format!("invalid vce({inner})")));
                }
            } else if matches!(low.as_str(), "noconstant" | "nocons" | "noconst" | "noco") {
                noconstant = true;
            } else if low == "altwise" {
                altwise = true;
            } else if low == "or" {
                show_or = true;
            } else if low == "noheader" || low == "nohead" {
                noheader = true;
            } else if low == "nolog" {
                nolog = true;
            } else if cm_opt_paren(&opt, &["level", "l"]).is_some() {
                // handled by Interpreter wrapper
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Replay mode
        if varlist_s.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() && weight_raw.is_none() {
            let Some(cm_state) = self.last_choice_model.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            if cm_state.kind != ChoiceModelKind::CmClogit {
                return Err(rc_err(301, "last estimates not found"));
            }
            if !quiet {
                self.print_cmclogit(&cm_state, show_or, noheader, self.level);
            }
            return Ok(());
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let alt_name = cm.altvar.clone().ok_or_else(|| rc_err(459, "alternatives variable not set"))?;
        let alt_col = ds.column_index(&alt_name)?;
        let case_col = ds.column_index(&cm.caseid)?;

        let all_toks = cm_expand_fv_tokens(ds, &varlist_s)?;
        if all_toks.is_empty() {
            return Err(rc_err(102, "depvar required"));
        }
        let depvar_name = all_toks[0].clone();
        let dep_col = ds.column_index(&depvar_name)?;
        let ind_tokens = all_toks[1..].to_vec();
        let case_tokens = match &casevars_raw {
            Some(raw) => cm_expand_fv_tokens(ds, raw)?,
            None => Vec::new(),
        };
        let mut ind_base_cols = cm_factor_base_cols(ds, &ind_tokens)?;
        let mut case_base_cols = cm_factor_base_cols(ds, &case_tokens)?;
        let offset_col = offset_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
        if let Some(oc) = offset_col {
            if !ind_base_cols.contains(&oc) {
                ind_base_cols.push(oc);
            }
        }
        let w_spec = parse_cm_weight(ds, weight_raw.as_ref())?;
        let (wtype, wexp) = cm_weight_meta(weight_raw.as_ref());
        let panel_default_note = vce_opt.is_none() && cm.panelvar.is_some();
        let default_vce = if let Some(ref pv) = cm.panelvar {
            VceMode::Cluster(pv.clone())
        } else {
            VceMode::Oim
        };
        let vce_pre = vce_opt.clone().unwrap_or_else(|| default_vce.clone());
        let cluster_col = match &vce_pre {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        if let Some(cc) = cluster_col {
            if !case_base_cols.contains(&cc) {
                case_base_cols.push(cc);
            }
        }
        let panel_col = cm.panelvar.as_deref().map(|pv| ds.column_index(pv)).transpose()?;

        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let (flags, _, _) = compute_cmsample_flags(
            ds, &cm, &qual_mask, &ind_base_cols, &case_base_cols,
            w_spec.as_ref().map(|w| w.col), Some(dep_col), altwise, false,
        )?;
        let sample_mask_0: Vec<bool> = flags.iter().map(|&f| f == 0).collect();
        let (vce, is_fweight, sample_mask) = validate_cm_weights_and_vce(
            ds, w_spec.as_ref(), &sample_mask_0, case_col, panel_col, vce_opt, default_vce,
        )?;
        let est_rows: Vec<usize> = (0..ds.rows.len()).filter(|&r| sample_mask[r]).collect();
        if est_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let alts = collect_alt_levels(ds, alt_col, &est_rows);
        if alts.len() < 2 {
            return Err(rc_err(459, "fewer than 2 alternatives"));
        }
        let base_idx = if let Some(ref b) = basealt_raw {
            parse_alt_value_to_idx(&alts, b)?
        } else {
            // Default: most frequently chosen alternative (weighted; ties broken by lowest value)
            let mut best_i = 0usize;
            let mut best_w = -1.0_f64;
            for (i, a) in alts.iter().enumerate() {
                let wt: f64 = est_rows
                    .iter()
                    .filter(|&&r| {
                        a.matches_cell(&ds.rows[r][alt_col])
                            && ds.rows[r][dep_col].as_number().map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false)
                    })
                    .map(|&r| {
                        w_spec
                            .as_ref()
                            .and_then(|ws| ds.rows[r][ws.col].as_number())
                            .unwrap_or(1.0)
                    })
                    .sum();
                if wt > best_w + 1e-12 {
                    best_w = wt;
                    best_i = i;
                }
            }
            best_i
        };

        let (ind_term_names, ind_terms) = expand_rhs_design_with_cons(ds, &ind_tokens, &est_rows, false)?;
        let (case_term_names, case_terms) = expand_rhs_design_with_cons(ds, &case_tokens, &est_rows, false)?;

        let cases = build_choice_cases(
            ds, &cm, &sample_mask, dep_col, &alts, &ind_terms, &[], &case_terms,
            offset_col, cluster_col, w_spec.as_ref().map(|w| w.col), true,
        )?;
        let (eqs, names, full_names) =
            build_logit_param_layout(&alt_name, &ind_term_names, &alts, base_idx, &case_term_names, noconstant);
        let (c_rows, r_vals) = parse_cm_constraints(&self.constraints, cns_raw.as_deref(), &full_names)?;
        let free_rank = ConstraintBasis::from_constraints(full_names.len(), &c_rows, &r_vals)?.d;

        if !quiet && panel_default_note {
            let pv = cm.panelvar.as_deref().unwrap_or("");
            println!("note: data were cmset as panel data, and the default vcetype for panel data is vce(cluster {pv}); see cmclogit.");
        }
        let mut log_cb = |iter: usize, ll: f64| {
            if !quiet && !nolog {
                println!("Iteration {iter}:  Log likelihood = {:>12.5}", ll);
            }
        };
        let (theta, vcov, ll, ic, converged, n_clust) = fit_cmclogit(
            &cases,
            ind_terms.len(),
            case_terms.len(),
            alts.len(),
            base_idx,
            noconstant,
            &vce,
            is_fweight,
            &c_rows,
            &r_vals,
            &mut log_cb,
        )?;

        let test_indices: Vec<usize> = (0..names.len()).filter(|&i| names[i] != "_cons").collect();
        let (chi2, df_m, p_val) = compute_model_wald(&theta, &vcov, &test_indices);
        let n_obs: usize = if is_fweight {
            cases.iter().map(|c| (c.weight.round() as usize) * c.rows.len()).sum()
        } else {
            cases.iter().map(|c| c.rows.len()).sum()
        };
        let (n_cases_raw, alt_min, alt_avg_raw, alt_max) = cm_alt_stats(ds, case_col, &sample_mask);
        let n_cases = if is_fweight {
            cases.iter().map(|c| c.weight.round() as usize).sum()
        } else {
            n_cases_raw
        };
        let alt_avg = if is_fweight && n_cases > 0 {
            n_obs as f64 / n_cases as f64
        } else {
            alt_avg_raw
        };
        let n_panels = cm.panelvar.as_deref().map(|pv| {
            ds.column_index(pv).ok().map(|pc| {
                est_rows.iter().map(|&r| cell_to_key(&ds.rows[r][pc])).collect::<BTreeSet<_>>().len()
            }).unwrap_or(0)
        });

        let state = ChoiceModelState {
            kind: ChoiceModelKind::CmClogit,
            depvar_name: depvar_name.clone(),
            depvar_col: dep_col,
            caseid_name: cm.caseid.clone(),
            caseid_col: case_col,
            altvar_name: Some(alt_name.clone()),
            altvar_col: Some(alt_col),
            panelvar_name: cm.panelvar.clone(),
            timevar_name: cm.timevar.clone(),
            alts: alts.clone(),
            base_idx,
            noconstant,
            offset_col,
            reverse: false,
            incomplete_code: None,
            ties_method: String::new(),
            ind_tokens,
            ind_term_names,
            ind_terms,
            case_tokens,
            case_term_names,
            case_terms,
            param_eqs: eqs.clone(),
            param_names: names.clone(),
            full_names: full_names.clone(),
            theta: theta.clone(),
            vcov: vcov.clone(),
            display_b: theta.clone(),
            display_vcov: vcov.clone(),
            sample_mask: sample_mask.clone(),
            n_obs,
            n_cases,
            n_panels,
            ll,
            ll_0: None,
            chi2,
            df_m,
            p_val,
            chi2_c: None,
            df_c: None,
            p_c: None,
            vce: vce.clone(),
            n_clust,
            rank: free_rank,
            wtype,
            wexp,
            ic,
            converged,
            alt_min,
            alt_avg,
            alt_max,
            mix: None,
            probit: None,
            nlogit: None,
        };

        self.store_choice_model_eclass(&state, "cmclogit");
        if !quiet {
            self.print_cmclogit(&state, show_or, noheader, self.level);
        }
        Ok(())
    }

    fn store_choice_model_eclass(&mut self, state: &ChoiceModelState, cmd_name: &str) {
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        self.e_results.insert("depvar".to_string(), Cell::String(state.depvar_name.clone()));
        self.e_results.insert("caseid".to_string(), Cell::String(state.caseid_name.clone()));
        if let Some(ref av) = state.altvar_name {
            self.e_results.insert("altvar".to_string(), Cell::String(av.clone()));
        }
        if let Some(ref pv) = state.panelvar_name {
            self.e_results.insert("panelvar".to_string(), Cell::String(pv.clone()));
        }
        if let Some(ref tv) = state.timevar_name {
            self.e_results.insert("timevar".to_string(), Cell::String(tv.clone()));
        }
        self.e_results.insert("N".to_string(), Cell::Number(state.n_obs as f64));
        self.e_results.insert("N_case".to_string(), Cell::Number(state.n_cases as f64));
        self.e_results.insert("k_alt".to_string(), Cell::Number(state.alts.len() as f64));
        self.e_results.insert("k_indvars".to_string(), Cell::Number(state.ind_tokens.len() as f64));
        self.e_results.insert("k_casevars".to_string(), Cell::Number(state.case_tokens.len() as f64));
        self.e_results.insert("i_base".to_string(), Cell::Number((state.base_idx + 1) as f64));
        if let Some(alt) = state.alts.get(state.base_idx) {
            if let Some(nv) = alt.numeric_val {
                self.e_results.insert("base".to_string(), Cell::Number(nv));
            }
        }
        self.e_results.insert("alt_min".to_string(), Cell::Number(state.alt_min as f64));
        self.e_results.insert("alt_avg".to_string(), Cell::Number(state.alt_avg));
        self.e_results.insert("alt_max".to_string(), Cell::Number(state.alt_max as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(state.ll));
        if let Some(l0) = state.ll_0 {
            self.e_results.insert("ll_0".to_string(), Cell::Number(l0));
        }
        self.e_results.insert("chi2".to_string(), Cell::Number(state.chi2));
        self.e_results.insert("df_m".to_string(), Cell::Number(state.df_m as f64));
        self.e_results.insert("p".to_string(), Cell::Number(state.p_val));
        if let Some(cc) = state.chi2_c {
            self.e_results.insert("chi2_c".to_string(), Cell::Number(cc));
        }
        if let Some(dc) = state.df_c {
            self.e_results.insert("df_c".to_string(), Cell::Number(dc as f64));
        }
        if let Some(pc) = state.p_c {
            self.e_results.insert("p_c".to_string(), Cell::Number(pc));
        }
        self.e_results.insert("rank".to_string(), Cell::Number(state.rank as f64));
        self.e_results.insert("k".to_string(), Cell::Number(state.rank as f64));
        if let Some(ref wt) = state.wtype {
            self.e_results.insert("wtype".to_string(), Cell::String(wt.clone()));
        }
        if let Some(ref we) = state.wexp {
            self.e_results.insert("wexp".to_string(), Cell::String(we.clone()));
        }
        self.e_results.insert("converged".to_string(), Cell::Number(if state.converged { 1.0 } else { 0.0 }));
        self.e_results.insert("ic".to_string(), Cell::Number(state.ic as f64));
        let (vce_s, vcetype_s) = match &state.vce {
            VceMode::Cluster(cv) => {
                self.e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
                ("cluster", "Robust")
            }
            VceMode::Robust => ("robust", "Robust"),
            _ => ("oim", ""),
        };
        self.e_results.insert("vce".to_string(), Cell::String(vce_s.to_string()));
        if !vcetype_s.is_empty() {
            self.e_results.insert("vcetype".to_string(), Cell::String(vcetype_s.to_string()));
        }
        if let Some(nc) = state.n_clust {
            self.e_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));

        let (b_mat, v_mat) = build_cm_matrix_b_v(&state.param_eqs, &state.param_names, &state.display_b, &state.display_vcov);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);

        let fitted = build_cm_fitted_regression(
            state.depvar_col,
            state.depvar_name.clone(),
            state.full_names.clone(),
            state.display_b.clone(),
            state.display_vcov.clone(),
            state.sample_mask.clone(),
            state.n_obs,
            state.ll,
            state.ll_0,
            state.chi2,
            state.df_m,
            state.vce.clone(),
            state.n_clust,
            state.rank,
            self.e_results.clone(),
        );
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.last_regression = Some(fitted);
        self.e_sample = Some(state.sample_mask.clone());
        self.last_choice_model = Some(state.clone());
    }

    fn print_cmclogit(&self, state: &ChoiceModelState, show_or: bool, noheader: bool, level: f64) {
        let ds = self.dataset.as_ref().unwrap();
        if !noheader {
            println!("\n{:<46} Number of obs     = {:>10}", "Conditional logit choice model", fmt_int_comma(state.n_obs));
            println!("{:<46} Number of cases   = {:>10}", format!("Case ID variable: {}", state.caseid_name), fmt_int_comma(state.n_cases));
            if let Some(ref av) = state.altvar_name {
                println!("{:<46} Alts per case: min = {:>10}", format!("Alternatives variable: {av}"), state.alt_min);
            }
            println!("{:<46}               avg = {:>10.1}", "", state.alt_avg);
            println!("{:<46}               max = {:>10}", "", state.alt_max);
            let w_hdr = format!("Wald chi2({})", state.df_m);
        println!("{:<46} {:<17} = {:>10.2}", "", w_hdr, state.chi2);
            let ll_lbl = match state.vce {
                VceMode::Robust | VceMode::Cluster(_) => "Log pseudolikelihood",
                _ => "Log likelihood",
            };
            println!("{:<46} Prob > chi2       = {:>10.4}", format!("{ll_lbl} = {:>12}", cm_fmt_g(state.ll, 10)), state.p_val);
            if let (Some(nc), VceMode::Cluster(cv)) = (state.n_clust, &state.vce) {
                println!("{:>78}", format!("(Std. err. adjusted for {nc} clusters in {cv})"));
            }
        }
        // Position of base alternative among equation blocks (ind_eq is 1, case eqs start at 2)
        let base_lbl = state.alts[state.base_idx].label.as_str();
        let b_pos = if state.ind_terms.is_empty() { 1 + state.base_idx } else { 2 + state.base_idx };
        let eform = if show_or { Some("Odds ratio") } else { None };
        print_cm_coef_table(
            ds,
            &state.depvar_name,
            &state.param_eqs,
            &state.param_names,
            &state.display_b,
            &state.display_vcov,
            Some((base_lbl, b_pos)),
            level,
            eform,
            None,
        );
    }

    pub(super) fn exec_cmrologit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut ties_opt: Option<String> = None;
        let mut reverse = false;
        let mut incomplete: Option<f64> = Some(0.0);
        let mut notestrhs = false;
        let mut vce_opt: Option<VceMode> = None;
        let mut nolog = false;
        let mut noheader = false;
        let mut offset_var: Option<String> = None;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["ties", "tie"]) {
                ties_opt = Some(inner.trim().to_ascii_lowercase());
            } else if let Some(inner) = cm_opt_paren(&opt, &["incomplete", "inc"]) {
                let t = inner.trim();
                incomplete = if t == "." { None } else { t.parse::<f64>().ok() };
            } else if let Some(inner) = cm_opt_paren(&opt, &["offset", "off"]) {
                offset_var = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let kind = toks.next().unwrap_or("").to_ascii_lowercase();
                if kind == "oim" {
                    vce_opt = Some(VceMode::Oim);
                } else if kind == "robust" || kind == "rob" {
                    vce_opt = Some(VceMode::Robust);
                } else if kind == "cluster" || kind == "cl" || kind == "clust" {
                    let cv = toks.next().ok_or_else(|| rc_err(198, "vce(cluster) requires variable"))?;
                    vce_opt = Some(VceMode::Cluster(cv.to_string()));
                } else {
                    return Err(rc_err(198, format!("invalid vce({inner})")));
                }
            } else if low == "reverse" || low == "rev" {
                reverse = true;
            } else if low == "notestrhs" {
                notestrhs = true;
            } else if low == "nolog" {
                nolog = true;
            } else if low == "noheader" || low == "nohead" {
                noheader = true;
            } else if cm_opt_paren(&opt, &["level", "l"]).is_some() {
                // handled outside
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if varlist_s.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() && weight_raw.is_none() {
            let Some(cm_state) = self.last_choice_model.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            if cm_state.kind != ChoiceModelKind::CmRologit {
                return Err(rc_err(301, "last estimates not found"));
            }
            if !quiet {
                self.print_cmrologit(&cm_state, noheader, self.level);
            }
            return Ok(());
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let case_col = ds.column_index(&cm.caseid)?;
        let all_toks = cm_expand_fv_tokens(ds, &varlist_s)?;
        if all_toks.is_empty() {
            return Err(rc_err(102, "depvar required"));
        }
        let depvar_name = all_toks[0].clone();
        let dep_col = ds.column_index(&depvar_name)?;
        let rhs_tokens = all_toks[1..].to_vec();
        let mut rhs_base_cols = cm_factor_base_cols(ds, &rhs_tokens)?;
        let offset_col = offset_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
        if let Some(oc) = offset_col {
            if !rhs_base_cols.contains(&oc) {
                rhs_base_cols.push(oc);
            }
        }
        let w_spec = parse_cm_weight(ds, weight_raw.as_ref())?;
        let (wtype, wexp) = cm_weight_meta(weight_raw.as_ref());
        let vce_pre = vce_opt.clone().unwrap_or(VceMode::Oim);
        let cluster_col = match &vce_pre {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        let mut casevar_cols = Vec::new();
        if let Some(cc) = cluster_col {
            casevar_cols.push(cc);
        }
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;

        let (flags, _, _) = compute_cmsample_flags(
            ds, &cm, &qual_mask, &rhs_base_cols, &casevar_cols,
            w_spec.as_ref().map(|w| w.col), Some(dep_col), false, true,
        )?;
        let sample_mask_0: Vec<bool> = flags.iter().map(|&f| f == 0).collect();
        let (vce, is_fweight, sample_mask) = validate_cm_weights_and_vce(
            ds, w_spec.as_ref(), &sample_mask_0, case_col, None, vce_opt, VceMode::Oim,
        )?;
        let est_rows: Vec<usize> = (0..ds.rows.len()).filter(|&r| sample_mask[r]).collect();
        if est_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let (raw_names, raw_terms) = expand_rhs_design_with_cons(ds, &rhs_tokens, &est_rows, false)?;
        let groups = group_rows_by_case(ds, case_col, &sample_mask);

        // Test RHS variables for within-case variance and omit invariant terms
        let mut kept_names = Vec::new();
        let mut kept_terms = Vec::new();
        for (nm, term) in raw_names.into_iter().zip(raw_terms) {
            let varies = groups.iter().any(|(_, rows)| {
                let first = term.eval(&ds.rows[rows[0]]).unwrap_or(f64::NAN);
                rows.iter().skip(1).any(|&r| {
                    let v = term.eval(&ds.rows[r]).unwrap_or(f64::NAN);
                    (v - first).abs() > 1e-12
                })
            });
            if !varies && !notestrhs {
                if !quiet {
                    println!("note: {nm} omitted because of no within-case variance.");
                }
            } else {
                kept_names.push(nm);
                kept_terms.push(term);
            }
        }

        let is_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
        let ties = match ties_opt {
            Some(t) => t,
            None => if is_rob { "efron".to_string() } else { "exactm".to_string() },
        };

        // Build RoCase list sorted best-to-worst (default higher value = more preferred)
        let mut ro_cases = Vec::with_capacity(groups.len());
        let mut has_ties = false;
        let inc_val = incomplete.unwrap_or(0.0);
        for (ck, rows) in &groups {
            let mut x_mat = Vec::with_capacity(rows.len());
            let mut offsets = Vec::with_capacity(rows.len());
            let mut ranked: Vec<(usize, f64)> = Vec::new();
            let mut unranked = Vec::new();
            for (pos, &r) in rows.iter().enumerate() {
                let rv = ds.rows[r][dep_col].as_number().unwrap_or(f64::NAN);
                let mut xrow = Vec::with_capacity(kept_terms.len());
                for t in &kept_terms {
                    xrow.push(t.eval(&ds.rows[r]).unwrap_or(0.0));
                }
                x_mat.push(xrow);
                offsets.push(offset_col.and_then(|oc| ds.rows[r][oc].as_number()).unwrap_or(0.0));
                if incomplete.is_some() && (rv - inc_val).abs() < 1e-12 {
                    unranked.push(pos);
                } else {
                    ranked.push((pos, rv));
                }
            }
            if reverse {
                // Lower value = more preferred
                ranked.sort_by(|a, b| a.1.total_cmp(&b.1));
            } else {
                // Higher value = more preferred
                ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
            }
            let mut blocks: Vec<Vec<usize>> = Vec::new();
            for (pos, rv) in ranked {
                if let Some(last) = blocks.last_mut() {
                    let prev_r = rows[last[0]];
                    let prev_v = ds.rows[prev_r][dep_col].as_number().unwrap_or(f64::NAN);
                    if (rv - prev_v).abs() < 1e-12 {
                        last.push(pos);
                        has_ties = true;
                        continue;
                    }
                }
                blocks.push(vec![pos]);
            }
            let cluster_key = cluster_col.map(|cc| cell_to_key(&ds.rows[rows[0]][cc]));
            let weight = w_spec
                .as_ref()
                .and_then(|ws| ds.rows[rows[0]][ws.col].as_number())
                .unwrap_or(1.0);
            ro_cases.push(RoCase {
                case_key: ck.clone(),
                blocks,
                unranked,
                x: x_mat,
                offsets,
                weight,
                cluster_key,
            });
        }

        let mut log_cb = |iter: usize, ll: f64| {
            if !quiet && !nolog {
                println!("Iteration {iter}:  Log likelihood = {:>12.5}", ll);
            }
        };
        let (beta, vcov, ll, ll_0, ic, converged, n_clust) =
            fit_cmrologit(&ro_cases, kept_terms.len(), &ties, &vce, is_fweight, &mut log_cb)?;

        let p = beta.len();
        let (chi2, df_m, p_val) = if is_rob {
            let idx: Vec<usize> = (0..p).collect();
            compute_model_wald(&beta, &vcov, &idx)
        } else {
            let lr = 2.0 * (ll - ll_0);
            (lr, p, chi2_sf(lr, p as f64))
        };

        let n_obs = if is_fweight {
            ro_cases.iter().map(|c| (c.weight.round() as usize) * c.x.len()).sum()
        } else {
            est_rows.len()
        };
        let (n_cases_raw, alt_min, alt_avg_raw, alt_max) = cm_alt_stats(ds, case_col, &sample_mask);
        let n_cases = if is_fweight {
            ro_cases.iter().map(|c| c.weight.round() as usize).sum()
        } else {
            n_cases_raw
        };
        let alt_avg = if is_fweight && n_cases > 0 {
            n_obs as f64 / n_cases as f64
        } else {
            alt_avg_raw
        };
        let ties_display = if !has_ties {
            "No ties in data".to_string()
        } else {
            ties.clone()
        };
        let eqs = vec![depvar_name.clone(); p];
        let full_names = kept_names.clone();

        let state = ChoiceModelState {
            kind: ChoiceModelKind::CmRologit,
            depvar_name: depvar_name.clone(),
            depvar_col: dep_col,
            caseid_name: cm.caseid.clone(),
            caseid_col: case_col,
            altvar_name: cm.altvar.clone(),
            altvar_col: cm.altvar.as_deref().and_then(|a| ds.column_index(a).ok()),
            panelvar_name: cm.panelvar.clone(),
            timevar_name: cm.timevar.clone(),
            alts: Vec::new(),
            base_idx: 0,
            noconstant: true,
            offset_col,
            reverse,
            incomplete_code: incomplete,
            ties_method: ties_display,
            ind_tokens: rhs_tokens,
            ind_term_names: kept_names.clone(),
            ind_terms: kept_terms,
            case_tokens: Vec::new(),
            case_term_names: Vec::new(),
            case_terms: Vec::new(),
            param_eqs: eqs,
            param_names: kept_names.clone(),
            full_names: full_names.clone(),
            theta: beta.clone(),
            vcov: vcov.clone(),
            display_b: beta,
            display_vcov: vcov,
            sample_mask,
            n_obs,
            n_cases,
            n_panels: None,
            ll,
            ll_0: Some(ll_0),
            chi2,
            df_m,
            p_val,
            chi2_c: None,
            df_c: None,
            p_c: None,
            vce,
            n_clust,
            rank: p,
            wtype,
            wexp,
            ic,
            converged,
            alt_min,
            alt_avg,
            alt_max,
            mix: None,
            probit: None,
            nlogit: None,
        };

        self.store_choice_model_eclass(&state, "cmrologit");
        // For cmrologit, `e(b)` has bare column names (no eq prefix needed) matching `clogit` for `hausman`
        let (b_mat, v_mat) = build_cm_matrix_b_v(&vec![String::new(); p], &kept_names, &state.display_b, &state.display_vcov);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        if !quiet {
            self.print_cmrologit(&state, noheader, self.level);
        }
        Ok(())
    }

    fn print_cmrologit(&self, state: &ChoiceModelState, noheader: bool, level: f64) {
        let ds = self.dataset.as_ref().unwrap();
        let is_rob = matches!(state.vce, VceMode::Robust | VceMode::Cluster(_));
        if !noheader {
            println!("\n{:<46} Number of obs     = {:>10}", "Rank-ordered logit choice model", fmt_int_comma(state.n_obs));
            println!("{:<46} Number of cases   = {:>10}", format!("Case ID variable: {}", state.caseid_name), fmt_int_comma(state.n_cases));
            println!("{:<46} Alts per case: min = {:>10}", format!("Ties adjustment: {}", state.ties_method), state.alt_min);
            println!("{:<46}               avg = {:>10.1}", "", state.alt_avg);
            println!("{:<46}               max = {:>10}", "", state.alt_max);
            let test_lbl = if is_rob { format!("Wald chi2({})", state.df_m) } else { format!("LR chi2({})", state.df_m) };
            println!("{:<46} {:<17} = {:>10.2}", "", test_lbl, state.chi2);
            let ll_lbl = if is_rob { "Log pseudolikelihood" } else { "Log likelihood" };
            println!("{:<46} Prob > chi2       = {:>10.4}", format!("{ll_lbl} = {:>12}", cm_fmt_g(state.ll, 9)), state.p_val);
            if let (Some(nc), VceMode::Cluster(cv)) = (state.n_clust, &state.vce) {
                println!("{:>78}", format!("(Std. err. adjusted for {nc} clusters in {cv})"));
            }
        }
        print_cm_coef_table(
            ds,
            &state.depvar_name,
            &vec![String::new(); state.param_names.len()],
            &state.param_names,
            &state.display_b,
            &state.display_vcov,
            None,
            level,
            None,
            None,
        );
    }

    pub(super) fn exec_nlogitgen(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let s = rest.trim();
        let (lhs, rhs) = s
            .split_once('=')
            .ok_or_else(|| rc_err(198, "invalid nlogitgen syntax"))?;
        let newvar = lhs.trim().to_string();
        let lp = rhs
            .find('(')
            .ok_or_else(|| rc_err(198, "nlogitgen requires parenthesized branch definitions"))?;
        let rp = rhs
            .rfind(')')
            .ok_or_else(|| rc_err(198, "unmatched '(' in nlogitgen"))?;
        let altvar_name = rhs[..lp].trim().to_string();
        let spec_str = rhs[lp + 1..rp].trim();

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let alt_col = ds.column_index(&altvar_name)?;
        let n = ds.rows.len();
        let mut branch_map: HashMap<String, i32> = HashMap::new();
        let mut label_pairs: Vec<(i32, String)> = Vec::new();

        for (i, group_raw) in spec_str.split(',').enumerate() {
            let g = group_raw.trim();
            if g.is_empty() {
                continue;
            }
            let code = (i + 1) as i32;
            let (grp_label, members_raw) = if let Some((lbl, mem)) = g.split_once(':') {
                (lbl.trim().to_string(), mem.trim())
            } else {
                (format!("{newvar}{code}"), g)
            };
            label_pairs.push((code, grp_label));
            let mem_toks: Vec<&str> = if members_raw.contains('|') {
                members_raw.split('|').map(str::trim).filter(|s| !s.is_empty()).collect()
            } else {
                members_raw.split_whitespace().collect()
            };
            for tok in mem_toks {
                branch_map.insert(tok.trim_matches('"').to_string(), code);
            }
        }

        let mut vals = vec![Cell::Missing; n];
        for r in 0..n {
            let cell = &ds.rows[r][alt_col];
            if cell.is_missing() {
                continue;
            }
            let lbl = cell_display_label(ds, alt_col, cell);
            let raw_key = match cell {
                Cell::Number(v) if v.fract() == 0.0 => format!("{}", *v as i64),
                Cell::String(st) => st.clone(),
                _ => lbl.clone(),
            };
            if let Some(&code) = branch_map.get(&lbl).or_else(|| branch_map.get(&raw_key)) {
                vals[r] = Cell::Number(code as f64);
            }
        }

        let k_groups = label_pairs.len();
        let ds_mut = self.dataset.as_mut().unwrap();
        drop_var_if_exact(ds_mut, &newvar);
        ds_mut.add_variable(newvar.clone(), VariableType::Byte, vals)?;
        let vl_name = format!("lb_{newvar}");
        ds_mut.define_value_label(&vl_name, &label_pairs, false);
        ds_mut.set_value_label_name(&newvar, &vl_name)?;
        if !quiet {
            println!("New variable {newvar} is generated with {k_groups} groups");
        }
        Ok(())
    }

    pub(super) fn exec_nlogittree(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let mut choice_var: Option<String> = None;
        for opt in cm_opt_tokens(options) {
            if let Some(inner) = cm_opt_paren(&opt, &["choice"]) {
                choice_var = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let toks: Vec<&str> = main.split_whitespace().collect();
        if toks.len() < 2 {
            return Err(rc_err(198, "nlogittree requires altvar and level1 var"));
        }
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let alt_col = ds.column_index(toks[0])?;
        let branch_col = ds.column_index(toks[1])?;
        let c_col = choice_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
        let all_rows: Vec<usize> = (0..ds.rows.len()).collect();
        let branches = collect_alt_levels(ds, branch_col, &all_rows);
        let alts = collect_alt_levels(ds, alt_col, &all_rows);

        if !quiet {
            println!("\nTree structure specified for the nested logit model");
            let hdr_k = if c_col.is_some() { "       k" } else { "" };
            println!("{:<12} {:>6}   {:<15} {:>6}{hdr_k}", toks[1], "N", toks[0], "N");
            println!("{}", "-".repeat(if c_col.is_some() { 52 } else { 43 }));
            let mut tot_n = 0usize;
            let mut tot_k = 0usize;
            for b in &branches {
                let b_rows: Vec<usize> = all_rows
                    .iter()
                    .copied()
                    .filter(|&r| b.matches_cell(&ds.rows[r][branch_col]))
                    .collect();
                let mut first = true;
                for a in &alts {
                    let a_rows: Vec<usize> = b_rows
                        .iter()
                        .copied()
                        .filter(|&r| a.matches_cell(&ds.rows[r][alt_col]))
                        .collect();
                    if a_rows.is_empty() {
                        continue;
                    }
                    let cnt = a_rows.len();
                    tot_n += cnt;
                    let k_cnt = c_col.map(|cc| {
                        a_rows.iter().filter(|&&r| ds.rows[r][cc].as_number().map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false)).count()
                    }).unwrap_or(0);
                    tot_k += k_cnt;
                    let b_lbl = if first { b.label.as_str() } else { "" };
                    let b_n = if first { format!("{:>6}", b_rows.len()) } else { "      ".to_string() };
                    first = false;
                    if c_col.is_some() {
                        println!("{:<12} {b_n}   {:<15} {:>6} {:>7}", b_lbl, a.label, cnt, k_cnt);
                    } else {
                        println!("{:<12} {b_n}   {:<15} {:>6}", b_lbl, a.label, cnt);
                    }
                }
            }
            println!("{}", "-".repeat(if c_col.is_some() { 52 } else { 43 }));
            if c_col.is_some() {
                println!("{:<12} {:>6}   {:<15} {:>6} {:>7}", "Total", "", "", tot_n, tot_k);
            } else {
                println!("{:<12} {:>6}   {:<15} {:>6}", "Total", "", "", tot_n);
            }
        }
        Ok(())
    }

    pub(super) fn exec_nlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        // Replay mode when no `||` and empty main varlist
        if !rest.contains("||") {
            let (main_r, opts_r) = split_top_level_comma(rest);
            if main_r.trim().is_empty() {
                let mut disp_level = self.level;
                for opt in cm_opt_tokens(opts_r) {
                    let low = opt.to_ascii_lowercase();
                    if let Some(inner) = cm_opt_paren(&opt, &["level", "l"]) {
                        let lv = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                        if !(0.0 < lv && lv < 100.0) {
                            return Err(rc_err(198, format!("invalid level({inner})")));
                        }
                        disp_level = lv;
                    } else if matches!(low.as_str(), "notree" | "nolabel" | "nobranches" | "noheader" | "nohead" | "nocnsreport") {
                        // accepted display option on replay
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let Some(cm_state) = self.last_choice_model.clone() else {
                    return Err(rc_err(301, "last estimates not found"));
                };
                if cm_state.kind != ChoiceModelKind::Nlogit {
                    return Err(rc_err(301, "last estimates not found"));
                }
                if !quiet {
                    self.print_nlogit(&cm_state, disp_level);
                }
                return Ok(());
            }
        }
        // Parse `||` equation blocks
        let blocks: Vec<&str> = rest.split("||").map(str::trim).collect();
        if blocks.len() != 3 {
            return Err(rc_err(198, "nlogit requires two-level syntax: depvar [indep] || branch: [z] || alt: [w], case(id)"));
        }
        let (top_main, _) = split_top_level_comma(blocks[0]);
        let (top_no_w, weight_raw) = split_weight_clause(top_main)?;
        let (b_main, b_opts) = split_top_level_comma(blocks[1]);
        let (a_main, a_opts) = split_top_level_comma(blocks[2]);

        let (b_var_s, b_rhs_s) = b_main.split_once(':').ok_or_else(|| rc_err(198, "missing ':' in branch equation"))?;
        let (a_var_s, a_rhs_s) = a_main.split_once(':').ok_or_else(|| rc_err(198, "missing ':' in alternative equation"))?;

        let mut b_base_raw: Option<String> = None;
        let mut b_noconst = true;
        for opt in cm_opt_tokens(b_opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["base", "basealternative"]) {
                b_base_raw = Some(inner.trim().to_string());
            } else if low.starts_with("estc") && "estconst".starts_with(&low) {
                b_noconst = false;
            } else if low.starts_with("nocons") && "noconstant".starts_with(&low) {
                b_noconst = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let mut case_var: Option<String> = None;
        let mut a_base_raw: Option<String> = None;
        let mut a_noconst = false;
        let mut nonnormalized = false;
        let mut altwise = false;
        let mut cns_raw: Option<String> = None;
        let mut vce_opt: Option<VceMode> = None;
        let mut nolog = false;
        let mut disp_level = self.level;
        for opt in cm_opt_tokens(a_opts) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["case"]) {
                case_var = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["base", "basealternative"]) {
                a_base_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["constraints", "constraint", "cons", "c"]) {
                cns_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let kind = toks.next().unwrap_or("").to_ascii_lowercase();
                if kind == "oim" {
                    vce_opt = Some(VceMode::Oim);
                } else if kind == "robust" || kind == "rob" {
                    vce_opt = Some(VceMode::Robust);
                } else if kind == "cluster" || kind == "cl" || kind == "clust" {
                    let cv = toks.next().ok_or_else(|| rc_err(198, "vce(cluster) requires variable"))?;
                    vce_opt = Some(VceMode::Cluster(cv.to_string()));
                } else {
                    return Err(rc_err(198, format!("invalid vce({inner})")));
                }
            } else if let Some(inner) = cm_opt_paren(&opt, &["level", "l"]) {
                let lv = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                if !(0.0 < lv && lv < 100.0) {
                    return Err(rc_err(198, format!("invalid level({inner})")));
                }
                disp_level = lv;
            } else if low.starts_with("nocons") && "noconstant".starts_with(&low) {
                a_noconst = true;
            } else if low.starts_with("nonnorm") && "nonnormalized".starts_with(&low) {
                nonnormalized = true;
            } else if low == "nolog" {
                nolog = true;
            } else if low == "altwise" {
                altwise = true;
            } else if matches!(low.as_str(), "log" | "notree" | "nolabel" | "nobranches" | "nocnsreport" | "noheader" | "nohead") {
                // accepted option
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let case_name = case_var.ok_or_else(|| rc_err(198, "option case() required for nlogit"))?;
        let case_col = ds.column_index(&case_name)?;
        let branch_name = b_var_s.trim().to_string();
        let branch_col = ds.column_index(&branch_name)?;
        let alt_name = a_var_s.trim().to_string();
        let alt_col = ds.column_index(&alt_name)?;

        let (top_vl, qualifiers) = split_qualifiers(&top_no_w)?;
        let top_toks = cm_expand_fv_tokens(ds, &top_vl)?;
        if top_toks.is_empty() {
            return Err(rc_err(102, "depvar required"));
        }
        let depvar_name = top_toks[0].clone();
        let dep_col = ds.column_index(&depvar_name)?;
        let ind_tokens = top_toks[1..].to_vec();
        let b_tokens = cm_expand_fv_tokens(ds, b_rhs_s)?;
        let a_tokens = cm_expand_fv_tokens(ds, a_rhs_s)?;

        let w_spec = parse_cm_weight(ds, weight_raw.as_ref())?;
        let (wtype, wexp) = cm_weight_meta(weight_raw.as_ref());
        let vce_pre = vce_opt.clone().unwrap_or(VceMode::Oim);
        let cluster_col = match &vce_pre {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };

        let ind_base_cols = cm_factor_base_cols(ds, &ind_tokens)?;
        let b_base_cols = cm_factor_base_cols(ds, &b_tokens)?;
        let a_base_cols = cm_factor_base_cols(ds, &a_tokens)?;
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;

        // Casewise (default) or alternativewise missing-value & valid-choice filtering for `nlogit`
        let row_has_miss = |r: usize| -> bool {
            ds.rows[r][case_col].is_missing()
                || ds.rows[r][branch_col].is_missing()
                || ds.rows[r][alt_col].is_missing()
                || ds.rows[r][dep_col].is_missing()
                || cluster_col.is_some_and(|cc| ds.rows[r][cc].is_missing())
                || w_spec.as_ref().is_some_and(|ws| ds.rows[r][ws.col].is_missing())
                || ind_base_cols.iter().any(|&c| ds.rows[r][c].is_missing())
                || b_base_cols.iter().any(|&c| ds.rows[r][c].is_missing())
                || a_base_cols.iter().any(|&c| ds.rows[r][c].is_missing())
        };
        let mut pre_mask = vec![false; ds.rows.len()];
        let pre_groups = group_rows_by_case(ds, case_col, &qual_mask);
        for (_, rows) in &pre_groups {
            let active: Vec<usize> = if altwise {
                rows.iter().copied().filter(|&r| !row_has_miss(r)).collect()
            } else if rows.iter().any(|&r| row_has_miss(r)) {
                continue;
            } else {
                rows.clone()
            };
            if active.len() < 2 {
                continue;
            }
            let mut ok = true;
            let mut n_ones = 0usize;
            let mut seen_alt = BTreeSet::new();
            let first_w_key = w_spec.as_ref().map(|ws| cell_to_key(&ds.rows[active[0]][ws.col]));
            for &r in &active {
                if let Some(ref ws) = w_spec {
                    if Some(cell_to_key(&ds.rows[r][ws.col])) != first_w_key {
                        ok = false;
                        break;
                    }
                }
                if !seen_alt.insert(cell_to_key(&ds.rows[r][alt_col])) {
                    ok = false;
                    break;
                }
                match ds.rows[r][dep_col].as_number() {
                    Some(v) if (v - 1.0).abs() < 1e-12 => n_ones += 1,
                    Some(v) if v.abs() < 1e-12 => {}
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok && n_ones == 1 {
                for &r in &active {
                    pre_mask[r] = true;
                }
            }
        }
        let (vce, is_fweight, sample_mask) = validate_cm_weights_and_vce(
            ds, w_spec.as_ref(), &pre_mask, case_col, None, vce_opt, VceMode::Oim,
        )?;
        let est_rows: Vec<usize> = (0..ds.rows.len()).filter(|&r| sample_mask[r]).collect();
        if est_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let branches = collect_alt_levels(ds, branch_col, &est_rows);
        let alts = collect_alt_levels(ds, alt_col, &est_rows);
        let n_branches = branches.len();
        let n_alts = alts.len();

        let b_base_idx = if let Some(ref bb) = b_base_raw {
            parse_alt_value_to_idx(&branches, bb)?
        } else {
            0
        };
        let a_base_idx = if let Some(ref ab) = a_base_raw {
            parse_alt_value_to_idx(&alts, ab)?
        } else {
            0
        };

        let (ind_names, ind_terms) = expand_rhs_design_with_cons(ds, &ind_tokens, &est_rows, false)?;
        let (b_names, b_terms) = expand_rhs_design_with_cons(ds, &b_tokens, &est_rows, false)?;
        let (a_names, a_terms) = expand_rhs_design_with_cons(ds, &a_tokens, &est_rows, false)?;

        let groups = group_rows_by_case(ds, case_col, &sample_mask);
        let mut nlogit_cases = Vec::with_capacity(groups.len());
        for (ck, rows) in groups {
            let mut alt_indices = Vec::with_capacity(rows.len());
            let mut branch_indices = Vec::with_capacity(rows.len());
            let mut chosen_pos = None;
            let mut x_ind = Vec::with_capacity(rows.len());
            let mut w_alt = Vec::with_capacity(rows.len());
            let mut z_branch = vec![vec![0.0; b_terms.len()]; n_branches];
            let mut case_ok = true;
            for (pos, &r) in rows.iter().enumerate() {
                let Some(aidx) = alts.iter().position(|a| a.matches_cell(&ds.rows[r][alt_col])) else {
                    case_ok = false;
                    break;
                };
                let Some(bidx) = branches.iter().position(|b| b.matches_cell(&ds.rows[r][branch_col])) else {
                    case_ok = false;
                    break;
                };
                alt_indices.push(aidx);
                branch_indices.push(bidx);
                if ds.rows[r][dep_col].as_number().map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false) {
                    chosen_pos = Some(pos);
                }
                let mut xi = Vec::with_capacity(ind_terms.len());
                for t in &ind_terms {
                    match t.eval(&ds.rows[r]) {
                        Some(v) => xi.push(v),
                        None => { case_ok = false; break; }
                    }
                }
                if !case_ok { break; }
                x_ind.push(xi);
                let mut wa = Vec::with_capacity(a_terms.len());
                for t in &a_terms {
                    match t.eval(&ds.rows[r]) {
                        Some(v) => wa.push(v),
                        None => { case_ok = false; break; }
                    }
                }
                if !case_ok { break; }
                w_alt.push(wa);
                for (j, bt) in b_terms.iter().enumerate() {
                    match bt.eval(&ds.rows[r]) {
                        Some(v) => z_branch[bidx][j] = v,
                        None => { case_ok = false; break; }
                    }
                }
                if !case_ok { break; }
            }
            if !case_ok {
                continue;
            }
            if let Some(cp) = chosen_pos {
                let cluster_key = cluster_col.map(|cc| cell_to_key(&ds.rows[rows[0]][cc]));
                let weight = w_spec
                    .as_ref()
                    .and_then(|ws| ds.rows[rows[0]][ws.col].as_number())
                    .unwrap_or(1.0);
                nlogit_cases.push(NlogitCase {
                    case_key: ck,
                    rows,
                    alt_indices,
                    branch_indices,
                    chosen_pos: cp,
                    x_ind,
                    z_branch,
                    w_alt,
                    weight,
                    cluster_key,
                });
            }
        }
        if nlogit_cases.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        // Build parameter names matching Stata `nlogit`
        let mut eqs = Vec::new();
        let mut names = Vec::new();
        let mut full_names = Vec::new();
        for nm in &ind_names {
            eqs.push(alt_name.clone());
            names.push(nm.clone());
            full_names.push(format!("{alt_name}:{nm}"));
        }
        let branch_param_start = eqs.len();
        for (t, br) in branches.iter().enumerate() {
            if t == b_base_idx { continue; }
            if b_terms.is_empty() && b_noconst { continue; }
            for nm in &b_names {
                eqs.push(br.eq_name.clone());
                names.push(nm.clone());
                full_names.push(format!("{}:{nm}", br.eq_name));
            }
            if !b_noconst {
                eqs.push(br.eq_name.clone());
                names.push("_cons".to_string());
                full_names.push(format!("{}:_cons", br.eq_name));
            }
        }
        for (a, al) in alts.iter().enumerate() {
            if a == a_base_idx { continue; }
            if a_terms.is_empty() && a_noconst { continue; }
            for nm in &a_names {
                eqs.push(al.eq_name.clone());
                names.push(nm.clone());
                full_names.push(format!("{}:{nm}", al.eq_name));
            }
            if !a_noconst {
                eqs.push(al.eq_name.clone());
                names.push("_cons".to_string());
                full_names.push(format!("{}:_cons", al.eq_name));
            }
        }
        let tau_start = eqs.len();
        for br in &branches {
            eqs.push(format!("{}_tau", br.eq_name));
            names.push("_cons".to_string());
            full_names.push(format!("/{}_tau", br.eq_name));
        }

        let (c_rows, r_vals) = parse_cm_constraints(&self.constraints, cns_raw.as_deref(), &full_names)?;
        let free_rank = ConstraintBasis::from_constraints(full_names.len(), &c_rows, &r_vals)?.d;
        let mut log_cb = |iter: usize, ll: f64| {
            if !quiet && !nolog {
                println!("Iteration {iter}:  Log likelihood = {:>12.5}", ll);
            }
        };
        let (theta, vcov, ll, ll_c, ic, converged, n_clust) = fit_nlogit(
            &nlogit_cases,
            ind_terms.len(),
            n_branches,
            b_terms.len(),
            b_base_idx,
            b_noconst,
            n_alts,
            a_terms.len(),
            a_base_idx,
            a_noconst,
            nonnormalized,
            &c_rows,
            &r_vals,
            &vce,
            is_fweight,
            &mut log_cb,
        )?;

        let test_idx: Vec<usize> = (0..tau_start).filter(|&i| names[i] != "_cons").collect();
        let (chi2, df_m, p_val) = compute_model_wald(&theta, &vcov, &test_idx);
        let chi2_c = 2.0 * (ll - ll_c);
        let df_c = n_branches;
        let p_c = chi2_sf(chi2_c.max(0.0), df_c as f64);
        let n_obs: usize = if is_fweight {
            nlogit_cases.iter().map(|c| (c.weight.round() as usize) * c.rows.len()).sum()
        } else {
            nlogit_cases.iter().map(|c| c.rows.len()).sum()
        };
        let (n_cases_raw, alt_min, alt_avg_raw, alt_max) = cm_alt_stats(ds, case_col, &sample_mask);
        let n_cases = if is_fweight {
            nlogit_cases.iter().map(|c| c.weight.round() as usize).sum()
        } else {
            n_cases_raw
        };
        let alt_avg = if is_fweight && n_cases > 0 {
            n_obs as f64 / n_cases as f64
        } else {
            alt_avg_raw
        };

        let _ = b_tokens;
        let nstate = NlogitState {
            level1: NlogitLevelSpec {
                var_name: branch_name,
                var_col: branch_col,
                levels: branches.clone(),
                byalt_term_names: b_names,
                byalt_terms: b_terms,
                base_idx: b_base_idx,
                noconstant: b_noconst,
            },
            level2_var_name: alt_name.clone(),
            level2_var_col: alt_col,
            level2_levels: alts.clone(),
            alt_byalt_term_names: a_names,
            alt_byalt_terms: a_terms,
            alt_base_idx: a_base_idx,
            alt_noconstant: a_noconst,
            nonnormalized,
            tau_start,
            branch_param_start,
        };

        let state = ChoiceModelState {
            kind: ChoiceModelKind::Nlogit,
            depvar_name: depvar_name.clone(),
            depvar_col: dep_col,
            caseid_name: case_name,
            caseid_col: case_col,
            altvar_name: Some(alt_name),
            altvar_col: Some(alt_col),
            panelvar_name: None,
            timevar_name: None,
            alts,
            base_idx: a_base_idx,
            noconstant: a_noconst,
            offset_col: None,
            reverse: false,
            incomplete_code: None,
            ties_method: String::new(),
            ind_tokens,
            ind_term_names: ind_names,
            ind_terms,
            case_tokens: Vec::new(),
            case_term_names: Vec::new(),
            case_terms: Vec::new(),
            param_eqs: eqs,
            param_names: names,
            full_names,
            theta: theta.clone(),
            vcov: vcov.clone(),
            display_b: theta,
            display_vcov: vcov,
            sample_mask,
            n_obs,
            n_cases,
            n_panels: None,
            ll,
            ll_0: None,
            chi2,
            df_m,
            p_val,
            chi2_c: Some(chi2_c),
            df_c: Some(df_c),
            p_c: Some(p_c),
            vce,
            n_clust,
            rank: free_rank,
            wtype,
            wexp,
            ic,
            converged,
            alt_min,
            alt_avg,
            alt_max,
            mix: None,
            probit: None,
            nlogit: Some(nstate),
        };
        self.store_choice_model_eclass(&state, "nlogit");
        if !quiet {
            self.print_nlogit(&state, disp_level);
        }
        Ok(())
    }

    fn print_nlogit(&self, state: &ChoiceModelState, level: f64) {
        let ds = self.dataset.as_ref().unwrap();
        let ns = state.nlogit.as_ref().unwrap();
        let title = if ns.nonnormalized {
            "Nonnormalized nested logit regression"
        } else {
            "RUM-consistent nested logit regression"
        };
        println!("\n{:<46} Number of obs     = {:>10}", title, fmt_int_comma(state.n_obs));
        println!("{:<46} Number of cases   = {:>10}", format!("Case variable: {}", state.caseid_name), fmt_int_comma(state.n_cases));
        println!("{:<46} Alts per case: min = {:>10}", format!("Alternative variable: {}", ns.level2_var_name), state.alt_min);
        println!("{:<46}               avg = {:>10.1}", "", state.alt_avg);
        println!("{:<46}               max = {:>10}", "", state.alt_max);
        let w_hdr = format!("Wald chi2({})", state.df_m);
        println!("{:<46} {:<17} = {:>10.2}", "", w_hdr, state.chi2);
        println!("{:<46} Prob > chi2       = {:>10.4}", format!("Log likelihood = {:>12.5}", state.ll), state.p_val);

        let alpha = 1.0 - level / 100.0;
        let crit = normal_inv_cdf(1.0 - alpha / 2.0);
        let ci_hdr = format!("[{}% conf. interval]", coef_table::fmt_level(level));
        println!("{}", "-".repeat(78));
        println!(
            "{:>15} | {:>11} {:>10} {:>7} {:>8}     {ci_hdr}",
            state.depvar_name, "Coefficient", "Std. err.", "z", "P>|z|"
        );
        println!("{}+{}", "-".repeat(16), "-".repeat(61));
        // Alternative-level eq
        if !state.ind_terms.is_empty() {
            println!("{:<15} |", ns.level2_var_name);
            for i in 0..state.ind_terms.len() {
                let b = state.display_b[i];
                let se = state.display_vcov[i][i].max(0.0).sqrt();
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                println!(
                    "{:>15} | {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    cm_term_display_label(ds, &state.param_names[i]),
                    cm_fmt_g(b, 9), cm_fmt_g(se, 9), z, pv,
                    cm_fmt_g(b - crit * se, 9), cm_fmt_g(b + crit * se, 9)
                );
            }
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
        }
        // Branch equations
        let mut idx = ns.branch_param_start;
        if !ns.level1.byalt_terms.is_empty() || !ns.level1.noconstant {
            println!("{} equations", ns.level1.var_name);
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
            let mut printed_b = false;
            for (t, br) in ns.level1.levels.iter().enumerate() {
                if t == ns.level1.base_idx {
                    if !printed_b {
                        println!("{}", br.eq_name);
                        for nm in &ns.level1.byalt_term_names {
                            println!("{:>15} | {:>11}    (base)", cm_term_display_label(ds, nm), 0);
                        }
                        if !ns.level1.noconstant {
                            println!("{:>15} | {:>11}    (base)", "_cons", 0);
                        }
                        println!("{}+{}", "-".repeat(16), "-".repeat(61));
                        printed_b = true;
                    }
                    continue;
                }
                println!("{:<15} |", br.eq_name);
                let count = ns.level1.byalt_terms.len() + if ns.level1.noconstant { 0 } else { 1 };
                for _ in 0..count {
                    let b = state.display_b[idx];
                    let se = state.display_vcov[idx][idx].max(0.0).sqrt();
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    println!(
                        "{:>15} | {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        cm_term_display_label(ds, &state.param_names[idx]),
                        cm_fmt_g(b, 9), cm_fmt_g(se, 9), z, pv,
                        cm_fmt_g(b - crit * se, 9), cm_fmt_g(b + crit * se, 9)
                    );
                    idx += 1;
                }
                println!("{}+{}", "-".repeat(16), "-".repeat(61));
            }
        }
        // Bottom-level alternative equations
        if !ns.alt_byalt_terms.is_empty() || !ns.alt_noconstant {
            println!("{} equations", ns.level2_var_name);
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
            for (a, al) in ns.level2_levels.iter().enumerate() {
                if a == ns.alt_base_idx {
                    println!("{}", al.eq_name);
                    for nm in &ns.alt_byalt_term_names {
                        println!("{:>15} | {:>11}    (base)", cm_term_display_label(ds, nm), 0);
                    }
                    if !ns.alt_noconstant {
                        println!("{:>15} | {:>11}    (base)", "_cons", 0);
                    }
                    println!("{}+{}", "-".repeat(16), "-".repeat(61));
                    continue;
                }
                println!("{:<15} |", al.eq_name);
                let count = ns.alt_byalt_terms.len() + if ns.alt_noconstant { 0 } else { 1 };
                for _ in 0..count {
                    let b = state.display_b[idx];
                    let se = state.display_vcov[idx][idx].max(0.0).sqrt();
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    println!(
                        "{:>15} | {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        cm_term_display_label(ds, &state.param_names[idx]),
                        cm_fmt_g(b, 9), cm_fmt_g(se, 9), z, pv,
                        cm_fmt_g(b - crit * se, 9), cm_fmt_g(b + crit * se, 9)
                    );
                    idx += 1;
                }
                println!("{}+{}", "-".repeat(16), "-".repeat(61));
            }
        }
        // Dissimilarity parameters
        println!("dissimilarity parameters");
        println!("{}+{}", "-".repeat(16), "-".repeat(61));
        for (t, br) in ns.level1.levels.iter().enumerate() {
            let pos = ns.tau_start + t;
            let b = state.display_b[pos];
            let se = state.display_vcov[pos][pos].max(0.0).sqrt();
            println!(
                "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                format!("{}_tau", br.eq_name),
                cm_fmt_g(b, 9), cm_fmt_g(se, 9), "", "",
                cm_fmt_g(b - crit * se, 9), cm_fmt_g(b + crit * se, 9)
            );
        }
        println!("{}", "-".repeat(78));
        if let (Some(cc), Some(dc), Some(pc)) = (state.chi2_c, state.df_c, state.p_c) {
            println!("LR test for IIA (tau=1): chi2({dc}) = {cc:.2}  Prob > chi2 = {pc:.4}");
        }
    }

    // -----------------------------------------------------------------------
    // Phase 5: cmmixlogit & cmxtmixlogit
    // -----------------------------------------------------------------------

    pub(super) fn exec_cmmixlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_mixlogit_impl(rest, quiet, false)
    }

    pub(super) fn exec_cmxtmixlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_mixlogit_impl(rest, quiet, true)
    }

    #[allow(clippy::too_many_lines)]
    fn exec_mixlogit_impl(&mut self, rest: &str, quiet: bool, is_panel_cmd: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut casevars_raw: Option<String> = None;
        let mut basealt_raw: Option<String> = None;
        let mut noconstant = false;
        let mut altwise = false;
        let mut offset_var: Option<String> = None;
        let mut cns_raw: Option<String> = None;
        let mut vce_opt: Option<VceMode> = None;
        let mut show_or = false;
        let mut noheader = false;
        let mut nolog = false;
        let mut rand_specs_raw: Vec<(String, MixDist)> = Vec::new();
        let mut int_method = IntMethod::Hammersley;
        let mut anti_mode = AntitheticMode::None;
        let mut int_points_opt: Option<usize> = None;
        let mut int_burn_opt: Option<usize> = None;
        let mut int_seed: u64 = 123456789;
        let mut corr_metric = MixCorrMetric::Correlation;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["random", "rand", "ran"]) {
                let (rvars, ropts) = split_top_level_comma(inner);
                let mut dist = MixDist::Normal;
                for ro in cm_opt_tokens(ropts) {
                    let rl = ro.to_ascii_lowercase();
                    dist = match rl.as_str() {
                        "normal" | "norm" | "n" => MixDist::Normal,
                        "lnormal" | "lognormal" | "lnorm" | "ln" => MixDist::Lognormal,
                        "tnormal" | "tnorm" => MixDist::Tnormal,
                        "uniform" | "unif" => MixDist::Uniform,
                        "triangular" | "triangle" | "tri" => MixDist::Triangular,
                        "correlated" | "corr" | "cor" => MixDist::Correlated,
                        _ => return Err(rc_err(198, format!("unknown random() distribution '{ro}'"))),
                    };
                }
                rand_specs_raw.push((rvars.trim().to_string(), dist));
            } else if let Some(inner) = cm_opt_paren(&opt, &["casevars", "casevar", "casev", "case"]) {
                casevars_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["basealternative", "basealt", "base"]) {
                basealt_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["offset", "off"]) {
                offset_var = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["constraints", "constraint", "cons", "c"]) {
                cns_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["intmethod", "intmeth", "intm"]) {
                let (ms, mo) = split_top_level_comma(inner);
                int_method = match ms.trim().to_ascii_lowercase().as_str() {
                    "hammersley" | "ham" | "hamm" => IntMethod::Hammersley,
                    "halton" | "hal" | "halt" => IntMethod::Halton,
                    "random" | "rand" => IntMethod::Random,
                    other => return Err(rc_err(198, format!("unknown intmethod({other})"))),
                };
                for ao in cm_opt_tokens(mo) {
                    let al = ao.to_ascii_lowercase();
                    if al.starts_with("mant") {
                        anti_mode = AntitheticMode::Multi;
                    } else if al.starts_with("ant") {
                        anti_mode = AntitheticMode::Uni;
                    }
                }
            } else if let Some(inner) = cm_opt_paren(&opt, &["intpoints", "intpts", "intp"]) {
                int_points_opt = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({inner})")))?);
            } else if let Some(inner) = cm_opt_paren(&opt, &["intburn", "intb"]) {
                int_burn_opt = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intburn({inner})")))?);
            } else if let Some(inner) = cm_opt_paren(&opt, &["intseed", "ints"]) {
                int_seed = inner.trim().parse::<u64>().map_err(|_| rc_err(198, format!("invalid intseed({inner})")))?;
            } else if let Some(inner) = cm_opt_paren(&opt, &["corrmetric", "corrm"]) {
                corr_metric = match inner.trim().to_ascii_lowercase().as_str() {
                    "correlation" | "correlat" | "corr" | "cor" => MixCorrMetric::Correlation,
                    "covariance" | "covar" | "cov" => MixCorrMetric::Covariance,
                    "cholesky" | "cholesk" | "chol" | "cho" => MixCorrMetric::Cholesky,
                    other => return Err(rc_err(198, format!("invalid corrmetric({other})"))),
                };
            } else if let Some(inner) = cm_opt_paren(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let kind = toks.next().unwrap_or("").to_ascii_lowercase();
                if kind == "oim" {
                    vce_opt = Some(VceMode::Oim);
                } else if kind == "robust" || kind == "rob" || kind == "r" {
                    vce_opt = Some(VceMode::Robust);
                } else if kind == "cluster" || kind == "cl" || kind == "clust" {
                    let cv = toks.next().ok_or_else(|| rc_err(198, "vce(cluster) requires variable"))?;
                    vce_opt = Some(VceMode::Cluster(cv.to_string()));
                } else {
                    return Err(rc_err(198, format!("invalid vce({inner})")));
                }
            } else if matches!(low.as_str(), "noconstant" | "nocons" | "noconst" | "noco") {
                noconstant = true;
            } else if low == "altwise" {
                altwise = true;
            } else if low == "or" {
                show_or = true;
            } else if low == "noheader" || low == "nohead" {
                noheader = true;
            } else if low == "nolog" {
                nolog = true;
            } else if cm_opt_paren(&opt, &["level", "l"]).is_some() {
                // handled outside
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let cmd_name = if is_panel_cmd { "cmxtmixlogit" } else { "cmmixlogit" };
        let expected_kind = if is_panel_cmd {
            ChoiceModelKind::CmXtMixlogit
        } else {
            ChoiceModelKind::CmMixlogit
        };
        if varlist_s.trim().is_empty()
            && qualifiers.condition.is_none()
            && qualifiers.in_range.is_none()
            && weight_raw.is_none()
        {
            let Some(cm_state) = self.last_choice_model.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            if cm_state.kind != expected_kind {
                return Err(rc_err(301, "last estimates not found"));
            }
            if !quiet {
                self.print_mixlogit(&cm_state, show_or, noheader, self.level);
            }
            return Ok(());
        }

        if rand_specs_raw.is_empty() {
            return Err(rc_err(198, "option random() required"));
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        if is_panel_cmd && !cm.is_panel() {
            return Err(rc_err(459, "data not cmset as panel data"));
        }
        let alt_name = cm.altvar.clone().ok_or_else(|| rc_err(459, "alternatives variable not set"))?;
        let alt_col = ds.column_index(&alt_name)?;
        let case_col = ds.column_index(&cm.caseid)?;

        let all_toks = cm_expand_fv_tokens(ds, &varlist_s)?;
        if all_toks.is_empty() {
            return Err(rc_err(102, "depvar required"));
        }
        let depvar_name = all_toks[0].clone();
        let dep_col = ds.column_index(&depvar_name)?;
        let ind_tokens = all_toks[1..].to_vec();
        let case_tokens = match &casevars_raw {
            Some(raw) => cm_expand_fv_tokens(ds, raw)?,
            None => Vec::new(),
        };

        let mut all_rand_tokens = Vec::new();
        let mut parsed_rand_groups_toks: Vec<(Vec<String>, MixDist)> = Vec::new();
        for (rv, dist) in &rand_specs_raw {
            let toks = cm_expand_fv_tokens(ds, rv)?;
            all_rand_tokens.extend(toks.clone());
            parsed_rand_groups_toks.push((toks, *dist));
        }

        let ind_base_cols = cm_factor_base_cols(ds, &ind_tokens)?;
        let rand_base_cols = cm_factor_base_cols(ds, &all_rand_tokens)?;
        let mut alt_var_cols = ind_base_cols;
        for c in rand_base_cols {
            if !alt_var_cols.contains(&c) {
                alt_var_cols.push(c);
            }
        }
        let mut case_base_cols = cm_factor_base_cols(ds, &case_tokens)?;
        let offset_col = offset_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
        if let Some(oc) = offset_col {
            if !alt_var_cols.contains(&oc) {
                alt_var_cols.push(oc);
            }
        }
        let w_spec = parse_cm_weight(ds, weight_raw.as_ref())?;
        let (wtype, wexp) = cm_weight_meta(weight_raw.as_ref());
        let default_vce = VceMode::Oim;
        let vce_pre = vce_opt.clone().unwrap_or_else(|| default_vce.clone());
        let cluster_col = match &vce_pre {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        if let Some(cc) = cluster_col {
            if !case_base_cols.contains(&cc) {
                case_base_cols.push(cc);
            }
        }
        let panel_col = cm.panelvar.as_deref().map(|pv| ds.column_index(pv)).transpose()?;

        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let (flags, _, _) = compute_cmsample_flags(
            ds, &cm, &qual_mask, &alt_var_cols, &case_base_cols,
            w_spec.as_ref().map(|w| w.col), Some(dep_col), altwise, false,
        )?;
        let sample_mask_0: Vec<bool> = flags.iter().map(|&f| f == 0).collect();
        let (vce, is_fweight, sample_mask) = validate_cm_weights_and_vce(
            ds, w_spec.as_ref(), &sample_mask_0, case_col,
            if is_panel_cmd { panel_col } else { None },
            vce_opt, default_vce,
        )?;
        let est_rows: Vec<usize> = (0..ds.rows.len()).filter(|&r| sample_mask[r]).collect();
        if est_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let alts = collect_alt_levels(ds, alt_col, &est_rows);
        if alts.len() < 2 {
            return Err(rc_err(459, "fewer than 2 alternatives"));
        }
        let base_idx = if let Some(ref b) = basealt_raw {
            parse_alt_value_to_idx(&alts, b)?
        } else {
            let mut best_i = 0usize;
            let mut best_w = -1.0_f64;
            for (i, a) in alts.iter().enumerate() {
                let wt: f64 = est_rows
                    .iter()
                    .filter(|&&r| {
                        a.matches_cell(&ds.rows[r][alt_col])
                            && ds.rows[r][dep_col].as_number().map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false)
                    })
                    .map(|&r| {
                        w_spec
                            .as_ref()
                            .and_then(|ws| ds.rows[r][ws.col].as_number())
                            .unwrap_or(1.0)
                    })
                    .sum();
                if wt > best_w + 1e-12 {
                    best_w = wt;
                    best_i = i;
                }
            }
            best_i
        };

        let (ind_term_names, ind_terms) = expand_rhs_design_with_cons(ds, &ind_tokens, &est_rows, false)?;
        let (case_term_names, case_terms) = expand_rhs_design_with_cons(ds, &case_tokens, &est_rows, false)?;

        // Expand random terms; special-case `i.<altvar>` to omit `base_idx` (Stata random intercepts)
        let mut rand_term_names: Vec<String> = Vec::new();
        let mut rand_terms: Vec<DesignTerm> = Vec::new();
        let mut groups: Vec<MixGroupSpec> = Vec::new();
        for (gtoks, dist) in parsed_rand_groups_toks {
            let mut term_indices = Vec::new();
            for tok in gtoks {
                let is_i_alt = tok
                    .strip_prefix("i.")
                    .or_else(|| tok.strip_prefix("I."))
                    .map(|v| v.eq_ignore_ascii_case(&alt_name))
                    .unwrap_or(false);
                if is_i_alt {
                    for (j, alt) in alts.iter().enumerate() {
                        if j == base_idx {
                            continue;
                        }
                        if let Some(nv) = alt.numeric_val {
                            let idx = rand_terms.len();
                            let iv = if nv.fract() == 0.0 {
                                format!("{}", nv.round() as i64)
                            } else {
                                cm_fmt_g(nv, 6)
                            };
                            rand_term_names.push(format!("{iv}.{alt_name}"));
                            rand_terms.push(DesignTerm::Indicator { col: alt_col, level: nv });
                            term_indices.push(idx);
                        }
                    }
                } else {
                    let (tns, ts) = expand_rhs_design_with_cons(ds, &[tok], &est_rows, false)?;
                    for (tn, t) in tns.into_iter().zip(ts) {
                        let idx = rand_terms.len();
                        rand_term_names.push(tn);
                        rand_terms.push(t);
                        term_indices.push(idx);
                    }
                }
            }
            if !term_indices.is_empty() {
                groups.push(MixGroupSpec { dist, term_indices });
            }
        }

        let cases = build_choice_cases(
            ds, &cm, &sample_mask, dep_col, &alts, &ind_terms, &rand_terms, &case_terms,
            offset_col, cluster_col, w_spec.as_ref().map(|w| w.col), true,
        )?;

        // Group cases into panels (panel mode: by panelvar; cross-sectional: 1 case per panel)
        let panels: Vec<MixPanel> = if is_panel_cmd {
            let mut by_p: BTreeMap<String, Vec<ChoiceCase>> = BTreeMap::new();
            for c in &cases {
                let pk = c.panel_key.clone().unwrap_or_else(|| c.case_key.clone());
                by_p.entry(pk).or_default().push(c.clone());
            }
            by_p.into_iter()
                .map(|(pk, cs)| {
                    let ck = cs.first().and_then(|c| c.cluster_key.clone());
                    MixPanel { panel_key: pk, cases: cs, cluster_key: ck }
                })
                .collect()
        } else {
            cases
                .iter()
                .map(|c| MixPanel {
                    panel_key: c.case_key.clone(),
                    cases: vec![c.clone()],
                    cluster_key: c.cluster_key.clone(),
                })
                .collect()
        };

        let k_ind = ind_terms.len();
        let k_rand = rand_terms.len();
        let k_case = case_terms.len();
        let n_alts = alts.len();
        let n_eq = n_alts.saturating_sub(1);
        let stride = k_case + if noconstant { 0 } else { 1 };
        let cov_start = k_ind + k_rand + n_eq * stride;
        let v_cov = count_mix_cov_params(&groups);
        let n_units: usize = if is_fweight {
            panels
                .iter()
                .map(|pn| pn.cases.first().map(|c| c.weight.round() as usize).unwrap_or(1))
                .sum()
        } else {
            panels.len()
        };
        let int_points = int_points_opt.unwrap_or_else(|| {
            default_mixlogit_intpoints(n_units, k_rand, v_cov, int_method, anti_mode)
        });
        let int_burn = int_burn_opt.unwrap_or_else(|| default_mixlogit_burn(k_rand, int_method));
        let draws = generate_draws(k_rand, int_points, int_method, int_burn, int_seed, anti_mode);

        // Pre-fit fixed conditional logit (ind + rand as fixed alt-specific vars) for ll_c & init
        let fixed_cases: Vec<ChoiceCase> = cases
            .iter()
            .map(|c| {
                let mut fc = c.clone();
                let mut merged = Vec::with_capacity(c.x_ind.len());
                for (xi, xr) in c.x_ind.iter().zip(c.x_rand.iter()) {
                    let mut row = xi.clone();
                    row.extend_from_slice(xr);
                    merged.push(row);
                }
                fc.x_ind = merged;
                fc.x_rand = Vec::new();
                fc
            })
            .collect();
        let mut noop = |_i: usize, _l: f64| {};
        let (fixed_b, _, ll_c, _, _, _) = fit_cmclogit(
            &fixed_cases, k_ind + k_rand, k_case, n_alts, base_idx, noconstant,
            &VceMode::Oim, is_fweight, &[], &[], &mut noop,
        )?;

        // Initial parameter vector in optimization scale
        let p_total = cov_start + v_cov;
        let mut theta_init = vec![0.0; p_total];
        theta_init[..k_ind].copy_from_slice(&fixed_b[..k_ind]);
        theta_init[k_ind..(k_rand + k_ind)].copy_from_slice(&fixed_b[k_ind..(k_rand + k_ind)]);
        for j in 0..(n_eq * stride) {
            theta_init[k_ind + k_rand + j] = fixed_b[k_ind + k_rand + j];
        }
        let mut c_off = cov_start;
        for g in &groups {
            match g.dist {
                MixDist::Lognormal => {
                    for &j in &g.term_indices {
                        let bf = fixed_b[k_ind + j].abs().max(0.1);
                        theta_init[k_ind + j] = bf.ln();
                        theta_init[c_off] = 0.3;
                        c_off += 1;
                    }
                }
                MixDist::Correlated => {
                    let d = g.term_indices.len();
                    for r in 0..d {
                        for col in 0..=r {
                            theta_init[c_off] = if col == r { 0.3 } else { 0.0 };
                            c_off += 1;
                        }
                    }
                }
                _ => {
                    for _ in &g.term_indices {
                        theta_init[c_off] = 0.3;
                        c_off += 1;
                    }
                }
            }
        }

        // Build parameter stripe names (exact unabbreviated names in e(b)/e(V))
        let mut eqs = Vec::with_capacity(p_total);
        let mut names = Vec::with_capacity(p_total);
        let mut full_names = Vec::with_capacity(p_total);
        for nm in &ind_term_names {
            eqs.push(alt_name.clone());
            names.push(nm.clone());
            full_names.push(format!("{alt_name}:{nm}"));
        }
        for nm in &rand_term_names {
            eqs.push(alt_name.clone());
            names.push(nm.clone());
            full_names.push(format!("{alt_name}:{nm}"));
        }
        for (j, alt) in alts.iter().enumerate() {
            if j == base_idx {
                continue;
            }
            for nm in &case_term_names {
                eqs.push(alt.eq_name.clone());
                names.push(nm.clone());
                full_names.push(format!("{}:{nm}", alt.eq_name));
            }
            if !noconstant {
                eqs.push(alt.eq_name.clone());
                names.push("_cons".to_string());
                full_names.push(format!("{}:_cons", alt.eq_name));
            }
        }
        for g in &groups {
            let eq_lbl = match g.dist {
                MixDist::Normal | MixDist::Correlated => "/Normal",
                MixDist::Lognormal => "/Lognormal",
                MixDist::Tnormal => "/Tnormal",
                MixDist::Uniform => "/Uniform",
                MixDist::Triangular => "/Triangular",
            };
            match g.dist {
                MixDist::Correlated => {
                    let d = g.term_indices.len();
                    match corr_metric {
                        MixCorrMetric::Cholesky => {
                            for r in 0..d {
                                let vr = &rand_term_names[g.term_indices[r]];
                                for c in 0..=r {
                                    let vc = &rand_term_names[g.term_indices[c]];
                                    eqs.push(eq_lbl.to_string());
                                    let nm = if r == c {
                                        format!("l({vr})")
                                    } else {
                                        format!("l({vc},{vr})")
                                    };
                                    full_names.push(format!("{eq_lbl}:{nm}"));
                                    names.push(nm);
                                }
                            }
                        }
                        MixCorrMetric::Covariance => {
                            for i in 0..d {
                                let vi = &rand_term_names[g.term_indices[i]];
                                eqs.push(eq_lbl.to_string());
                                names.push(format!("var({vi})"));
                                full_names.push(format!("{eq_lbl}:var({vi})"));
                                for j in (i + 1)..d {
                                    let vj = &rand_term_names[g.term_indices[j]];
                                    eqs.push(eq_lbl.to_string());
                                    names.push(format!("cov({vi},{vj})"));
                                    full_names.push(format!("{eq_lbl}:cov({vi},{vj})"));
                                }
                            }
                        }
                        MixCorrMetric::Correlation => {
                            for i in 0..d {
                                let vi = &rand_term_names[g.term_indices[i]];
                                eqs.push(eq_lbl.to_string());
                                names.push(format!("sd({vi})"));
                                full_names.push(format!("{eq_lbl}:sd({vi})"));
                                for j in (i + 1)..d {
                                    let vj = &rand_term_names[g.term_indices[j]];
                                    eqs.push(eq_lbl.to_string());
                                    names.push(format!("corr({vi},{vj})"));
                                    full_names.push(format!("{eq_lbl}:corr({vi},{vj})"));
                                }
                            }
                        }
                    }
                }
                _ => {
                    for &j in &g.term_indices {
                        let vj = &rand_term_names[j];
                        eqs.push(eq_lbl.to_string());
                        names.push(format!("sd({vj})"));
                        full_names.push(format!("{eq_lbl}:sd({vj})"));
                    }
                }
            }
        }

        let (c_rows, r_vals) = parse_cm_constraints(&self.constraints, cns_raw.as_deref(), &full_names)?;
        let free_rank = ConstraintBasis::from_constraints(p_total, &c_rows, &r_vals)?.d;
        let mut log_cb = |iter: usize, ll: f64| {
            if !quiet && !nolog {
                println!("Iteration {iter}:  Log simulated-likelihood = {:>12.5}", ll);
            }
        };
        let (theta, vcov, display_b, display_vcov, ll, ic, converged, n_clust) = fit_mixlogit(
            &panels, &theta_init, k_ind, k_rand, k_case, n_alts, base_idx, noconstant,
            &groups, corr_metric, &draws, &vce, is_fweight, &c_rows, &r_vals, &mut log_cb,
        )?;
        let test_idx: Vec<usize> = (0..cov_start).filter(|&i| names[i] != "_cons").collect();
        let (chi2, df_m, p_val) = compute_model_wald(&display_b, &display_vcov, &test_idx);
        let chi2_c = (2.0 * (ll - ll_c)).max(0.0);
        let is_single_sd = groups.len() == 1
            && groups[0].dist != MixDist::Correlated
            && groups[0].term_indices.len() == 1;
        let p_c = if is_single_sd {
            if chi2_c <= 0.0 { 1.0 } else { 0.5 * chi2_sf(chi2_c, 1.0) }
        } else {
            chi2_sf(chi2_c, v_cov as f64)
        };
        let n_obs: usize = if is_fweight {
            cases.iter().map(|c| (c.weight.round() as usize) * c.rows.len()).sum()
        } else {
            cases.iter().map(|c| c.rows.len()).sum()
        };
        let (n_cases_raw, alt_min, alt_avg_raw, alt_max) = cm_alt_stats(ds, case_col, &sample_mask);
        let n_cases = if is_fweight {
            cases.iter().map(|c| c.weight.round() as usize).sum()
        } else {
            n_cases_raw
        };
        let alt_avg = if is_fweight && n_cases > 0 {
            n_obs as f64 / n_cases as f64
        } else {
            alt_avg_raw
        };
        let n_panels = if is_panel_cmd {
            Some(if is_fweight {
                panels.iter().map(|pn| pn.cases.first().map(|c| c.weight.round() as usize).unwrap_or(0)).sum()
            } else {
                panels.len()
            })
        } else {
            None
        };

        let state = ChoiceModelState {
            kind: expected_kind,
            depvar_name,
            depvar_col: dep_col,
            caseid_name: cm.caseid.clone(),
            caseid_col: case_col,
            altvar_name: Some(alt_name),
            altvar_col: Some(alt_col),
            panelvar_name: cm.panelvar.clone(),
            timevar_name: cm.timevar.clone(),
            alts,
            base_idx,
            noconstant,
            offset_col,
            reverse: false,
            incomplete_code: None,
            ties_method: String::new(),
            ind_tokens,
            ind_term_names,
            ind_terms,
            case_tokens,
            case_term_names,
            case_terms,
            param_eqs: eqs,
            param_names: names,
            full_names,
            theta,
            vcov,
            display_b,
            display_vcov,
            sample_mask,
            n_obs,
            n_cases,
            n_panels,
            ll,
            ll_0: None,
            chi2,
            df_m,
            p_val,
            chi2_c: Some(chi2_c),
            df_c: Some(v_cov),
            p_c: Some(p_c),
            vce,
            n_clust,
            rank: free_rank,
            wtype,
            wexp,
            ic,
            converged,
            alt_min,
            alt_avg,
            alt_max,
            mix: Some(MixLogitState {
                rand_term_names,
                rand_terms,
                groups,
                corr_metric,
                cov_param_start: cov_start,
                int_method,
                int_points,
                draws,
            }),
            probit: None,
            nlogit: None,
        };

        self.store_choice_model_eclass(&state, cmd_name);
        self.e_results.insert("intpoints".to_string(), Cell::Number(int_points as f64));
        self.e_results.insert("ll_c".to_string(), Cell::Number(ll_c));
        if let Some(np) = n_panels {
            self.e_results.insert("N_panel".to_string(), Cell::Number(np as f64));
        }
        if !quiet {
            self.print_mixlogit(&state, show_or, noheader, self.level);
        }
        Ok(())
    }

    fn print_mixlogit(&self, state: &ChoiceModelState, show_or: bool, noheader: bool, level: f64) {
        let ds = self.dataset.as_ref().unwrap();
        let ms = state.mix.as_ref().unwrap();
        let seq_name = match ms.int_method {
            IntMethod::Hammersley => "Hammersley",
            IntMethod::Halton => "Halton",
            IntMethod::Random => "random",
        };
        if !noheader {
            println!("\n{:<46} Number of obs     = {:>10}", "Mixed logit choice model", fmt_int_comma(state.n_obs));
            println!("{:<46} Number of cases   = {:>10}", "", fmt_int_comma(state.n_cases));
            if let (Some(pv), Some(np)) = (&state.panelvar_name, state.n_panels) {
                println!("{:<46} Number of panels  = {:>10}", format!("Panel variable: {pv}"), fmt_int_comma(np));
            }
            if let Some(ref av) = state.altvar_name {
                println!("{:<46} Alts per case: min = {:>10}", format!("Alternatives variable: {av}"), state.alt_min);
            }
            println!("{:<46}               avg = {:>10.1}", "", state.alt_avg);
            println!("{:<46}               max = {:>10}", "", state.alt_max);
            println!("{:<46}", format!("Integration sequence:   {seq_name}"));
            let w_hdr = format!("Wald chi2({})", state.df_m);
            println!("{:<46} {:<17} = {:>10.2}", format!("Integration points:     {:>10}", ms.int_points), w_hdr, state.chi2);
            let ll_lbl = match state.vce {
                VceMode::Robust | VceMode::Cluster(_) => "Log simulated-pseudolikelihood",
                _ => "Log simulated-likelihood",
            };
            println!("{:<46} Prob > chi2       = {:>10.4}", format!("{ll_lbl} = {:>12}", cm_fmt_g(state.ll, 10)), state.p_val);
        }

        let alpha = 1.0 - level / 100.0;
        let crit = normal_inv_cdf(1.0 - alpha / 2.0);
        let coef_hdr = if show_or { "Odds ratio" } else { "Coefficient" };
        let ci_hdr = format!("[{}% conf. interval]", coef_table::fmt_level(level));
        println!("{}", "-".repeat(78));
        println!(
            "{:>15} | {:>11} {:>10} {:>7} {:>8}     {ci_hdr}",
            state.depvar_name, coef_hdr, "Std. err.", "z", "P>|z|"
        );
        println!("{}+{}", "-".repeat(16), "-".repeat(61));

        let p = state.display_b.len();
        let mut prev_eq: Option<&str> = None;
        let mut printed_base = false;
        let base_lbl = state.alts[state.base_idx].label.as_str();
        let base_pos = state.base_idx;
        let mut case_eq_seen = 0usize;
        let mut first_eq = true;
        let alt_spec_count = state.ind_terms.len() + ms.rand_terms.len();
        for i in 0..p {
            let eq = state.param_eqs[i].as_str();
            let is_cov = i >= ms.cov_param_start;
            if prev_eq != Some(eq) {
                if !first_eq {
                    println!("{}+{}", "-".repeat(16), "-".repeat(61));
                }
                first_eq = false;
                if !is_cov && i >= alt_spec_count && eq != state.altvar_name.as_deref().unwrap_or("") && !eq.starts_with('/') {
                    if !printed_base && case_eq_seen == base_pos {
                        println!("{:>15}   (base alternative)", base_lbl);
                        println!("{}+{}", "-".repeat(16), "-".repeat(61));
                        printed_base = true;
                    }
                    case_eq_seen += 1;
                }
                if is_cov && !printed_base {
                    println!("{:>15}   (base alternative)", base_lbl);
                    println!("{}+{}", "-".repeat(16), "-".repeat(61));
                    printed_base = true;
                }
                println!("{:<15} |", eq);
                prev_eq = Some(eq);
            }
            let est = state.display_b[i];
            let se = state.display_vcov[i][i].max(0.0).sqrt();
            let nm = &state.param_names[i];
            if is_cov {
                let (d_ll, d_ul) = if nm.starts_with("sd(") || nm.starts_with("var(") {
                    if se > 0.0 && est > 1e-12 {
                        (est * (-crit * se / est).exp(), est * (crit * se / est).exp())
                    } else {
                        (est, est)
                    }
                } else if nm.starts_with("corr(") {
                    if se > 0.0 && est.abs() < 0.999999 {
                        let at = est.atanh();
                        let se_at = se / (1.0 - est * est);
                        ((at - crit * se_at).tanh(), (at + crit * se_at).tanh())
                    } else {
                        (est - crit * se, est + crit * se)
                    }
                } else {
                    (est - crit * se, est + crit * se)
                };
                if let Some(inner) = nm.strip_prefix("corr(").and_then(|s| s.strip_suffix(')')) {
                    if let Some((a, b)) = inner.split_once(',') {
                        println!("{:>15} |", format!("corr({},", cm_abbrev(a, 9)));
                        println!(
                            "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                            format!("{})", cm_abbrev(b, 9)),
                            cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                            cm_fmt_g(d_ll, 9), cm_fmt_g(d_ul, 9)
                        );
                        continue;
                    }
                }
                if let Some(inner) = nm.strip_prefix("cov(").and_then(|s| s.strip_suffix(')')) {
                    if let Some((a, b)) = inner.split_once(',') {
                        println!("{:>15} |", format!("cov({},", cm_abbrev(a, 10)));
                        println!(
                            "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                            format!("{})", cm_abbrev(b, 9)),
                            cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                            cm_fmt_g(d_ll, 9), cm_fmt_g(d_ul, 9)
                        );
                        continue;
                    }
                }
                if let Some(inner) = nm.strip_prefix("l(").and_then(|s| s.strip_suffix(')')) {
                    if let Some((a, b)) = inner.split_once(',') {
                        println!("{:>15} |", format!("l({},", cm_abbrev(a, 12)));
                        println!(
                            "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                            format!("{})", cm_abbrev(b, 9)),
                            cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                            cm_fmt_g(d_ll, 9), cm_fmt_g(d_ul, 9)
                        );
                        continue;
                    }
                }
                let lbl = if let Some(inner) = nm.strip_prefix("sd(").and_then(|s| s.strip_suffix(')')) {
                    format!("sd({})", cm_abbrev(inner, 9))
                } else if let Some(inner) = nm.strip_prefix("var(").and_then(|s| s.strip_suffix(')')) {
                    format!("var({})", cm_abbrev(inner, 10))
                } else if let Some(inner) = nm.strip_prefix("l(").and_then(|s| s.strip_suffix(')')) {
                    format!("l({})", cm_abbrev(inner, 12))
                } else {
                    cm_abbrev(nm, 15)
                };
                println!(
                    "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    lbl, cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                    cm_fmt_g(d_ll, 9), cm_fmt_g(d_ul, 9)
                );
            } else {
                let z = if se > 0.0 { est / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                let (d_est, d_se, d_ll, d_ul) = if show_or {
                    let eb = est.exp();
                    (eb, eb * se, (est - crit * se).exp(), (est + crit * se).exp())
                } else {
                    (est, se, est - crit * se, est + crit * se)
                };
                let lbl = cm_term_display_label(ds, nm);
                let z_s = if z.is_finite() { format!("{z:7.2}") } else { "      .".to_string() };
                let p_s = if pv.is_finite() { format!("{pv:8.3}") } else { "       .".to_string() };
                println!(
                    "{:>15} | {:>11} {:>10} {z_s} {p_s} {:>11} {:>11}",
                    lbl, cm_fmt_g(d_est, 9), cm_fmt_g(d_se, 9),
                    cm_fmt_g(d_ll, 9), cm_fmt_g(d_ul, 9)
                );
            }
        }
        println!("{}", "-".repeat(78));
        if let (Some(cc), Some(dc), Some(pc)) = (state.chi2_c, state.df_c, state.p_c) {
            let is_single_sd = ms.groups.len() == 1
                && ms.groups[0].dist != MixDist::Correlated
                && ms.groups[0].term_indices.len() == 1;
            if is_single_sd {
                println!("LR test vs. fixed parameters: chibar2(01) = {cc:.2}  Prob >= chibar2 = {pc:.4}");
            } else {
                println!("LR test vs. fixed parameters: chi2({dc}) = {cc:.2}  Prob > chi2 = {pc:.4}");
            }
        }
    }

    // -----------------------------------------------------------------------
    // Phase 6: cmmprobit & cmroprobit
    // -----------------------------------------------------------------------

    pub(super) fn exec_cmmprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_probit_impl(rest, quiet, false)
    }

    pub(super) fn exec_cmroprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_probit_impl(rest, quiet, true)
    }

    #[allow(clippy::too_many_lines)]
    fn exec_probit_impl(&mut self, rest: &str, quiet: bool, is_ro: bool) -> Result<(), String> {
        let (main, options) = split_top_level_comma(rest);
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;

        let mut casevars_raw: Option<String> = None;
        let mut basealt_raw: Option<String> = None;
        let mut scalealt_raw: Option<String> = None;
        let mut noconstant = false;
        let mut altwise = false;
        let mut structural = false;
        let mut factor_dim: Option<usize> = None;
        let mut corr_opt: Option<String> = None;
        let mut std_opt: Option<String> = None;
        let mut cns_raw: Option<String> = None;
        let mut vce_opt: Option<VceMode> = None;
        let mut reverse = false;
        let mut incomplete: Option<f64> = Some(0.0);
        let mut int_method = IntMethod::Hammersley;
        let mut int_points_opt: Option<usize> = None;
        let mut int_burn: usize = 0;
        let mut int_seed: u64 = 123456789;
        let mut antithetics = false;
        let mut use_pivot = true;
        let mut nolog = false;
        let mut noheader = false;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["casevars", "casevar", "casev", "case"]) {
                casevars_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["basealternative", "basealt", "base"]) {
                basealt_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["scalealternative", "scalealt", "scale"]) {
                scalealt_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["factor", "fac"]) {
                factor_dim = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid factor({inner})")))?);
            } else if let Some(inner) = cm_opt_paren(&opt, &["correlation", "corr", "cor"]) {
                corr_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["stddev", "std"]) {
                std_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["constraints", "constraint", "cons", "c"]) {
                cns_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["incomplete", "inc"]) {
                let t = inner.trim();
                incomplete = if t == "." { None } else { t.parse::<f64>().ok() };
            } else if let Some(inner) = cm_opt_paren(&opt, &["intmethod", "intmeth", "intm"]) {
                let (ms, _) = split_top_level_comma(inner);
                int_method = match ms.trim().to_ascii_lowercase().as_str() {
                    "hammersley" | "ham" => IntMethod::Hammersley,
                    "halton" | "hal" => IntMethod::Halton,
                    "random" | "rand" => IntMethod::Random,
                    other => return Err(rc_err(198, format!("unknown intmethod({other})"))),
                };
            } else if let Some(inner) = cm_opt_paren(&opt, &["intpoints", "intpts", "intp"]) {
                int_points_opt = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({inner})")))?);
            } else if let Some(inner) = cm_opt_paren(&opt, &["intburn", "intb"]) {
                int_burn = inner.trim().parse::<usize>().unwrap_or(0);
            } else if let Some(inner) = cm_opt_paren(&opt, &["intseed", "ints"]) {
                int_seed = inner.trim().parse::<u64>().unwrap_or(123456789);
            } else if let Some(inner) = cm_opt_paren(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let kind = toks.next().unwrap_or("").to_ascii_lowercase();
                if kind == "oim" {
                    vce_opt = Some(VceMode::Oim);
                } else if kind == "robust" || kind == "rob" {
                    vce_opt = Some(VceMode::Robust);
                } else if kind == "cluster" || kind == "cl" {
                    let cv = toks.next().ok_or_else(|| rc_err(198, "vce(cluster) requires variable"))?;
                    vce_opt = Some(VceMode::Cluster(cv.to_string()));
                } else {
                    return Err(rc_err(198, format!("invalid vce({inner})")));
                }
            } else if low == "structural" || low == "struct" {
                structural = true;
            } else if matches!(low.as_str(), "noconstant" | "nocons" | "noconst" | "noco") {
                noconstant = true;
            } else if low == "altwise" {
                altwise = true;
            } else if low == "reverse" || low == "rev" {
                reverse = true;
            } else if low.starts_with("antithet") {
                antithetics = true;
            } else if low == "nopivot" {
                use_pivot = false;
            } else if low == "nolog" {
                nolog = true;
            } else if low == "noheader" || low == "nohead" {
                noheader = true;
            } else if cm_opt_paren(&opt, &["level", "l"]).is_some() {
                // handled outside
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let cmd_name = if is_ro { "cmroprobit" } else { "cmmprobit" };
        let expected_kind = if is_ro { ChoiceModelKind::CmRoprobit } else { ChoiceModelKind::CmMprobit };
        if varlist_s.trim().is_empty()
            && qualifiers.condition.is_none()
            && qualifiers.in_range.is_none()
            && weight_raw.is_none()
        {
            let Some(cm_state) = self.last_choice_model.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            if cm_state.kind != expected_kind {
                return Err(rc_err(301, "last estimates not found"));
            }
            if !quiet {
                self.print_probit(&cm_state, noheader, self.level);
            }
            return Ok(());
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let cm = require_cmset(ds)?;
        let alt_name = cm.altvar.clone().ok_or_else(|| rc_err(459, "alternatives variable not set"))?;
        let alt_col = ds.column_index(&alt_name)?;
        let case_col = ds.column_index(&cm.caseid)?;

        let all_toks = cm_expand_fv_tokens(ds, &varlist_s)?;
        if all_toks.is_empty() {
            return Err(rc_err(102, "depvar required"));
        }
        let depvar_name = all_toks[0].clone();
        let dep_col = ds.column_index(&depvar_name)?;
        let ind_tokens = all_toks[1..].to_vec();
        let case_tokens = match &casevars_raw {
            Some(raw) => cm_expand_fv_tokens(ds, raw)?,
            None => Vec::new(),
        };
        let ind_base_cols = cm_factor_base_cols(ds, &ind_tokens)?;
        let mut case_base_cols = cm_factor_base_cols(ds, &case_tokens)?;
        let w_spec = parse_cm_weight(ds, weight_raw.as_ref())?;
        let (wtype, wexp) = cm_weight_meta(weight_raw.as_ref());
        let vce_pre = vce_opt.clone().unwrap_or(VceMode::Oim);
        let cluster_col = match &vce_pre {
            VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
            _ => None,
        };
        if let Some(cc) = cluster_col {
            if !case_base_cols.contains(&cc) {
                case_base_cols.push(cc);
            }
        }

        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let (flags, _, _) = compute_cmsample_flags(
            ds, &cm, &qual_mask, &ind_base_cols, &case_base_cols,
            w_spec.as_ref().map(|w| w.col), Some(dep_col), altwise, is_ro,
        )?;
        let sample_mask_0: Vec<bool> = flags.iter().map(|&f| f == 0).collect();
        let (vce, is_fweight, sample_mask) = validate_cm_weights_and_vce(
            ds, w_spec.as_ref(), &sample_mask_0, case_col, None, vce_opt, VceMode::Oim,
        )?;
        let est_rows: Vec<usize> = (0..ds.rows.len()).filter(|&r| sample_mask[r]).collect();
        if est_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let alts = collect_alt_levels(ds, alt_col, &est_rows);
        let n_alts = alts.len();
        if n_alts < 2 {
            return Err(rc_err(459, "fewer than 2 alternatives"));
        }
        let base_idx = if let Some(ref b) = basealt_raw {
            parse_alt_value_to_idx(&alts, b)?
        } else {
            0
        };
        let scale_idx = if let Some(ref s) = scalealt_raw {
            parse_alt_value_to_idx(&alts, s)?
        } else {
            (0..n_alts).find(|&i| i != base_idx).unwrap_or(0)
        };

        // Determine covariance spec
        let use_pattern = corr_opt.is_some() || std_opt.is_some();
        let cov_spec = if use_pattern {
            structural = true;
            build_probit_pattern_spec(&self.matrices, n_alts, base_idx, scale_idx, corr_opt.as_deref(), std_opt.as_deref())?
        } else if let Some(fd) = factor_dim {
            ProbitCovSpec::Factor { dim: fd, structural }
        } else if structural {
            ProbitCovSpec::StructuralUnstructured
        } else {
            ProbitCovSpec::DiffCholesky
        };

        let (ind_term_names, ind_terms) = expand_rhs_design_with_cons(ds, &ind_tokens, &est_rows, false)?;
        let (case_term_names, case_terms) = expand_rhs_design_with_cons(ds, &case_tokens, &est_rows, false)?;

        let cases = build_choice_cases(
            ds, &cm, &sample_mask, dep_col, &alts, &ind_terms, &[], &case_terms,
            None, cluster_col, w_spec.as_ref().map(|w| w.col), !is_ro,
        )?;

        let k_ind = ind_terms.len();
        let k_case = case_terms.len();
        let n_eq = n_alts.saturating_sub(1);
        let stride = k_case + if noconstant { 0 } else { 1 };
        let cov_start = k_ind + n_eq * stride;
        let n_cases_int: usize = if is_fweight {
            cases.iter().map(|c| c.weight.round() as usize).sum()
        } else {
            cases.len()
        };
        let int_points = int_points_opt.unwrap_or_else(|| {
            default_probit_intpoints(n_cases_int, cov_start, n_alts, int_method)
        });
        let draw_dim = n_alts.saturating_sub(2);
        let case_draws = generate_probit_case_draws(cases.len(), draw_dim, int_points, int_method, int_burn, int_seed);

        let (mut eqs, mut names, mut full_names) =
            build_logit_param_layout(&alt_name, &ind_term_names, &alts, base_idx, &case_term_names, noconstant);
        let cov_param_names = probit_cov_param_names(&cov_spec, n_alts, base_idx, scale_idx);
        for cnm in &cov_param_names {
            let (ceq, cname) = cnm.split_once(':').unwrap_or((cnm.as_str(), "_cons"));
            eqs.push(ceq.to_string());
            names.push(cname.to_string());
            full_names.push(cnm.clone());
        }

        let (c_rows, r_vals) = parse_cm_constraints(&self.constraints, cns_raw.as_deref(), &full_names)?;
        let mut log_cb = |iter: usize, ll: f64| {
            if !quiet && !nolog {
                println!("Iteration {iter}:  Log simulated-likelihood = {:>12.5}", ll);
            }
        };

        let (theta, vcov, ll, ic, converged, n_clust) = if is_ro {
            let inc_val = incomplete.unwrap_or(0.0);
            let mut orders_by_case: Vec<RoProbitCaseOrders> = Vec::with_capacity(cases.len());
            for c in &cases {
                let mut ranked: Vec<(usize, f64)> = Vec::new();
                let mut unranked: Vec<usize> = Vec::new();
                for (pos, &r) in c.rows.iter().enumerate() {
                    let rv = ds.rows[r][dep_col].as_number().unwrap_or(f64::NAN);
                    if incomplete.is_some() && (rv - inc_val).abs() < 1e-12 {
                        unranked.push(pos);
                        continue;
                    }
                    ranked.push((pos, rv));
                }
                if reverse {
                    ranked.sort_by(|a, b| a.1.total_cmp(&b.1));
                } else {
                    ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
                }
                let mut blocks: Vec<Vec<usize>> = Vec::new();
                for (pos, rv) in ranked {
                    if let Some(last) = blocks.last_mut() {
                        let prev_v = ds.rows[c.rows[last[0]]][dep_col].as_number().unwrap_or(f64::NAN);
                        if (rv - prev_v).abs() < 1e-12 {
                            last.push(pos);
                            continue;
                        }
                    }
                    blocks.push(vec![pos]);
                }
                let orders = expand_rank_orders(&blocks)?;
                orders_by_case.push(RoProbitCaseOrders { orders, unranked });
            }
            fit_cmroprobit(
                &cases, &orders_by_case, k_ind, k_case, n_alts, base_idx, scale_idx, noconstant,
                &cov_spec, structural, &case_draws, draw_dim, int_points, antithetics, use_pivot,
                &vce, is_fweight, &c_rows, &r_vals, &mut log_cb,
            )?
        } else {
            fit_cmmprobit(
                &cases, k_ind, k_case, n_alts, base_idx, scale_idx, noconstant,
                &cov_spec, structural, &case_draws, draw_dim, int_points, antithetics, use_pivot,
                &vce, is_fweight, &c_rows, &r_vals, &mut log_cb,
            )?
        };

        let test_idx: Vec<usize> = (0..cov_start).filter(|&i| names[i] != "_cons").collect();
        let (chi2, df_m, p_val) = compute_model_wald(&theta, &vcov, &test_idx);
        let n_obs: usize = if is_fweight {
            cases.iter().map(|c| (c.weight.round() as usize) * c.rows.len()).sum()
        } else {
            cases.iter().map(|c| c.rows.len()).sum()
        };
        let (n_cases_raw, alt_min, alt_avg_raw, alt_max) = cm_alt_stats(ds, case_col, &sample_mask);
        let n_cases = if is_fweight {
            cases.iter().map(|c| c.weight.round() as usize).sum()
        } else {
            n_cases_raw
        };
        let alt_avg = if is_fweight && n_cases > 0 {
            n_obs as f64 / n_cases as f64
        } else {
            alt_avg_raw
        };

        // Free parameter count after constraints (used by `lrtest`)
        let free_rank = ConstraintBasis::from_constraints(theta.len(), &c_rows, &r_vals)?.d;

        let state = ChoiceModelState {
            kind: expected_kind,
            depvar_name,
            depvar_col: dep_col,
            caseid_name: cm.caseid.clone(),
            caseid_col: case_col,
            altvar_name: Some(alt_name),
            altvar_col: Some(alt_col),
            panelvar_name: cm.panelvar.clone(),
            timevar_name: cm.timevar.clone(),
            alts,
            base_idx,
            noconstant,
            offset_col: None,
            reverse,
            incomplete_code: incomplete,
            ties_method: String::new(),
            ind_tokens,
            ind_term_names,
            ind_terms,
            case_tokens,
            case_term_names,
            case_terms,
            param_eqs: eqs,
            param_names: names,
            full_names,
            theta: theta.clone(),
            vcov: vcov.clone(),
            display_b: theta,
            display_vcov: vcov,
            sample_mask,
            n_obs,
            n_cases,
            n_panels: None,
            ll,
            ll_0: None,
            chi2,
            df_m,
            p_val,
            chi2_c: None,
            df_c: None,
            p_c: None,
            vce,
            n_clust,
            rank: free_rank,
            wtype,
            wexp,
            ic,
            converged,
            alt_min,
            alt_avg,
            alt_max,
            mix: None,
            probit: Some(ProbitState {
                cov_spec,
                structural,
                base_idx,
                scale_idx,
                cov_param_start: cov_start,
                int_method,
                int_points,
                int_burn,
                int_seed,
                antithetics,
            }),
            nlogit: None,
        };

        self.store_choice_model_eclass(&state, cmd_name);
        self.e_results.insert("mc_points".to_string(), Cell::Number(int_points as f64));
        if is_ro {
            self.e_results.insert("reverse".to_string(), Cell::Number(if reverse { 1.0 } else { 0.0 }));
        }
        if !quiet {
            self.print_probit(&state, noheader, self.level);
        }
        Ok(())
    }

    fn print_probit(&self, state: &ChoiceModelState, noheader: bool, level: f64) {
        let ds = self.dataset.as_ref().unwrap();
        let ps = state.probit.as_ref().unwrap();
        let title = if state.kind == ChoiceModelKind::CmRoprobit {
            "Rank-ordered probit choice model"
        } else {
            "Multinomial probit choice model"
        };
        let seq_name = match ps.int_method {
            IntMethod::Hammersley => "Hammersley",
            IntMethod::Halton => "Halton",
            IntMethod::Random => "random",
        };
        if !noheader {
            println!("\n{:<46} Number of obs     = {:>10}", title, fmt_int_comma(state.n_obs));
            println!("{:<46} Number of cases   = {:>10}", format!("Case ID variable: {}", state.caseid_name), fmt_int_comma(state.n_cases));
            if let Some(ref av) = state.altvar_name {
                println!("{:<46} Alts per case: min = {:>10}", format!("Alternatives variable: {av}"), state.alt_min);
            }
            println!("{:<46}               avg = {:>10.1}", "", state.alt_avg);
            println!("{:<46}               max = {:>10}", "", state.alt_max);
            println!("{:<46}", format!("Integration sequence:   {seq_name}"));
            let w_hdr = format!("Wald chi2({})", state.df_m);
            println!("{:<46} {:<17} = {:>10.2}", format!("Integration points:     {:>10}", ps.int_points), w_hdr, state.chi2);
            let ll_lbl = match state.vce {
                VceMode::Robust | VceMode::Cluster(_) => "Log simulated-pseudolikelihood",
                _ => "Log simulated-likelihood",
            };
            println!("{:<46} Prob > chi2       = {:>10.4}", format!("{ll_lbl} = {:>12}", cm_fmt_g(state.ll, 10)), state.p_val);
        }

        let alpha = 1.0 - level / 100.0;
        let crit = normal_inv_cdf(1.0 - alpha / 2.0);
        let ci_hdr = format!("[{}% conf. interval]", coef_table::fmt_level(level));
        println!("{}", "-".repeat(78));
        println!(
            "{:>15} | {:>11} {:>10} {:>7} {:>8}     {ci_hdr}",
            state.depvar_name, "Coefficient", "Std. err.", "z", "P>|z|"
        );
        println!("{}+{}", "-".repeat(16), "-".repeat(61));

        let p = state.display_b.len();
        let mut prev_eq: Option<&str> = None;
        let mut printed_base = false;
        let mut case_eq_seen = 0usize;
        let base_lbl = state.alts[state.base_idx].label.as_str();
        let mut first_eq = true;
        for i in 0..ps.cov_param_start {
            let eq = state.param_eqs[i].as_str();
            if prev_eq != Some(eq) {
                if !first_eq {
                    println!("{}+{}", "-".repeat(16), "-".repeat(61));
                }
                first_eq = false;
                if i >= state.ind_terms.len() && eq != state.altvar_name.as_deref().unwrap_or("") {
                    if !printed_base && case_eq_seen == state.base_idx {
                        println!("{:>15}   (base alternative)", base_lbl);
                        println!("{}+{}", "-".repeat(16), "-".repeat(61));
                        printed_base = true;
                    }
                    case_eq_seen += 1;
                }
                println!("{:<15} |", eq);
                prev_eq = Some(eq);
            }
            let est = state.display_b[i];
            let se = state.display_vcov[i][i].max(0.0).sqrt();
            let z = if se > 0.0 { est / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
            let lbl = cm_term_display_label(ds, &state.param_names[i]);
            let z_s = if z.is_finite() { format!("{z:7.2}") } else { "      .".to_string() };
            let p_s = if pv.is_finite() { format!("{pv:8.3}") } else { "       .".to_string() };
            println!(
                "{:>15} | {:>11} {:>10} {z_s} {p_s} {:>11} {:>11}",
                lbl, cm_fmt_g(est, 9), cm_fmt_g(se, 9),
                cm_fmt_g(est - crit * se, 9), cm_fmt_g(est + crit * se, 9)
            );
        }
        if !printed_base {
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
            println!("{:>15}   (base alternative)", base_lbl);
        }
        if ps.cov_param_start < p {
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
            for i in ps.cov_param_start..p {
                let est = state.display_b[i];
                let se = state.display_vcov[i][i].max(0.0).sqrt();
                let lbl = state.param_eqs[i].as_str();
                println!(
                    "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    lbl, cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                    cm_fmt_g(est - crit * se, 9), cm_fmt_g(est + crit * se, 9)
                );
            }
        }
        // Transformed sigma# / rho#_# footer for StructuralUnstructured and Pattern models
        if ps.structural {
            let n_alts = state.alts.len();
            let cov_now = build_probit_cov_matrix(
                &ps.cov_spec, n_alts, ps.base_idx, ps.scale_idx, &state.theta[ps.cov_param_start..],
            );
            let (sds, cor) = structural_cov_and_cor(&cov_now);
            let free_delta_se = |f: &dyn Fn(&[f64]) -> f64| -> f64 {
                let base_v = f(&state.theta[ps.cov_param_start..]);
                let nc = p - ps.cov_param_start;
                let mut g = vec![0.0; nc];
                let mut cp = state.theta[ps.cov_param_start..].to_vec();
                for k in 0..nc {
                    let h = 1e-6 * (1.0 + cp[k].abs());
                    cp[k] += h;
                    let fp = f(&cp);
                    cp[k] -= 2.0 * h;
                    let fm = f(&cp);
                    cp[k] += h;
                    g[k] = (fp - fm) / (2.0 * h);
                }
                let _ = base_v;
                let mut var = 0.0;
                for i in 0..nc {
                    for j in 0..nc {
                        var += g[i] * state.vcov[ps.cov_param_start + i][ps.cov_param_start + j] * g[j];
                    }
                }
                var.max(0.0).sqrt()
            };
            println!("{}+{}", "-".repeat(16), "-".repeat(61));
            for j in 0..n_alts {
                if j == ps.base_idx || j == ps.scale_idx {
                    continue;
                }
                let se = free_delta_se(&|cp| {
                    let m = build_probit_cov_matrix(&ps.cov_spec, n_alts, ps.base_idx, ps.scale_idx, cp);
                    m[j][j].max(0.0).sqrt()
                });
                let est = sds[j];
                let (ll, ul) = if se > 0.0 && est > 1e-12 {
                    (est * (-crit * se / est).exp(), est * (crit * se / est).exp())
                } else {
                    (est, est)
                };
                println!(
                    "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    format!("sigma{}", j + 1), cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                    cm_fmt_g(ll, 9), cm_fmt_g(ul, 9)
                );
            }
            for i in 0..n_alts {
                if i == ps.base_idx {
                    continue;
                }
                for j in 0..i {
                    if j == ps.base_idx {
                        continue;
                    }
                    let se = free_delta_se(&|cp| {
                        let m = build_probit_cov_matrix(&ps.cov_spec, n_alts, ps.base_idx, ps.scale_idx, cp);
                        structural_cov_and_cor(&m).1[i][j]
                    });
                    let est = cor[i][j];
                    let (ll, ul) = if se > 0.0 && est.abs() < 0.999999 {
                        let at = est.atanh();
                        let sa = se / (1.0 - est * est);
                        ((at - crit * sa).tanh(), (at + crit * sa).tanh())
                    } else {
                        (est - crit * se, est + crit * se)
                    };
                    println!(
                        "{:>15} | {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                        format!("rho{}_{}", i + 1, j + 1), cm_fmt_g(est, 9), cm_fmt_g(se, 9), "", "",
                        cm_fmt_g(ll, 9), cm_fmt_g(ul, 9)
                    );
                }
            }
        }
        println!("{}", "-".repeat(78));
        if let Some(ref av) = state.altvar_name {
            println!("({av}={} is the alternative normalizing location)", state.alts[ps.base_idx].label);
            println!("({av}={} is the alternative normalizing scale)", state.alts[ps.scale_idx].label);
        }
    }

    pub(super) fn exec_cm_margins(&mut self, rest: &str, quiet: bool) -> Result<bool, String> {
        let cmd_name = match self.e_results.get("cmd") {
            Some(Cell::String(c)) if matches!(
                c.as_str(),
                "cmclogit" | "cmmixlogit" | "cmxtmixlogit" | "cmmprobit" | "cmroprobit"
            ) => c.clone(),
            Some(Cell::String(c)) if matches!(c.as_str(), "cmrologit" | "nlogit") => {
                return Err(rc_err(321, format!("margins not appropriate after {c}")));
            }
            _ => return Ok(false),
        };
        let state = self
            .last_choice_model
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(2000, "no dataset in memory"))?;

        let (main_raw, options) = split_top_level_comma(rest);
        let (main_no_w, margin_weight_raw) = split_weight_clause(main_raw)?;
        let (main_s, qualifiers) = split_qualifiers(&main_no_w)?;

        // Parse options
        let mut at_raw_list: Vec<String> = Vec::new();
        let mut alt_opt_raw: Option<String> = None;
        let mut outcome_opt_raw: Option<String> = None;
        let mut dydx_vars: Vec<String> = Vec::new();
        let mut over_var_names: Vec<String> = Vec::new();
        let mut subpop_raw: Option<String> = None;
        let mut noesample = false;
        let mut noweights = false;
        let mut pred_stat = "pr".to_string();
        let mut nose = false;
        let mut post = false;
        let mut do_contrast = false;
        let mut at_contrast_op: Option<String> = None;
        let mut out_contrast_spec: Option<(String, Option<Vec<usize>>)> = None;
        let mut contrast_nowald = false;
        let mut level = self.level;

        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = cm_opt_paren(&opt, &["at"]) {
                at_raw_list.push(inner.to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["alternative", "alt"]) {
                alt_opt_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["outcome", "out"]) {
                outcome_opt_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["dydx"]) {
                dydx_vars.extend(inner.split_whitespace().map(|s| s.to_string()));
            } else if let Some(inner) = cm_opt_paren(&opt, &["over"]) {
                over_var_names.extend(inner.split_whitespace().map(|s| s.to_string()));
            } else if let Some(inner) = cm_opt_paren(&opt, &["subpop"]) {
                subpop_raw = Some(inner.trim().to_string());
            } else if let Some(inner) = cm_opt_paren(&opt, &["predict", "pred"]) {
                let p_low = inner.trim().to_ascii_lowercase();
                pred_stat = if p_low.is_empty() { "pr".to_string() } else { p_low };
            } else if let Some(inner) = cm_opt_paren(&opt, &["level", "l"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    if lv > 0.0 && lv < 100.0 {
                        level = lv;
                    }
                }
            } else if let Some(inner) = cm_opt_paren(&opt, &["contrast"]) {
                do_contrast = true;
                for sub in cm_opt_tokens(inner) {
                    let slow = sub.to_ascii_lowercase();
                    if let Some(ac) = cm_opt_paren(&sub, &["atcontrast", "at"]) {
                        at_contrast_op = Some(ac.trim().to_ascii_lowercase());
                    } else if let Some(oc) = cm_opt_paren(&sub, &["outcomecontrast", "outcome"]) {
                        out_contrast_spec = Some(cm_parse_outcome_contrast(oc.trim()));
                    } else if slow == "nowald" || slow == "now" {
                        contrast_nowald = true;
                    }
                }
            } else if low == "contrast" || low == "con" {
                do_contrast = true;
            } else if low == "noesample" || low == "noes" {
                noesample = true;
            } else if low == "noweights" || low == "noweight" || low == "nowe" {
                noweights = true;
            } else if low == "nose" {
                nose = true;
            } else if low == "post" {
                post = true;
            }
        }

        let n_alts = state.alts.len();
        let altvar_name = state.altvar_name.clone().unwrap_or_else(|| "alt".to_string());
        let _alt_col = state.altvar_col.unwrap_or_else(|| ds.column_index(&altvar_name).unwrap_or(0));

        // Build base evaluation row mask
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let n_rows = ds.rows.len();
        let eval_mask: Vec<bool> = if noesample {
            qual_mask.clone()
        } else {
            (0..n_rows)
                .map(|r| qual_mask[r] && state.sample_mask.get(r).copied().unwrap_or(false))
                .collect()
        };

        // Optional subpop mask (keeps full estimation N in header, reports Subpop. no. obs)
        let subpop_mask: Option<Vec<bool>> = if let Some(ref sp_raw) = subpop_raw {
            let trimmed = sp_raw.trim();
            let mut m = vec![false; n_rows];
            if let Some(cond) = trimmed.strip_prefix("if ").or_else(|| trimmed.strip_prefix("IF ")) {
                let cond_s = cond.trim();
                for (r, slot) in m.iter_mut().enumerate().take(n_rows) {
                    let env = self.row_env(ds, r);
                    *slot = evaluate(cond_s, &env)?.truthy();
                }
            } else {
                let sp_col = ds.column_index(trimmed)?;
                for (r, slot) in m.iter_mut().enumerate().take(n_rows) {
                    *slot = ds.rows[r][sp_col]
                        .as_number()
                        .map(|v| v.is_finite() && v != 0.0)
                        .unwrap_or(false);
                }
            }
            Some(m)
        } else {
            None
        };
        // Resolve effective weights (defaults to model estimation weights unless `noweights`)
        let (m_weight_col, m_is_fweight): (Option<usize>, bool) = if noweights {
            (None, false)
        } else if margin_weight_raw.is_some() {
            let ws = parse_cm_weight(ds, margin_weight_raw.as_ref())?.unwrap();
            (Some(ws.col), ws.kind == WeightKind::FWeight)
        } else if let Some(ref wexp) = state.wexp {
            let wvar = wexp.trim().strip_prefix('=').unwrap_or(wexp).trim();
            (
                ds.column_index(wvar).ok(),
                state.wtype.as_deref() == Some("fweight"),
            )
        } else {
            (None, false)
        };

        // Rebuild cases from current dataset (crucial for `noesample` and `expand`)
        let cm = CmSettings {
            caseid: state.caseid_name.clone(),
            altvar: state.altvar_name.clone(),
            panelvar: state.panelvar_name.clone(),
            timevar: state.timevar_name.clone(),
            panelaltid: None,
            noalternatives: false,
        };
        let rand_terms_slice: &[DesignTerm] = state
            .mix
            .as_ref()
            .map(|ms| ms.rand_terms.as_slice())
            .unwrap_or(&[]);
        let cases = build_choice_cases(
            ds,
            &cm,
            &eval_mask,
            state.depvar_col,
            &state.alts,
            &state.ind_terms,
            rand_terms_slice,
            &state.case_terms,
            state.offset_col,
            None,
            m_weight_col,
            false,
        )?;
        let n_header_obs: usize = if !noesample
            && qualifiers.condition.is_none()
            && qualifiers.in_range.is_none()
            && !noweights
            && margin_weight_raw.is_none()
        {
            state.n_obs
        } else if m_is_fweight {
            cases
                .iter()
                .map(|c| (c.weight.round() as usize) * c.rows.len())
                .sum()
        } else {
            cases.iter().map(|c| c.rows.len()).sum()
        };

        // Parse optional marginlist (at most one primary factor var in [CM] examples)
        let mut mvar_name: Option<String> = None;
        let mut mvar_col: Option<usize> = None;
        let mut mvar_op: Option<String> = None;
        let mut mvar_levels: Vec<f64> = Vec::new();
        let mut mvar_is_alt_spec = false;
        let main_toks: Vec<String> = main_s.split_whitespace().map(|s| s.to_string()).collect();
        if let Some(tok) = main_toks.first() {
            let (op, vn) = if let Some((o, v)) = tok.split_once('.') {
                let ol = o.to_ascii_lowercase();
                (if ol == "i" { None } else { Some(ol) }, v.to_string())
            } else {
                (None, tok.clone())
            };
            let col = ds.column_index(&vn)?;
            let mut lvls: Vec<f64> = Vec::new();
            for c in &cases {
                for &r in &c.rows {
                    if let Some(v) = ds.rows[r][col].as_number() {
                        if v.is_finite() && !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                            lvls.push(v);
                        }
                    }
                }
            }
            lvls.sort_by(|a, b| a.total_cmp(b));
            let in_ind = state.ind_terms.iter().any(|t| cm_term_uses_col(t, col));
            let in_rand = rand_terms_slice.iter().any(|t| cm_term_uses_col(t, col));
            mvar_is_alt_spec = in_ind || in_rand;
            if let Some(ref o) = op {
                if o.starts_with('r') || o.starts_with("ar") {
                    do_contrast = true;
                }
            }
            mvar_name = Some(vn);
            mvar_col = Some(col);
            mvar_op = op;
            mvar_levels = lvls;
        }

        // Parse alternative() distinguishing omitted vs simultaneous vs explicit subset
        enum CmAltOpt {
            Default,
            Simultaneous,
            Selected(Vec<usize>),
        }
        let alt_opt = match alt_opt_raw.as_deref() {
            None => CmAltOpt::Default,
            Some(s) if s.eq_ignore_ascii_case("simultaneous") || s.eq_ignore_ascii_case("simul") => {
                CmAltOpt::Simultaneous
            }
            Some(s) if s.eq_ignore_ascii_case("_all") || s == "*" => {
                CmAltOpt::Selected((0..n_alts).collect())
            }
            Some(s) => {
                if let Ok(idx) = parse_alt_value_to_idx(&state.alts, s) {
                    CmAltOpt::Selected(vec![idx])
                } else {
                    let mut picked = Vec::new();
                    for tok in cm_opt_tokens(s) {
                        let clean = tok.trim_matches('"');
                        picked.push(parse_alt_value_to_idx(&state.alts, clean)?);
                    }
                    if picked.is_empty() {
                        return Err(rc_err(198, format!("invalid alternative({s})")));
                    }
                    picked.sort_unstable();
                    picked.dedup();
                    CmAltOpt::Selected(picked)
                }
            }
        };

        // Parse outcome() and altsubpop
        let mut outcomes: Vec<usize> = (0..n_alts).collect();
        let mut altsubpop = false;
        if let Some(ref out_raw) = outcome_opt_raw {
            let (alist, oopts) = split_top_level_comma(out_raw);
            for oo in cm_opt_tokens(oopts) {
                if oo.eq_ignore_ascii_case("altsubpop") || oo.eq_ignore_ascii_case("altsub") {
                    altsubpop = true;
                }
            }
            let at = alist.trim();
            if !at.is_empty() && !at.eq_ignore_ascii_case("_all") && at != "*" {
                let mut picked = Vec::new();
                for tok in at.split_whitespace() {
                    picked.push(parse_alt_value_to_idx(&state.alts, tok)?);
                }
                // Preserve Stata sorted order of alternatives when multiple outcomes are specified
                picked.sort_unstable();
                picked.dedup();
                outcomes = picked;
            }
        }

        // Parse over()
        let mut over_col: Option<usize> = None;
        let mut over_name: Option<String> = None;
        let mut over_levels: Vec<f64> = Vec::new();
        if let Some(ovn) = over_var_names.first() {
            let oc = ds.column_index(ovn)?;
            let mut lvls: Vec<f64> = Vec::new();
            for c in &cases {
                if let Some(&r0) = c.rows.first() {
                    if let Some(v) = ds.rows[r0][oc].as_number() {
                        if v.is_finite() && !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                            lvls.push(v);
                        }
                    }
                }
            }
            lvls.sort_by(|a, b| a.total_cmp(b));
            over_col = Some(oc);
            over_name = Some(ovn.clone());
            over_levels = lvls;
        }
        let n_over = if over_col.is_some() { over_levels.len() } else { 1 };

        // Parse at() scenarios
        let mut at_scenarios: Vec<Vec<CmAtItem>> = Vec::new();
        let mut at_var_names: Vec<String> = Vec::new();
        for raw in &at_raw_list {
            let items = cm_parse_at_items(raw)?;
            // Expand Cartesian product of numlists within this single at()
            let mut combos: Vec<Vec<CmAtItem>> = vec![Vec::new()];
            for item in items {
                match item {
                    CmAtItemRaw::Gen { var, expr } => {
                        let col = ds.column_index(&var)?;
                        if !at_var_names.iter().any(|v| v.eq_ignore_ascii_case(&var)) {
                            at_var_names.push(var.clone());
                        }
                        let mut gen_vals = Vec::with_capacity(n_rows);
                        for r in 0..n_rows {
                            let env = self.row_env(ds, r);
                            let v = evaluate(&expr, &env).ok().and_then(|c| c.as_number());
                            gen_vals.push(v);
                        }
                        for comb in &mut combos {
                            comb.push(CmAtItem::Gen { col, vals: gen_vals.clone() });
                        }
                    }
                    CmAtItemRaw::Vals { var, vals } => {
                        let col = ds.column_index(&var)?;
                        if !at_var_names.iter().any(|v| v.eq_ignore_ascii_case(&var)) {
                            at_var_names.push(var.clone());
                        }
                        let mut next = Vec::with_capacity(combos.len() * vals.len());
                        for comb in &combos {
                            for &v in &vals {
                                let mut c2 = comb.clone();
                                c2.push(CmAtItem::Const { col, val: v });
                                next.push(c2);
                            }
                        }
                        combos = next;
                    }
                }
            }
            at_scenarios.extend(combos);
        }
        let has_at = !at_scenarios.is_empty();
        if at_scenarios.is_empty() {
            at_scenarios.push(Vec::new());
        }
        let n_scen = at_scenarios.len();

        // Determine dydx() targets (supports casevars, multiple vars, and factor discrete differences)
        let is_dydx = !dydx_vars.is_empty();
        let mut dydx_targets: Vec<CmDydxTarget> = Vec::new();
        if is_dydx {
            let mut expanded_dv: Vec<String> = Vec::new();
            for dv in &dydx_vars {
                if dv == "*" || dv.eq_ignore_ascii_case("_all") {
                    for tok in &state.ind_tokens {
                        if !expanded_dv.contains(tok) {
                            expanded_dv.push(tok.clone());
                        }
                    }
                    for tok in &state.case_tokens {
                        if !expanded_dv.contains(tok) {
                            expanded_dv.push(tok.clone());
                        }
                    }
                } else {
                    expanded_dv.push(dv.clone());
                }
            }
            for dv in &expanded_dv {
                let (force_disc, force_cont, vn) = if let Some(rest_v) = dv.strip_prefix("i.").or_else(|| dv.strip_prefix("I.")) {
                    (true, false, rest_v.to_string())
                } else if let Some(rest_v) = dv.strip_prefix("c.").or_else(|| dv.strip_prefix("C.")) {
                    (false, true, rest_v.to_string())
                } else {
                    (false, false, dv.clone())
                };
                let col = ds.column_index(&vn)?;
                let in_alt = state.ind_terms.iter().any(|t| cm_term_uses_col(t, col))
                    || rand_terms_slice.iter().any(|t| cm_term_uses_col(t, col));
                let in_case = state.case_terms.iter().any(|t| cm_term_uses_col(t, col));
                let has_ind = state.ind_terms.iter().chain(rand_terms_slice.iter()).chain(state.case_terms.iter())
                    .any(|t| cm_term_uses_col_as_indicator(t, col));
                let has_cont = state.ind_terms.iter().chain(rand_terms_slice.iter()).chain(state.case_terms.iter())
                    .any(|t| cm_term_uses_col_as_continuous(t, col));
                let treat_discrete = force_disc || (!force_cont && has_ind && !has_cont);
                if treat_discrete {
                    let mut lvls: Vec<f64> = Vec::new();
                    for c in &cases {
                        for &r in &c.rows {
                            if let Some(v) = ds.rows[r][col].as_number() {
                                if v.is_finite() && !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                    lvls.push(v);
                                }
                            }
                        }
                    }
                    lvls.sort_by(|a, b| a.total_cmp(b));
                    if lvls.len() >= 2 {
                        let mut model_levels: Vec<f64> = Vec::new();
                        for t in state.ind_terms.iter().chain(rand_terms_slice.iter()).chain(state.case_terms.iter()) {
                            cm_collect_indicator_levels(t, col, &mut model_levels);
                        }
                        let base_val = lvls
                            .iter()
                            .copied()
                            .find(|lv| !model_levels.iter().any(|ml| (ml - lv).abs() < 1e-12))
                            .unwrap_or(lvls[0]);
                        for &lv in &lvls {
                            if (lv - base_val).abs() < 1e-12 {
                                continue;
                            }
                            let lv_s = if lv.fract() == 0.0 { format!("{}", lv as i64) } else { format!("{lv}") };
                            dydx_targets.push(CmDydxTarget::Discrete {
                                col,
                                base_val,
                                level_val: lv,
                                label: format!("{lv_s}.{vn}"),
                                in_alt,
                                in_case,
                            });
                        }
                    } else {
                        dydx_targets.push(CmDydxTarget::Continuous {
                            col,
                            name: vn,
                            in_alt,
                            in_case,
                        });
                    }
                } else {
                    dydx_targets.push(CmDydxTarget::Continuous {
                        col,
                        name: vn,
                        in_alt,
                        in_case,
                    });
                }
            }
        }
        let n_dydx = if is_dydx { dydx_targets.len().max(1) } else { 1 };
        let show_dydx_label = is_dydx
            && (dydx_targets.len() > 1
                || matches!(dydx_targets.first(), Some(CmDydxTarget::Discrete { .. })));

        // Determine alt iteration axis per dydx target (or single slice when not dydx)
        let at_has_alt_spec = at_scenarios.iter().any(|scen| {
            scen.iter().any(|item| {
                let c = item.col();
                state.ind_terms.iter().any(|t| cm_term_uses_col(t, c))
                    || rand_terms_slice.iter().any(|t| cm_term_uses_col(t, c))
            })
        });
        let mut alt_iters_by_d: Vec<Vec<Option<usize>>> = Vec::with_capacity(n_dydx);
        let mut slice_has_alt_vec: Vec<bool> = Vec::with_capacity(n_dydx);
        for d_idx in 0..n_dydx {
            let dydx_is_alt_spec = is_dydx
                && dydx_targets
                    .get(d_idx)
                    .is_some_and(|dt| dt.in_alt() && !dt.in_case());
            let slice_has_alt = (mvar_col.is_some() && mvar_is_alt_spec) || at_has_alt_spec || dydx_is_alt_spec;
            let alt_iter_d: Vec<Option<usize>> = if !slice_has_alt {
                vec![None]
            } else {
                match &alt_opt {
                    CmAltOpt::Default => (0..n_alts).map(Some).collect(),
                    CmAltOpt::Simultaneous => vec![None],
                    CmAltOpt::Selected(v) => v.iter().copied().map(Some).collect(),
                }
            };
            slice_has_alt_vec.push(slice_has_alt);
            alt_iters_by_d.push(alt_iter_d);
        }
        let any_slice_has_alt = slice_has_alt_vec.iter().any(|&b| b);
        let single_explicit_alt: Option<usize> = match &alt_opt {
            CmAltOpt::Selected(v) if v.len() == 1 && any_slice_has_alt => Some(v[0]),
            _ => None,
        };
        let n_mlvl = if mvar_col.is_some() { mvar_levels.len() } else { 1 };
        let n_out = outcomes.len();

        // Precompute subpop/over membership per case
        let case_in_subpop: Vec<bool> = cases
            .iter()
            .map(|c| match &subpop_mask {
                None => true,
                Some(sm) => c.rows.first().map(|&r| sm[r]).unwrap_or(false),
            })
            .collect();
        let subpop_n_obs: Option<usize> = subpop_mask.as_ref().map(|_| {
            cases
                .iter()
                .enumerate()
                .filter(|&(ci, _)| case_in_subpop[ci])
                .map(|(_, c)| {
                    if m_is_fweight {
                        (c.weight.round() as usize) * c.rows.len()
                    } else {
                        c.rows.len()
                    }
                })
                .sum()
        });
        let case_over_idx: Vec<Option<usize>> = cases
            .iter()
            .map(|c| match over_col {
                None => Some(0),
                Some(oc) => {
                    let v = c.rows.first().and_then(|&r| ds.rows[r][oc].as_number())?;
                    over_levels.iter().position(|&lv| (lv - v).abs() < 1e-12)
                }
            })
            .collect();

        // Build ordered margin cell descriptors: (dydx_idx, outcome_pos, alt_iter_pos, scen_idx, mlvl_pos, over_pos)
        let total_cells: usize = alt_iters_by_d.iter().map(|v| v.len()).sum::<usize>() * n_out * n_scen * n_mlvl * n_over;
        let mut cells: Vec<CmMarginCell> = Vec::with_capacity(total_cells);
        for d_idx in 0..n_dydx {
            let alt_iter_d = &alt_iters_by_d[d_idx];
            for o_pos in 0..n_out {
                let o_alt = outcomes[o_pos];
                for (ai_pos, &alt_target) in alt_iter_d.iter().enumerate() {
                    for s_idx in 0..n_scen {
                        for lv_pos in 0..n_mlvl {
                            for ov_pos in 0..n_over {
                                let mut n_cases_ov = 0usize;
                                let mut n_present = 0usize;
                                for (ci, c) in cases.iter().enumerate() {
                                    if !case_in_subpop[ci] || case_over_idx[ci] != Some(ov_pos) {
                                        continue;
                                    }
                                    n_cases_ov += 1;
                                    if c.alt_indices.contains(&o_alt) {
                                        n_present += 1;
                                    }
                                }
                                let estimable = n_cases_ov > 0 && n_present > 0;
                                cells.push(CmMarginCell {
                                    d_idx,
                                    o_pos,
                                    o_alt,
                                    ai_pos,
                                    alt_target,
                                    s_idx,
                                    lv_pos,
                                    ov_pos,
                                    estimable,
                                });
                            }
                        }
                    }
                }
            }
        }
        let m_len = cells.len();

        // Precompute simulation artifacts once (fixed draws across Jacobian perturbations)
        let eta_draws_opt: Option<Vec<Vec<f64>>> = state
            .mix
            .as_ref()
            .map(|ms| precompute_mix_eta_draws(&ms.draws, &ms.groups, ms.rand_terms.len()));
        let probit_draw_dim = state.alts.len().saturating_sub(2);
        let probit_draws_opt: Option<Vec<Vec<f64>>> = state.probit.as_ref().map(|ps| {
            generate_probit_case_draws(
                cases.len(),
                probit_draw_dim,
                ps.int_points,
                ps.int_method,
                ps.int_burn,
                ps.int_seed,
            )
        });

        // Precompute overridden design vectors per (ai_pos, s_idx, lv_pos) to make Jacobian super fast
        let k_ind = state.ind_terms.len();
        let k_rand = rand_terms_slice.len();
        let k_case = state.case_terms.len();
        let eval_margins_for_theta = |th: &[f64], allow_par: bool| -> Vec<f64> {
            let cov_mat_opt = state.probit.as_ref().map(|ps| {
                build_probit_cov_matrix(
                    &ps.cov_spec,
                    n_alts,
                    ps.base_idx,
                    ps.scale_idx,
                    &th[ps.cov_param_start..],
                )
            });
            let mut out = vec![f64::NAN; m_len];
            // Group cells by (d_idx, ai_pos, s_idx, lv_pos) so each case probability vector is computed ONCE
            let mut by_cfg: BTreeMap<(usize, usize, usize, usize), Vec<usize>> = BTreeMap::new();
            for (mi, mc) in cells.iter().enumerate() {
                if mc.estimable {
                    by_cfg.entry((mc.d_idx, mc.ai_pos, mc.s_idx, mc.lv_pos)).or_default().push(mi);
                }
            }
            for ((d_idx, ai_pos, s_idx, lv_pos), cell_idxs) in by_cfg {
                let alt_target = alt_iters_by_d[d_idx][ai_pos];
                let scen_items = &at_scenarios[s_idx];
                let mvar_ov = mvar_col.map(|col| (col, mvar_levels[lv_pos]));
                let dydx_target = if is_dydx { dydx_targets.get(d_idx) } else { None };

                // Evaluate per-case outcome probability vector (length n_alts)
                let eval_case_probs = |ci: usize, delta_ov: Option<(usize, CmOvOp, bool, bool)>| -> Vec<f64> {
                    let c = &cases[ci];
                    let m_c = c.rows.len();
                    let mut x_ind = Vec::with_capacity(m_c);
                    let mut x_rand = Vec::with_capacity(m_c);
                    let mut z_case = vec![0.0; k_case];
                    let first_r = c.rows[0];
                    // Case-level overrides (const/gen from at() + case-specific mvar + case-specific dydx)
                    let mut case_ovs: Vec<(usize, f64)> = Vec::new();
                    for item in scen_items {
                        if let Some(v) = item.val_at(first_r) {
                            let is_alt_col = state.ind_terms.iter().any(|t| cm_term_uses_col(t, item.col()))
                                || rand_terms_slice.iter().any(|t| cm_term_uses_col(t, item.col()));
                            if !is_alt_col || alt_target.is_none() {
                                cm_set_ov(&mut case_ovs, item.col(), v);
                            }
                        }
                    }
                    if let Some((mc_col, mv)) = mvar_ov {
                        if !mvar_is_alt_spec || alt_target.is_none() {
                            cm_set_ov(&mut case_ovs, mc_col, mv);
                        }
                    }
                    if let Some((dc, op, _, in_case)) = delta_ov {
                        if in_case {
                            let new_v = match op {
                                CmOvOp::Add(dv) => cm_get_ov(&case_ovs, dc)
                                    .or_else(|| ds.rows[first_r][dc].as_number())
                                    .unwrap_or(0.0) + dv,
                                CmOvOp::Set(sv) => sv,
                            };
                            cm_set_ov(&mut case_ovs, dc, new_v);
                        }
                    }
                    for j in 0..k_case {
                        z_case[j] = cm_eval_term_ov(&state.case_terms[j], &ds.rows[first_r], &case_ovs)
                            .unwrap_or(c.z_case[j]);
                    }
                    for pos in 0..m_c {
                        let r = c.rows[pos];
                        let row_aidx = c.alt_indices[pos];
                        let apply_alt = alt_target.is_none() || alt_target == Some(row_aidx);
                        let mut row_ovs = case_ovs.clone();
                        if apply_alt {
                            for item in scen_items {
                                if let Some(v) = item.val_at(r) {
                                    cm_set_ov(&mut row_ovs, item.col(), v);
                                }
                            }
                            if let Some((mc_col, mv)) = mvar_ov {
                                if mvar_is_alt_spec {
                                    cm_set_ov(&mut row_ovs, mc_col, mv);
                                }
                            }
                            if let Some((dc, op, in_alt, _)) = delta_ov {
                                if in_alt {
                                    let new_v = match op {
                                        CmOvOp::Add(dv) => cm_get_ov(&row_ovs, dc)
                                            .or_else(|| ds.rows[r][dc].as_number())
                                            .unwrap_or(0.0) + dv,
                                        CmOvOp::Set(sv) => sv,
                                    };
                                    cm_set_ov(&mut row_ovs, dc, new_v);
                                }
                            }
                        }
                        if row_ovs.is_empty() {
                            x_ind.push(c.x_ind[pos].clone());
                            if k_rand > 0 {
                                x_rand.push(c.x_rand[pos].clone());
                            }
                        } else {
                            let mut xi = Vec::with_capacity(k_ind);
                            for j in 0..k_ind {
                                xi.push(cm_eval_term_ov(&state.ind_terms[j], &ds.rows[r], &row_ovs)
                                    .unwrap_or(c.x_ind[pos][j]));
                            }
                            x_ind.push(xi);
                            if k_rand > 0 {
                                let mut xr = Vec::with_capacity(k_rand);
                                for j in 0..k_rand {
                                    xr.push(cm_eval_term_ov(&rand_terms_slice[j], &ds.rows[r], &row_ovs)
                                        .unwrap_or(c.x_rand[pos][j]));
                                }
                                x_rand.push(xr);
                            }
                        }
                    }
                    let cc = ChoiceCase {
                        case_key: c.case_key.clone(),
                        rows: c.rows.clone(),
                        alt_indices: c.alt_indices.clone(),
                        chosen_pos: c.chosen_pos,
                        x_ind,
                        x_rand,
                        z_case,
                        offsets: c.offsets.clone(),
                        weight: c.weight,
                        cluster_key: None,
                        panel_key: None,
                    };
                    let mut probs = vec![f64::NAN; n_alts];
                    match state.kind {
                        ChoiceModelKind::CmClogit => {
                            let etas: Vec<f64> = (0..m_c)
                                .map(|a| {
                                    crate::choice::case_alt_eta(
                                        &cc.x_ind[a], &cc.z_case, cc.alt_indices[a], state.base_idx,
                                        cc.offsets[a], th, k_ind, k_case, state.noconstant,
                                    )
                                })
                                .collect();
                            if pred_stat == "xb" {
                                for a in 0..m_c {
                                    probs[cc.alt_indices[a]] = etas[a];
                                }
                            } else {
                                let lse = crate::choice::log_sum_exp(&etas);
                                for a in 0..m_c {
                                    probs[cc.alt_indices[a]] = (etas[a] - lse).exp();
                                }
                            }
                        }
                        ChoiceModelKind::CmMixlogit | ChoiceModelKind::CmXtMixlogit => {
                            let ms = state.mix.as_ref().unwrap();
                            let eta_draws = eta_draws_opt.as_ref().unwrap();
                            let (pr_v, xb_v) = eval_mixlogit_case_probs(
                                &cc, th, k_ind, k_rand, k_case, n_alts, state.base_idx,
                                state.noconstant, &ms.groups, eta_draws,
                            );
                            for a in 0..m_c {
                                probs[cc.alt_indices[a]] = if pred_stat == "xb" { xb_v[a] } else { pr_v[a] };
                            }
                        }
                        ChoiceModelKind::CmMprobit | ChoiceModelKind::CmRoprobit => {
                            let ps = state.probit.as_ref().unwrap();
                            let cov_mat = cov_mat_opt.as_ref().unwrap();
                            let cd = &probit_draws_opt.as_ref().unwrap()[ci];
                            for a in 0..m_c {
                                let aidx = cc.alt_indices[a];
                                probs[aidx] = if pred_stat == "xb" {
                                    crate::choice::case_alt_eta(
                                        &cc.x_ind[a], &cc.z_case, aidx, state.base_idx,
                                        cc.offsets[a], th, k_ind, k_case, state.noconstant,
                                    )
                                } else {
                                    eval_mprobit_choice_prob(
                                        &cc, a, th, k_ind, k_case, n_alts, state.base_idx,
                                        state.noconstant, cov_mat, ps.structural,
                                        cd, probit_draw_dim, ps.int_points, ps.antithetics, None,
                                    )
                                };
                            }
                        }
                        _ => {}
                    }
                    probs
                };

                let eval_one_case = |ci: usize| -> Vec<f64> {
                    match dydx_target {
                        Some(&CmDydxTarget::Continuous { col: dc, in_alt, in_case, .. }) => {
                            let scale_h = 1e-5 * (1.0 + cases[ci].rows.iter()
                                .filter_map(|&r| ds.rows[r][dc].as_number())
                                .map(f64::abs)
                                .fold(0.0_f64, f64::max));
                            let pp = eval_case_probs(ci, Some((dc, CmOvOp::Add(scale_h), in_alt, in_case)));
                            let pm = eval_case_probs(ci, Some((dc, CmOvOp::Add(-scale_h), in_alt, in_case)));
                            (0..n_alts)
                                .map(|a| {
                                    if pp[a].is_finite() && pm[a].is_finite() {
                                        (pp[a] - pm[a]) / (2.0 * scale_h)
                                    } else {
                                        f64::NAN
                                    }
                                })
                                .collect()
                        }
                        Some(&CmDydxTarget::Discrete { col: dc, base_val, level_val, in_alt, in_case, .. }) => {
                            let p1 = eval_case_probs(ci, Some((dc, CmOvOp::Set(level_val), in_alt, in_case)));
                            let p0 = eval_case_probs(ci, Some((dc, CmOvOp::Set(base_val), in_alt, in_case)));
                            (0..n_alts)
                                .map(|a| {
                                    if p1[a].is_finite() && p0[a].is_finite() {
                                        p1[a] - p0[a]
                                    } else {
                                        f64::NAN
                                    }
                                })
                                .collect()
                        }
                        None => eval_case_probs(ci, None),
                    }
                };

                // Parallelize across cases for probit/mixlogit when allowed and large enough
                let n_cases = cases.len();
                let active_idxs: Vec<usize> = (0..n_cases).filter(|&ci| case_in_subpop[ci]).collect();
                let case_probs: Vec<(usize, Vec<f64>)> = if allow_par && matches!(
                    state.kind,
                    ChoiceModelKind::CmMprobit | ChoiceModelKind::CmRoprobit | ChoiceModelKind::CmMixlogit | ChoiceModelKind::CmXtMixlogit
                ) && active_idxs.len() >= 32
                {
                    let n_threads = std::thread::available_parallelism()
                        .map(|n| n.get())
                        .unwrap_or(1)
                        .min(8)
                        .min(active_idxs.len());
                    let chunk = active_idxs.len().div_ceil(n_threads);
                    std::thread::scope(|s| {
                        let mut handles = Vec::with_capacity(n_threads);
                        for t in 0..n_threads {
                            let st = t * chunk;
                            if st >= active_idxs.len() {
                                break;
                            }
                            let en = (st + chunk).min(active_idxs.len());
                            let slice = &active_idxs[st..en];
                            handles.push(s.spawn(move || {
                                slice.iter().map(|&ci| (ci, eval_one_case(ci))).collect::<Vec<_>>()
                            }));
                        }
                        let mut all = Vec::with_capacity(active_idxs.len());
                        for h in handles {
                            all.extend(h.join().unwrap_or_default());
                        }
                        all
                    })
                } else {
                    active_idxs.iter().map(|&ci| (ci, eval_one_case(ci))).collect()
                };

                // Aggregate requested (outcome, over) cells (weighted by case weight)
                for &mi in &cell_idxs {
                    let mc = &cells[mi];
                    let mut sum = 0.0;
                    let mut w_sum = 0.0;
                    for (ci, pv) in &case_probs {
                        if case_over_idx[*ci] != Some(mc.ov_pos) {
                            continue;
                        }
                        let w = cases[*ci].weight;
                        let val = pv[mc.o_alt];
                        if val.is_finite() {
                            sum += w * val;
                            w_sum += w;
                        } else if !altsubpop && pred_stat != "xb" {
                            // Absent alternative contributes 0 probability unless altsubpop
                            w_sum += w;
                        }
                    }
                    if w_sum > 0.0 {
                        out[mi] = sum / w_sum;
                    }
                }
            }
            out
        };

        let m_vals = eval_margins_for_theta(&state.theta, true);
        let p_theta = state.theta.len();
        let mut m_vcov = vec![vec![0.0; m_len]; m_len];
        if !nose {
            let mut jac = vec![vec![0.0; p_theta]; m_len];
            let n_evals = 2 * p_theta;
            let n_threads = if matches!(
                state.kind,
                ChoiceModelKind::CmMprobit | ChoiceModelKind::CmRoprobit | ChoiceModelKind::CmMixlogit | ChoiceModelKind::CmXtMixlogit
            ) && n_evals > 1
            {
                std::thread::available_parallelism()
                    .map(|n| n.get())
                    .unwrap_or(1)
                    .min(8)
                    .min(n_evals)
            } else {
                1
            };
            let pert_results: Vec<Vec<f64>> = if n_threads <= 1 {
                let mut th_p = state.theta.clone();
                (0..n_evals)
                    .map(|idx| {
                        let j = idx / 2;
                        let h = 1e-5 * (1.0 + state.theta[j].abs());
                        th_p[j] = if idx % 2 == 0 { state.theta[j] + h } else { state.theta[j] - h };
                        let r = eval_margins_for_theta(&th_p, false);
                        th_p[j] = state.theta[j];
                        r
                    })
                    .collect()
            } else {
                let chunk = n_evals.div_ceil(n_threads);
                std::thread::scope(|s| {
                    let mut handles = Vec::with_capacity(n_threads);
                    for t in 0..n_threads {
                        let st = t * chunk;
                        if st >= n_evals {
                            break;
                        }
                        let en = (st + chunk).min(n_evals);
                        let base_th = &state.theta;
                        let eval_fn = &eval_margins_for_theta;
                        handles.push(s.spawn(move || {
                            let mut th_p = base_th.clone();
                            let mut out = Vec::with_capacity(en - st);
                            for idx in st..en {
                                let j = idx / 2;
                                let h = 1e-5 * (1.0 + base_th[j].abs());
                                th_p[j] = if idx % 2 == 0 { base_th[j] + h } else { base_th[j] - h };
                                out.push(eval_fn(&th_p, false));
                                th_p[j] = base_th[j];
                            }
                            out
                        }));
                    }
                    let mut all = Vec::with_capacity(n_evals);
                    for h in handles {
                        all.extend(h.join().unwrap_or_default());
                    }
                    all
                })
            };
            for j in 0..p_theta {
                let h = 1e-5 * (1.0 + state.theta[j].abs());
                let fp = &pert_results[2 * j];
                let fm = &pert_results[2 * j + 1];
                for i in 0..m_len {
                    if fp[i].is_finite() && fm[i].is_finite() {
                        jac[i][j] = (fp[i] - fm[i]) / (2.0 * h);
                    }
                }
            }
            // V_m = J * V * J'
            let mut jv = vec![vec![0.0; p_theta]; m_len];
            for i in 0..m_len {
                for k in 0..p_theta {
                    let jik = jac[i][k];
                    if jik == 0.0 {
                        continue;
                    }
                    for j in 0..p_theta {
                        jv[i][j] += jik * state.vcov[k][j];
                    }
                }
            }
            for i in 0..m_len {
                for j in i..m_len {
                    let mut s = 0.0;
                    for k in 0..p_theta {
                        s += jv[i][k] * jac[j][k];
                    }
                    m_vcov[i][j] = s;
                    m_vcov[j][i] = s;
                }
            }
        }

        let crit = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));

        // Build Stata column stripes (used for e(b)/e(V) when `, post` and for `r(L)` col names)
        let alt_code_str = |aidx: usize| -> String {
            state.alts[aidx]
                .numeric_val
                .map(|v| if v.fract() == 0.0 { format!("{}", v as i64) } else { format!("{v}") })
                .unwrap_or_else(|| format!("{}", aidx + 1))
        };
        let post_stripes: Vec<String> = cells
            .iter()
            .map(|mc| {
                let n_alt_d = alt_iters_by_d[mc.d_idx].len();
                let mut parts = Vec::new();
                if show_dydx_label {
                    if let Some(dt) = dydx_targets.get(mc.d_idx) {
                        parts.push(dt.stripe_label().to_string());
                    }
                }
                if n_out > 1 || n_alt_d > 1 || mvar_is_alt_spec {
                    parts.push(format!("{}._outcome", alt_code_str(mc.o_alt)));
                }
                if n_alt_d > 1 || (single_explicit_alt.is_some() && mvar_col.is_some() && mvar_is_alt_spec) {
                    if let Some(at_a) = mc.alt_target {
                        parts.push(format!("{}.{altvar_name}", alt_code_str(at_a)));
                    }
                }
                if let Some(ref mvn) = mvar_name {
                    let lv = mvar_levels[mc.lv_pos];
                    let ls = if lv.fract() == 0.0 { format!("{}", lv as i64) } else { format!("{lv}") };
                    parts.push(format!("{ls}.{mvn}"));
                }
                if has_at && n_scen > 1 {
                    parts.push(format!("{}._at", mc.s_idx + 1));
                }
                if let Some(ref ovn) = over_name {
                    let lv = over_levels[mc.ov_pos];
                    let ls = if lv.fract() == 0.0 { format!("{}", lv as i64) } else { format!("{lv}") };
                    parts.push(format!("{ls}.{ovn}"));
                }
                if parts.is_empty() {
                    format!("{}._outcome", alt_code_str(mc.o_alt))
                } else {
                    parts.join("#")
                }
            })
            .collect();

        // Build readable display labels matching Stata `[CM] margins` output
        let over_lbl = |ov_pos: usize| -> String {
            if let Some(oc) = over_col {
                cell_display_label(ds, oc, &Cell::Number(over_levels[ov_pos]))
            } else {
                String::new()
            }
        };
        let mvar_lbl = |lv_pos: usize| -> String {
            if let Some(mc_col) = mvar_col {
                cell_display_label(ds, mc_col, &Cell::Number(mvar_levels[lv_pos]))
            } else {
                String::new()
            }
        };
        let disp_labels: Vec<String> = cells
            .iter()
            .map(|mc| {
                let n_alt_d = alt_iters_by_d[mc.d_idx].len();
                let mut parts = Vec::new();
                if show_dydx_label {
                    if let Some(dt) = dydx_targets.get(mc.d_idx) {
                        parts.push(dt.stripe_label().to_string());
                    }
                }
                if n_out > 1 || n_alt_d > 1 || (single_explicit_alt.is_some() && !is_dydx && mvar_col.is_none()) || (!has_at && mvar_col.is_none()) {
                    parts.push(state.alts[mc.o_alt].label.clone());
                }
                if n_alt_d > 1 {
                    if let Some(at_a) = mc.alt_target {
                        parts.push(state.alts[at_a].label.clone());
                    }
                }
                if mvar_col.is_some() {
                    parts.push(mvar_lbl(mc.lv_pos));
                }
                if n_scen > 1 {
                    parts.push(format!("{}", mc.s_idx + 1));
                }
                if over_col.is_some() {
                    parts.push(over_lbl(mc.ov_pos));
                }
                if parts.is_empty() {
                    state.alts[mc.o_alt].label.clone()
                } else {
                    parts.join("#")
                }
            })
            .collect();

        // Build r(at) matrix if any constant at() values exist
        let r_at_mat: Option<StataMatrix> = if has_at && !at_var_names.is_empty() {
            let nc = at_var_names.len();
            let mut data = vec![f64::NAN; n_scen * nc];
            for (si, scen) in at_scenarios.iter().enumerate() {
                for item in scen {
                    if let CmAtItem::Const { col, val } = item {
                        let vn = &ds.variables[*col].name;
                        if let Some(ci) = at_var_names.iter().position(|x| x.eq_ignore_ascii_case(vn)) {
                            data[si * nc + ci] = *val;
                        }
                    }
                }
            }
            if data.iter().any(|v| v.is_finite()) {
                Some(StataMatrix {
                    rows: n_scen,
                    cols: nc,
                    data,
                    row_names: (1..=n_scen).map(|i| format!("{i}._at")).collect(),
                    col_names: at_var_names.clone(),
                    row_eqs: vec![String::new(); n_scen],
                    col_eqs: vec![String::new(); nc],
                })
            } else {
                None
            }
        } else {
            None
        };

        // Helper closure to store common CM alt metadata into r() or e()
        let insert_alt_meta = |map: &mut HashMap<String, Cell>, mats: &mut HashMap<String, StataMatrix>| {
            map.insert("k_alt".to_string(), Cell::Number(n_alts as f64));
            map.insert("altvar".to_string(), Cell::String(altvar_name.clone()));
            for (i, alt) in state.alts.iter().enumerate() {
                map.insert(format!("alt{}", i + 1), Cell::String(alt.label.clone()));
            }
            let altvals: Vec<f64> = state
                .alts
                .iter()
                .enumerate()
                .map(|(i, a)| a.numeric_val.unwrap_or((i + 1) as f64))
                .collect();
            mats.insert(
                "altvals".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: n_alts,
                    data: altvals,
                    row_names: vec!["r1".to_string()],
                    col_names: (1..=n_alts).map(|i| format!("c{i}")).collect(),
                    row_eqs: vec![String::new()],
                    col_eqs: vec![String::new(); n_alts],
                },
            );
        };

        let expr_label = match pred_stat.as_str() {
            "xb" => "Linear prediction, predict(xb)".to_string(),
            "pr1" => format!("Pr({altvar_name}=1), predict(pr1)"),
            _ => format!("Pr({altvar_name}), predict()"),
        };

        // Contrast path
        if do_contrast {
            let mut l_rows: Vec<Vec<f64>> = Vec::new();
            let mut c_labels: Vec<String> = Vec::new();
            let mut c_row_names: Vec<String> = Vec::new();
            // Groupings for Wald table: (group_label, row_indices_into_l_rows)
            let mut wald_groups: Vec<(String, Vec<usize>)> = Vec::new();

            let cell_lookup = |d_idx: usize, o_pos: usize, ai_pos: usize, s_idx: usize, lv_pos: usize, ov_pos: usize| -> Option<usize> {
                cells.iter().position(|mc| {
                    mc.d_idx == d_idx
                        && mc.o_pos == o_pos
                        && mc.ai_pos == ai_pos
                        && mc.s_idx == s_idx
                        && mc.lv_pos == lv_pos
                        && mc.ov_pos == ov_pos
                })
            };

            let lvl_is_ar = mvar_op.as_deref().is_some_and(|o| o.starts_with("ar"));
            let at_is_ar = at_contrast_op.as_deref().is_some_and(|o| o.starts_with("ar"));

            if let Some((_, ref out_subset_opt)) = out_contrast_spec {
                // Outcome contrast (optionally crossed with marginlist level contrast)
                let o_idxs: Vec<usize> = match out_subset_opt {
                    Some(sub) => sub
                        .iter()
                        .filter_map(|&code1| outcomes.iter().position(|&oi| {
                            let num = state.alts[oi].numeric_val.unwrap_or((oi + 1) as f64) as usize;
                            num == code1
                        }))
                        .collect(),
                    None => (0..n_out).collect(),
                };
                if o_idxs.len() >= 2 {
                    let o_ref = o_idxs[0];
                    let ref_lbl = &state.alts[outcomes[o_ref]].label;
                    for d_idx in 0..n_dydx {
                        let alt_iter_d = &alt_iters_by_d[d_idx];
                        let n_alt_d = alt_iter_d.len();
                        let d_pref = if show_dydx_label {
                            dydx_targets.get(d_idx).map(|dt| format!("{} ", dt.stripe_label())).unwrap_or_default()
                        } else {
                            String::new()
                        };
                        for &o_pos in &o_idxs[1..] {
                            let o_lbl = &state.alts[outcomes[o_pos]].label;
                            let oc_name = format!("{d_pref}({o_lbl} vs {ref_lbl})");
                            for ai_pos in 0..n_alt_d {
                                let alt_lbl = alt_iter_d[ai_pos]
                                    .map(|a| state.alts[a].label.clone())
                                    .unwrap_or_default();
                                for s_idx in 0..n_scen {
                                    for ov_pos in 0..n_over {
                                        let mut grp_idxs = Vec::new();
                                        if n_mlvl >= 2 {
                                            for lv_pos in 1..n_mlvl {
                                                let lv_ref = if lvl_is_ar { lv_pos - 1 } else { 0 };
                                                if let (Some(i11), Some(i10), Some(i01), Some(i00)) = (
                                                    cell_lookup(d_idx, o_pos, ai_pos, s_idx, lv_pos, ov_pos),
                                                    cell_lookup(d_idx, o_pos, ai_pos, s_idx, lv_ref, ov_pos),
                                                    cell_lookup(d_idx, o_ref, ai_pos, s_idx, lv_pos, ov_pos),
                                                    cell_lookup(d_idx, o_ref, ai_pos, s_idx, lv_ref, ov_pos),
                                                ) {
                                                    let mut row = vec![0.0; m_len];
                                                    row[i11] += 1.0;
                                                    row[i10] -= 1.0;
                                                    row[i01] -= 1.0;
                                                    row[i00] += 1.0;
                                                    let ridx = l_rows.len();
                                                    l_rows.push(row);
                                                    let lv_s = format!("({} vs {})", lv_pos + 1, lv_ref + 1);
                                                    let lbl = if n_alt_d > 1 {
                                                        format!("{oc_name} {lv_s} {alt_lbl}")
                                                    } else {
                                                        format!("{oc_name} {lv_s}")
                                                    };
                                                    c_labels.push(lbl.clone());
                                                    c_row_names.push(lbl);
                                                    grp_idxs.push(ridx);
                                                }
                                            }
                                        } else if let (Some(i1), Some(i0)) = (
                                            cell_lookup(d_idx, o_pos, ai_pos, s_idx, 0, ov_pos),
                                            cell_lookup(d_idx, o_ref, ai_pos, s_idx, 0, ov_pos),
                                        ) {
                                            let mut row = vec![0.0; m_len];
                                            row[i1] = 1.0;
                                            row[i0] = -1.0;
                                            let ridx = l_rows.len();
                                            l_rows.push(row);
                                            c_labels.push(oc_name.clone());
                                            c_row_names.push(oc_name.clone());
                                            grp_idxs.push(ridx);
                                        }
                                        if !grp_idxs.is_empty() {
                                            if n_out == 2 && out_subset_opt.is_none() && n_alt_d == 1 {
                                                for &ri in &grp_idxs {
                                                    wald_groups.push((c_labels[ri].clone(), vec![ri]));
                                                }
                                            } else if out_subset_opt.is_some() {
                                                let mv = mvar_name.as_deref().unwrap_or("m");
                                                wald_groups.push((format!("{d_pref}_outcome#{mv}"), grp_idxs));
                                            } else if n_alt_d > 1 {
                                                wald_groups.push((format!("{oc_name} (joint)  {alt_lbl}"), grp_idxs));
                                            } else {
                                                wald_groups.push((format!("{oc_name} (joint)"), grp_idxs));
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else if at_contrast_op.is_some() && n_scen >= 2 {
                // Contrast across at() scenarios
                for d_idx in 0..n_dydx {
                    let alt_iter_d = &alt_iters_by_d[d_idx];
                    let n_alt_d = alt_iter_d.len();
                    let d_pref = if show_dydx_label {
                        dydx_targets.get(d_idx).map(|dt| format!("{} ", dt.stripe_label())).unwrap_or_default()
                    } else {
                        String::new()
                    };
                    for s_idx in 1..n_scen {
                        let s_ref = if at_is_ar { s_idx - 1 } else { 0 };
                        let s_lbl = format!("({} vs {})", s_idx + 1, s_ref + 1);
                        for o_pos in 0..n_out {
                            let o_lbl = &state.alts[outcomes[o_pos]].label;
                            for ai_pos in 0..n_alt_d {
                                let alt_lbl = alt_iter_d[ai_pos]
                                    .map(|a| state.alts[a].label.clone())
                                    .unwrap_or_default();
                                for lv_pos in 0..n_mlvl {
                                    for ov_pos in 0..n_over {
                                        if let (Some(i1), Some(i0)) = (
                                            cell_lookup(d_idx, o_pos, ai_pos, s_idx, lv_pos, ov_pos),
                                            cell_lookup(d_idx, o_pos, ai_pos, s_ref, lv_pos, ov_pos),
                                        ) {
                                            if !cells[i1].estimable || !cells[i0].estimable {
                                                continue;
                                            }
                                            let mut row = vec![0.0; m_len];
                                            row[i1] = 1.0;
                                            row[i0] = -1.0;
                                            let ridx = l_rows.len();
                                            l_rows.push(row);
                                            let mut lbl = format!("{d_pref}{s_lbl} {o_lbl}");
                                            if n_alt_d > 1 {
                                                lbl = format!("{lbl}#{alt_lbl}");
                                            }
                                            if over_col.is_some() {
                                                lbl = format!("{lbl}#{}", over_lbl(ov_pos));
                                            }
                                            c_labels.push(lbl.clone());
                                            c_row_names.push(lbl.clone());
                                            wald_groups.push((lbl, vec![ridx]));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else if n_mlvl >= 2 {
                // Contrast across marginlist factor levels (e.g. `margins cost_cat, contrast`)
                for d_idx in 0..n_dydx {
                    let alt_iter_d = &alt_iters_by_d[d_idx];
                    let n_alt_d = alt_iter_d.len();
                    let d_pref = if show_dydx_label {
                        dydx_targets.get(d_idx).map(|dt| format!("{} ", dt.stripe_label())).unwrap_or_default()
                    } else {
                        String::new()
                    };
                    for o_pos in 0..n_out {
                        let o_lbl = &state.alts[outcomes[o_pos]].label;
                        for ai_pos in 0..n_alt_d {
                            let alt_lbl = alt_iter_d[ai_pos]
                                .map(|a| state.alts[a].label.clone())
                                .unwrap_or_default();
                            for s_idx in 0..n_scen {
                                for ov_pos in 0..n_over {
                                    let mut grp_idxs = Vec::new();
                                    for lv_pos in 1..n_mlvl {
                                        let lv_ref = if lvl_is_ar { lv_pos - 1 } else { 0 };
                                        if let (Some(i1), Some(i0)) = (
                                            cell_lookup(d_idx, o_pos, ai_pos, s_idx, lv_pos, ov_pos),
                                            cell_lookup(d_idx, o_pos, ai_pos, s_idx, lv_ref, ov_pos),
                                        ) {
                                            let mut row = vec![0.0; m_len];
                                            row[i1] = 1.0;
                                            row[i0] = -1.0;
                                            let ridx = l_rows.len();
                                            l_rows.push(row);
                                            let lv_s = format!("({} vs {})", lv_pos + 1, lv_ref + 1);
                                            let lbl = if n_out == 1 {
                                                format!("{d_pref}{lv_s}")
                                            } else if n_alt_d > 1 {
                                                format!("{d_pref}{lv_s} {o_lbl}#{alt_lbl}")
                                            } else {
                                                format!("{d_pref}{lv_s} {o_lbl}")
                                            };
                                            let rname = format!(
                                                "{d_pref}{}.{}@{}._outcome{}",
                                                lv_pos + 1,
                                                mvar_name.as_deref().unwrap_or("m"),
                                                alt_code_str(outcomes[o_pos]),
                                                if n_alt_d > 1 {
                                                    format!("#{}.{}", alt_code_str(alt_iter_d[ai_pos].unwrap_or(0)), altvar_name)
                                                } else {
                                                    String::new()
                                                }
                                            );
                                            c_labels.push(lbl);
                                            c_row_names.push(rname);
                                            grp_idxs.push(ridx);
                                        }
                                    }
                                    if !grp_idxs.is_empty() {
                                        if mvar_op.is_some() && n_out == 1 {
                                            for &ri in &grp_idxs {
                                                wald_groups.push((c_labels[ri].clone(), vec![ri]));
                                            }
                                        } else if n_alt_d > 1 {
                                            wald_groups.push((format!("{d_pref}{o_lbl}  {alt_lbl}"), grp_idxs));
                                        } else {
                                            wald_groups.push((format!("{d_pref}{o_lbl}"), grp_idxs));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            let k_c = l_rows.len();
            let mut b_c = vec![0.0; k_c];
            for i in 0..k_c {
                let mut s = 0.0;
                for j in 0..m_len {
                    if l_rows[i][j] != 0.0 && m_vals[j].is_finite() {
                        s += l_rows[i][j] * m_vals[j];
                    }
                }
                b_c[i] = s;
            }
            let mut lv_tmp = vec![vec![0.0; m_len]; k_c];
            for i in 0..k_c {
                for j in 0..m_len {
                    let lij = l_rows[i][j];
                    if lij == 0.0 {
                        continue;
                    }
                    for col_k in 0..m_len {
                        let vij = m_vcov[j][col_k];
                        if vij.is_finite() {
                            lv_tmp[i][col_k] += lij * vij;
                        }
                    }
                }
            }
            let mut v_c = vec![vec![0.0; k_c]; k_c];
            for i in 0..k_c {
                for j in i..k_c {
                    let mut s = 0.0;
                    for col_k in 0..m_len {
                        s += lv_tmp[i][col_k] * l_rows[j][col_k];
                    }
                    v_c[i][j] = s;
                    v_c[j][i] = s;
                }
            }

            // Build r(L) [k_c x m_len]
            let mut l_data = vec![0.0; k_c * m_len];
            for (i, row) in l_rows.iter().enumerate() {
                l_data[i * m_len..(i + 1) * m_len].copy_from_slice(row);
            }
            let l_mat = StataMatrix {
                rows: k_c,
                cols: m_len,
                data: l_data,
                row_names: c_row_names,
                col_names: post_stripes.clone(),
                row_eqs: vec![String::new(); k_c],
                col_eqs: vec![String::new(); m_len],
            };

            let mut tbl_data = vec![f64::NAN; 6 * k_c];
            for i in 0..k_c {
                let se = v_c[i][i].max(0.0).sqrt();
                let z = if se > 0.0 { b_c[i] / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                tbl_data[i] = b_c[i];
                tbl_data[k_c + i] = se;
                tbl_data[2 * k_c + i] = z;
                tbl_data[3 * k_c + i] = pv;
                tbl_data[4 * k_c + i] = b_c[i] - crit * se;
                tbl_data[5 * k_c + i] = b_c[i] + crit * se;
            }
            let r_b = StataMatrix {
                rows: 1,
                cols: k_c,
                data: b_c.clone(),
                row_names: vec!["y1".to_string()],
                col_names: c_labels.clone(),
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); k_c],
            };
            let mut v_flat = vec![0.0; k_c * k_c];
            for i in 0..k_c {
                v_flat[i * k_c..(i + 1) * k_c].copy_from_slice(&v_c[i]);
            }
            let r_v = StataMatrix {
                rows: k_c,
                cols: k_c,
                data: v_flat,
                row_names: c_labels.clone(),
                col_names: c_labels.clone(),
                row_eqs: vec![String::new(); k_c],
                col_eqs: vec![String::new(); k_c],
            };
            let r_table = StataMatrix {
                rows: 6,
                cols: k_c,
                data: tbl_data,
                row_names: vec!["b", "se", "z", "pvalue", "ll", "ul"]
                    .into_iter()
                    .map(String::from)
                    .collect(),
                col_names: c_labels.clone(),
                row_eqs: vec![String::new(); 6],
                col_eqs: vec![String::new(); k_c],
            };

            if !quiet {
                println!("\n{:<46} Number of obs = {:>10}", "Contrasts of predictive margins", fmt_int_comma(n_header_obs));
                if let Some(ns) = subpop_n_obs {
                    println!("{:<46} Subpop. no. obs = {:>8}", "", fmt_int_comma(ns));
                }
                println!("Model VCE: {}", cm_vce_label(&state.vce));
                println!("Expression: {expr_label}");
                if let Some(a) = single_explicit_alt {
                    println!("Alternative: {}", state.alts[a].label);
                }
                if n_out == 1 {
                    println!("Outcome: {}", state.alts[outcomes[0]].label);
                }
                if !contrast_nowald && k_c > 0 {
                    println!("{}", "-".repeat(60));
                    println!("{:>32} | {:>4} {:>10} {:>10}", "", "df", "chi2", "P>chi2");
                    println!("{}+{}", "-".repeat(33), "-".repeat(26));
                    for (glbl, idxs) in &wald_groups {
                        let (df, chi2, pv) = cm_wald_sub(&b_c, &v_c, idxs);
                        println!("{:>32} | {:>4} {:>10.2} {:>10.4}", glbl, df, chi2, pv);
                    }
                    if k_c >= 2 && wald_groups.len() > 1 {
                        let all_idx: Vec<usize> = (0..k_c).collect();
                        let (df_j, chi2_j, pv_j) = cm_wald_sub(&b_c, &v_c, &all_idx);
                        println!("{:>32} | {:>4} {:>10.2} {:>10.4}", "Joint", df_j, chi2_j, pv_j);
                    }
                    println!("{}", "-".repeat(60));
                }
                if contrast_nowald || mvar_op.is_some() || at_contrast_op.is_some() || out_contrast_spec.is_some() {
                    println!("{}", "-".repeat(78));
                    println!("{:>28} | {:>10} {:>10} {:>12} {:>12}", "Delta-method", "Contrast", "std. err.", format!("[{level:.0}% conf."), "interval]");
                    println!("{}+{}", "-".repeat(29), "-".repeat(48));
                    for i in 0..k_c {
                        let se = v_c[i][i].max(0.0).sqrt();
                        println!(
                            "{:>28} | {:>10} {:>10} {:>12} {:>12}",
                            c_labels[i],
                            cm_fmt_g(b_c[i], 9),
                            cm_fmt_g(se, 9),
                            cm_fmt_g(b_c[i] - crit * se, 9),
                            cm_fmt_g(b_c[i] + crit * se, 9)
                        );
                    }
                    println!("{}", "-".repeat(78));
                }
            }

            self.r_results.clear();
            self.r_matrices.clear();
            self.r_results.insert("cmd".to_string(), Cell::String("contrast".to_string()));
            self.r_results.insert("cmd2".to_string(), Cell::String("margins".to_string()));
            self.r_results.insert("est_cmd".to_string(), Cell::String(cmd_name.clone()));
            self.r_results.insert("title".to_string(), Cell::String("Contrasts of predictive margins".to_string()));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            self.r_results.insert("N".to_string(), Cell::Number(n_header_obs as f64));
            if let Some(ns) = subpop_n_obs {
                self.r_results.insert("N_sub".to_string(), Cell::Number(ns as f64));
            }
            if let Some(ref ovn) = over_name {
                self.r_results.insert("over".to_string(), Cell::String(ovn.clone()));
            }
            if let Some(ref mvn) = mvar_name {
                self.r_results.insert("margins".to_string(), Cell::String(mvn.clone()));
            } else {
                self.r_results.insert("margins".to_string(), Cell::String("_outcome".to_string()));
            }
            insert_alt_meta(&mut self.r_results, &mut self.r_matrices);
            self.r_matrices.insert("b".to_string(), r_b);
            self.r_matrices.insert("V".to_string(), r_v);
            self.r_matrices.insert("table".to_string(), r_table);
            self.r_matrices.insert("L".to_string(), l_mat);
            if let Some(at_m) = r_at_mat {
                self.r_matrices.insert("at".to_string(), at_m);
            }
            return Ok(true);
        }

        // Standard predictive margins / average marginal effects (dydx)
        let title = if is_dydx { "Average marginal effects" } else { "Predictive margins" };
        let mut tbl_data = vec![f64::NAN; 6 * m_len];
        for i in 0..m_len {
            if !cells[i].estimable || !m_vals[i].is_finite() {
                continue;
            }
            let se = m_vcov[i][i].max(0.0).sqrt();
            let z = if se > 0.0 { m_vals[i] / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
            tbl_data[i] = m_vals[i];
            tbl_data[m_len + i] = se;
            tbl_data[2 * m_len + i] = z;
            tbl_data[3 * m_len + i] = pv;
            tbl_data[4 * m_len + i] = m_vals[i] - crit * se;
            tbl_data[5 * m_len + i] = m_vals[i] + crit * se;
        }

        if !quiet {
            println!("\n{:<46} Number of obs = {:>10}", title, fmt_int_comma(n_header_obs));
            if let Some(ns) = subpop_n_obs {
                println!("{:<46} Subpop. no. obs = {:>8}", "", fmt_int_comma(ns));
            }
            println!("Model VCE: {}", cm_vce_label(&state.vce));
            println!("Expression: {expr_label}");
            if let Some(a) = single_explicit_alt {
                println!("Alternative: {}", state.alts[a].label);
            }
            if is_dydx {
                println!("dy/dx wrt: {}", dydx_vars.join(" "));
            }
            if has_at && n_scen <= 20 {
                for (si, scen) in at_scenarios.iter().enumerate() {
                    let mut parts = Vec::new();
                    for item in scen {
                        if let CmAtItem::Const { col, val } = item {
                            parts.push(format!("{} = {}", ds.variables[*col].name, cm_fmt_g(*val, 9)));
                        }
                    }
                    if !parts.is_empty() {
                        println!("{:>2}._at: {}", si + 1, parts.join(" "));
                    }
                }
            }
            println!("{}", "-".repeat(78));
            let col_hd = if is_dydx { "dy/dx" } else { "Margin" };
            println!("{:>22} | {:>10} {:>10} {:>7} {:>7} {:>10} {:>10}", "Delta-method", col_hd, "std. err.", "z", "P>|z|", format!("[{level:.0}% conf."), "interval]");
            println!("{}+{}", "-".repeat(23), "-".repeat(54));
            for i in 0..m_len {
                if !cells[i].estimable || !m_vals[i].is_finite() {
                    println!("{:>22} |  (not estimable)", disp_labels[i]);
                    continue;
                }
                let se = m_vcov[i][i].max(0.0).sqrt();
                let z = if se > 0.0 { m_vals[i] / se } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                println!(
                    "{:>22} | {:>10} {:>10} {:>7.2} {:>7.3} {:>10} {:>10}",
                    disp_labels[i],
                    cm_fmt_g(m_vals[i], 9),
                    cm_fmt_g(se, 9),
                    z,
                    pv,
                    cm_fmt_g(m_vals[i] - crit * se, 9),
                    cm_fmt_g(m_vals[i] + crit * se, 9)
                );
            }
            println!("{}", "-".repeat(78));
        }

        let r_b = StataMatrix {
            rows: 1,
            cols: m_len,
            data: m_vals.clone(),
            row_names: vec!["y1".to_string()],
            col_names: disp_labels.clone(),
            row_eqs: vec![String::new()],
            col_eqs: vec![String::new(); m_len],
        };
        let mut v_flat = vec![0.0; m_len * m_len];
        for i in 0..m_len {
            v_flat[i * m_len..(i + 1) * m_len].copy_from_slice(&m_vcov[i]);
        }
        let r_v = StataMatrix {
            rows: m_len,
            cols: m_len,
            data: v_flat.clone(),
            row_names: disp_labels.clone(),
            col_names: disp_labels.clone(),
            row_eqs: vec![String::new(); m_len],
            col_eqs: vec![String::new(); m_len],
        };
        let r_table = StataMatrix {
            rows: 6,
            cols: m_len,
            data: tbl_data,
            row_names: vec!["b", "se", "z", "pvalue", "ll", "ul"]
                .into_iter()
                .map(String::from)
                .collect(),
            col_names: disp_labels,
            row_eqs: vec![String::new(); 6],
            col_eqs: vec![String::new(); m_len],
        };

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("est_cmd".to_string(), Cell::String(cmd_name.clone()));
        self.r_results.insert("title".to_string(), Cell::String(title.to_string()));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("N".to_string(), Cell::Number(n_header_obs as f64));
        if let Some(ns) = subpop_n_obs {
            self.r_results.insert("N_sub".to_string(), Cell::Number(ns as f64));
        }
        if is_dydx {
            self.r_results.insert("derivatives".to_string(), Cell::String("dy/dx".to_string()));
            self.r_results.insert("xvars".to_string(), Cell::String(dydx_vars.join(" ")));
        }
        if let Some(ref ovn) = over_name {
            self.r_results.insert("over".to_string(), Cell::String(ovn.clone()));
        }
        if let Some(ref mvn) = mvar_name {
            self.r_results.insert("margins".to_string(), Cell::String(mvn.clone()));
            self.r_results.insert("margin_vars".to_string(), Cell::String(mvn.clone()));
        } else {
            self.r_results.insert("margins".to_string(), Cell::String("_outcome".to_string()));
            self.r_results.insert("margin_vars".to_string(), Cell::String("_outcome".to_string()));
        }
        insert_alt_meta(&mut self.r_results, &mut self.r_matrices);
        self.r_matrices.insert("b".to_string(), r_b);
        self.r_matrices.insert("V".to_string(), r_v);
        self.r_matrices.insert("table".to_string(), r_table);
        if let Some(at_m) = r_at_mat {
            self.r_matrices.insert("at".to_string(), at_m);
        }

        if post {
            let e_b = StataMatrix {
                rows: 1,
                cols: m_len,
                data: m_vals.clone(),
                row_names: vec!["y1".to_string()],
                col_names: post_stripes.clone(),
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); m_len],
            };
            let e_v = StataMatrix {
                rows: m_len,
                cols: m_len,
                data: v_flat,
                row_names: post_stripes.clone(),
                col_names: post_stripes.clone(),
                row_eqs: vec![String::new(); m_len],
                col_eqs: vec![String::new(); m_len],
            };
            self.e_results.clear();
            self.e_matrices.clear();
            self.e_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
            self.e_results.insert("est_cmd".to_string(), Cell::String(cmd_name));
            self.e_results.insert("N".to_string(), Cell::Number(n_header_obs as f64));
            self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
            insert_alt_meta(&mut self.e_results, &mut self.e_matrices);
            self.e_matrices.insert("b".to_string(), e_b);
            self.e_matrices.insert("V".to_string(), e_v);
            self.last_choice_model = None;
            let fitted = build_cm_fitted_regression(
                state.depvar_col,
                state.depvar_name.clone(),
                post_stripes,
                m_vals,
                m_vcov,
                eval_mask,
                n_header_obs,
                f64::NAN,
                None,
                f64::NAN,
                0,
                state.vce.clone(),
                state.n_clust,
                m_len,
                self.e_results.clone(),
            );
            self.b_coefs = Some(fitted.coef_map());
            self.se_coefs = Some(fitted.se_map());
            self.last_regression = Some(fitted);
        }

        Ok(true)
    }

    pub(super) fn exec_cm_estat(&mut self, rest: &str, quiet: bool) -> Result<bool, String> {
        let Some(state) = self.last_choice_model.clone() else {
            return Ok(false);
        };
        let is_cm_cmd = matches!(
            self.e_results.get("cmd"),
            Some(Cell::String(c)) if matches!(
                c.as_str(),
                "cmclogit" | "cmmixlogit" | "cmxtmixlogit" | "cmmprobit" | "cmrologit" | "cmroprobit" | "nlogit"
            )
        );
        if !is_cm_cmd {
            return Ok(false);
        }
        let (main, _) = split_top_level_comma(rest.trim());
        let sub = main.split_whitespace().next().unwrap_or("").to_ascii_lowercase();
        if (sub.starts_with("cov") || sub.starts_with("cor") || sub.starts_with("fac"))
            && matches!(state.kind, ChoiceModelKind::CmMprobit | ChoiceModelKind::CmRoprobit)
        {
            let ps = state.probit.as_ref().unwrap();
            let cov_mat = build_probit_cov_matrix(
                &ps.cov_spec, state.alts.len(), ps.base_idx, ps.scale_idx,
                &state.theta[ps.cov_param_start..],
            );
            let labels: Vec<String> = if ps.structural {
                state.alts.iter().map(|a| a.label.clone()).collect()
            } else {
                state
                    .alts
                    .iter()
                    .enumerate()
                    .filter(|(i, _)| *i != ps.base_idx)
                    .map(|(_, a)| a.label.clone())
                    .collect()
            };
            let m = labels.len();
            if sub.starts_with("fac") {
                if let ProbitCovSpec::Factor { dim, structural } = ps.cov_spec {
                    let rows_m = if structural { state.alts.len() } else { state.alts.len() - 1 };
                    let c_mat = build_probit_factor_matrix(
                        dim,
                        structural,
                        state.alts.len(),
                        ps.base_idx,
                        ps.scale_idx,
                        &state.theta[ps.cov_param_start..],
                    );
                    let sm = StataMatrix {
                        rows: rows_m,
                        cols: dim,
                        data: c_mat.iter().flatten().copied().collect(),
                        row_names: labels.clone(),
                        col_names: (1..=dim).map(|k| format!("c{k}")).collect(),
                        row_eqs: vec![String::new(); rows_m],
                        col_eqs: vec![String::new(); dim],
                    };
                    if !quiet {
                        print_cm_mat(&sm, "Factor loadings", None);
                    }
                    self.r_matrices.clear();
                    self.r_matrices.insert("C".to_string(), sm);
                    return Ok(true);
                }
                return Err(rc_err(321, "factor covariance not used in last model"));
            }
            let is_cor = sub.starts_with("cor");
            let disp_mat = if is_cor {
                structural_cov_and_cor(&cov_mat).1
            } else {
                cov_mat
            };
            let sm = StataMatrix {
                rows: m,
                cols: m,
                data: disp_mat.iter().flatten().copied().collect(),
                row_names: labels.clone(),
                col_names: labels,
                row_eqs: vec![String::new(); m],
                col_eqs: vec![String::new(); m],
            };
            if !quiet {
                let note = if !ps.structural {
                    let word = if is_cor { "Correlations" } else { "Covariances" };
                    Some(format!("{word} are for alternatives differenced with {}.", state.alts[ps.base_idx].label))
                } else {
                    None
                };
                print_cm_mat(&sm, if is_cor { "Correlation matrix" } else { "Covariance matrix" }, note.as_deref());
            }
            self.r_matrices.clear();
            self.r_matrices.insert(if is_cor { "cor" } else { "cov" }.to_string(), sm);
            return Ok(true);
        }
        if sub.starts_with("alt") && state.kind == ChoiceModelKind::Nlogit {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
            let ns = state.nlogit.as_ref().unwrap();
            let print_alt_summary = |var_name: &str, var_col: usize, levels: &[AltLevel]| {
                if !quiet {
                    println!("\nAlternatives summary for {var_name}");
                    println!("{:>5} {:>6}  {:<15} {:>9} {:>9} {:>9}", "index", "value", "label", "cases", "chosen", "percent");
                    println!("{}", "-".repeat(60));
                }
                let tot_chosen = (0..ds.rows.len())
                    .filter(|&r| {
                        state.sample_mask[r]
                            && ds.rows[r][state.depvar_col]
                                .as_number()
                                .map(|v| (v - 1.0).abs() < 1e-12)
                                .unwrap_or(false)
                    })
                    .count();
                for (idx, alt) in levels.iter().enumerate() {
                    let mut n_obs_a = 0usize;
                    let mut n_chosen = 0usize;
                    for r in 0..ds.rows.len() {
                        if !state.sample_mask[r] {
                            continue;
                        }
                        if alt.matches_cell(&ds.rows[r][var_col]) {
                            n_obs_a += 1;
                            if ds.rows[r][state.depvar_col]
                                .as_number()
                                .map(|v| (v - 1.0).abs() < 1e-12)
                                .unwrap_or(false)
                            {
                                n_chosen += 1;
                            }
                        }
                    }
                    let pct = if tot_chosen > 0 {
                        100.0 * (n_chosen as f64) / (tot_chosen as f64)
                    } else {
                        0.0
                    };
                    let val_s = alt
                        .numeric_val
                        .map(|v| {
                            if v.fract() == 0.0 {
                                format!("{}", v.round() as i64)
                            } else {
                                cm_fmt_g(v, 6)
                            }
                        })
                        .unwrap_or_else(|| alt.label.clone());
                    if !quiet {
                        println!(
                            "{:>5} {:>6}  {:<15} {:>9} {:>9} {:>9.2}",
                            idx + 1,
                            val_s,
                            alt.label,
                            n_obs_a,
                            n_chosen,
                            pct
                        );
                    }
                }
            };
            print_alt_summary(&ns.level1.var_name, ns.level1.var_col, &ns.level1.levels);
            print_alt_summary(&ns.level2_var_name, ns.level2_var_col, &ns.level2_levels);
            self.r_results.insert("N".to_string(), Cell::Number(state.n_obs as f64));
            return Ok(true);
        }
        Ok(false)
    }

    pub(super) fn exec_cm_predict(&mut self, rest: &str) -> Result<bool, String> {
        let is_cm_cmd = matches!(
            self.e_results.get("cmd"),
            Some(Cell::String(c)) if matches!(
                c.as_str(),
                "cmclogit" | "cmmixlogit" | "cmxtmixlogit" | "cmmprobit" | "cmrologit" | "cmroprobit" | "nlogit"
            )
        );
        if !is_cm_cmd {
            return Ok(false);
        }
        let state = self
            .last_choice_model
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, options) = split_top_level_comma(rest);
        let (varlist_s, qualifiers) = split_qualifiers(main)?;
        let out_vars: Vec<String> = varlist_s.split_whitespace().map(|s| s.to_string()).collect();
        if out_vars.is_empty() {
            return Err(rc_err(198, "predict requires variable name(s)"));
        }

        let mut stat: Option<String> = None;
        let mut hlevel: Option<usize> = None;
        for opt in cm_opt_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "pr" | "xb" | "stdp" | "scores" | "score" | "condp" | "iv" | "pr1") {
                stat = Some(if low == "score" { "scores".to_string() } else { low });
            } else if let Some(inner) = cm_opt_paren(&opt, &["hlevel", "hl"]) {
                hlevel = inner.trim().parse::<usize>().ok();
            }
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no dataset in memory"))?;
        let qual_mask = cm_qual_mask(ds, &qualifiers, self)?;
        let n = ds.rows.len();

        match state.kind {
            ChoiceModelKind::CmClogit => {
                let st = stat.unwrap_or_else(|| {
                    if !self.options.quiet {
                        let av = state.altvar_name.as_deref().unwrap_or("");
                        println!("(option pr assumed; Pr({av}))");
                    }
                    "pr".to_string()
                });
                let cm = CmSettings {
                    caseid: state.caseid_name.clone(),
                    altvar: state.altvar_name.clone(),
                    panelvar: state.panelvar_name.clone(),
                    timevar: state.timevar_name.clone(),
                    panelaltid: None,
                    noalternatives: false,
                };
                let cases = build_choice_cases(
                    ds, &cm, &qual_mask, state.depvar_col, &state.alts,
                    &state.ind_terms, &[], &state.case_terms, state.offset_col, None, None, false,
                )?;
                let k_ind = state.ind_terms.len();
                let k_case = state.case_terms.len();
                let stride = k_case + if state.noconstant { 0 } else { 1 };
                if st == "scores" {
                    let mut scores = Vec::new();
                    let _ = eval_cmclogit(&cases, &state.theta, k_ind, k_case, state.base_idx, state.noconstant, false, Some(&mut scores));
                    let p = state.theta.len();
                    let pref = out_vars[0].trim_end_matches('*');
                    let ds_mut = self.dataset.as_mut().unwrap();
                    for j in 0..p {
                        let mut col_v = vec![Cell::Missing; n];
                        for (c, sc) in cases.iter().zip(scores.iter()) {
                            if let Some(&r0) = c.rows.iter().min() {
                                col_v[r0] = Cell::Number(sc[j]);
                            }
                        }
                        let vn = if out_vars.len() == p { out_vars[j].clone() } else { format!("{pref}{}", j + 1) };
                        drop_var_if_exact(ds_mut, &vn);
                        ds_mut.add_variable(vn, VariableType::Double, col_v)?;
                    }
                    return Ok(true);
                }
                let mut vals = vec![Cell::Missing; n];
                let p = state.theta.len();
                for c in &cases {
                    let m = c.alt_indices.len();
                    let etas: Vec<f64> = (0..m)
                        .map(|a| {
                            crate::choice::case_alt_eta(
                                &c.x_ind[a], &c.z_case, c.alt_indices[a], state.base_idx,
                                c.offsets[a], &state.theta, k_ind, k_case, state.noconstant,
                            )
                        })
                        .collect();
                    let lse = crate::choice::log_sum_exp(&etas);
                    for a in 0..m {
                        let r = c.rows[a];
                        vals[r] = Cell::Number(match st.as_str() {
                            "xb" => etas[a],
                            "stdp" => {
                                let mut xvec = vec![0.0; p];
                                xvec[..k_ind].copy_from_slice(&c.x_ind[a][..k_ind]);
                                let aidx = c.alt_indices[a];
                                if aidx != state.base_idx && stride > 0 {
                                    let eq_pos = if aidx < state.base_idx { aidx } else { aidx - 1 };
                                    let st_off = k_ind + eq_pos * stride;
                                    xvec[st_off..st_off + k_case].copy_from_slice(&c.z_case[..k_case]);
                                    if !state.noconstant {
                                        xvec[st_off + k_case] = 1.0;
                                    }
                                }
                                let mut var = 0.0;
                                for i in 0..p {
                                    for j in 0..p {
                                        var += xvec[i] * state.vcov[i][j] * xvec[j];
                                    }
                                }
                                var.max(0.0).sqrt()
                            }
                            _ => (etas[a] - lse).exp(),
                        });
                    }
                }
                let ds_mut = self.dataset.as_mut().unwrap();
                drop_var_if_exact(ds_mut, &out_vars[0]);
                ds_mut.add_variable(out_vars[0].clone(), VariableType::Double, vals)?;
                Ok(true)
            }
            ChoiceModelKind::CmMixlogit | ChoiceModelKind::CmXtMixlogit => {
                let ms = state.mix.as_ref().unwrap();
                let st = stat.unwrap_or_else(|| {
                    if !self.options.quiet {
                        let av = state.altvar_name.as_deref().unwrap_or("");
                        println!("(option pr assumed; Pr({av}))");
                    }
                    "pr".to_string()
                });
                let cm = CmSettings {
                    caseid: state.caseid_name.clone(),
                    altvar: state.altvar_name.clone(),
                    panelvar: state.panelvar_name.clone(),
                    timevar: state.timevar_name.clone(),
                    panelaltid: None,
                    noalternatives: false,
                };
                let cases = build_choice_cases(
                    ds, &cm, &qual_mask, state.depvar_col, &state.alts,
                    &state.ind_terms, &ms.rand_terms, &state.case_terms, state.offset_col, None, None, false,
                )?;
                let eta_draws = precompute_mix_eta_draws(&ms.draws, &ms.groups, ms.rand_terms.len());
                if st == "scores" {
                    let is_panel = state.kind == ChoiceModelKind::CmXtMixlogit;
                    let panels: Vec<MixPanel> = if is_panel {
                        let mut by_p: BTreeMap<String, Vec<ChoiceCase>> = BTreeMap::new();
                        for c in &cases {
                            let pk = c.panel_key.clone().unwrap_or_else(|| c.case_key.clone());
                            by_p.entry(pk).or_default().push(c.clone());
                        }
                        by_p.into_iter()
                            .map(|(pk, cs)| MixPanel { panel_key: pk, cases: cs, cluster_key: None })
                            .collect()
                    } else {
                        cases
                            .iter()
                            .map(|c| MixPanel { panel_key: c.case_key.clone(), cases: vec![c.clone()], cluster_key: None })
                            .collect()
                    };
                    let mut raw_scores = Vec::new();
                    let _ = eval_mixlogit_fg(
                        &panels, &state.theta, state.ind_terms.len(), ms.rand_terms.len(),
                        state.case_terms.len(), state.alts.len(), state.base_idx, state.noconstant,
                        &ms.groups, &eta_draws, Some(&mut raw_scores),
                    );
                    let scores = mixlogit_transform_scores(
                        &state.theta, &raw_scores, ms.cov_param_start, &ms.groups, ms.corr_metric,
                    );
                    let p = state.theta.len();
                    let pref = out_vars[0].trim_end_matches('*');
                    let ds_mut = self.dataset.as_mut().unwrap();
                    for j in 0..p {
                        let mut col_v = vec![Cell::Missing; n];
                        for (pn, sc) in panels.iter().zip(scores.iter()) {
                            if let Some(r0) = pn.cases.iter().flat_map(|c| c.rows.iter().copied()).min() {
                                col_v[r0] = Cell::Number(sc[j]);
                            }
                        }
                        let vn = if out_vars.len() == p { out_vars[j].clone() } else { format!("{pref}{}", j + 1) };
                        drop_var_if_exact(ds_mut, &vn);
                        ds_mut.add_variable(vn, VariableType::Double, col_v)?;
                    }
                    return Ok(true);
                }
                let mut vals = vec![Cell::Missing; n];
                for c in &cases {
                    let (pr_v, xb_v) = eval_mixlogit_case_probs(
                        c, &state.theta, state.ind_terms.len(), ms.rand_terms.len(),
                        state.case_terms.len(), state.alts.len(), state.base_idx, state.noconstant,
                        &ms.groups, &eta_draws,
                    );
                    for a in 0..c.rows.len() {
                        vals[c.rows[a]] = Cell::Number(if st == "xb" { xb_v[a] } else { pr_v[a] });
                    }
                }
                let ds_mut = self.dataset.as_mut().unwrap();
                drop_var_if_exact(ds_mut, &out_vars[0]);
                ds_mut.add_variable(out_vars[0].clone(), VariableType::Double, vals)?;
                Ok(true)
            }
            ChoiceModelKind::CmMprobit | ChoiceModelKind::CmRoprobit => {
                let ps = state.probit.as_ref().unwrap();
                let is_ro = state.kind == ChoiceModelKind::CmRoprobit;
                let st = stat.unwrap_or_else(|| {
                    if !self.options.quiet {
                        let av = state.altvar_name.as_deref().unwrap_or("");
                        println!("(option pr assumed; Pr({av}))");
                    }
                    "pr".to_string()
                });
                let cm = CmSettings {
                    caseid: state.caseid_name.clone(),
                    altvar: state.altvar_name.clone(),
                    panelvar: state.panelvar_name.clone(),
                    timevar: state.timevar_name.clone(),
                    panelaltid: None,
                    noalternatives: false,
                };
                let cases = build_choice_cases(
                    ds, &cm, &qual_mask, state.depvar_col, &state.alts,
                    &state.ind_terms, &[], &state.case_terms, None, None, None, false,
                )?;
                let cov_mat = build_probit_cov_matrix(
                    &ps.cov_spec, state.alts.len(), ps.base_idx, ps.scale_idx,
                    &state.theta[ps.cov_param_start..],
                );
                let draw_dim = state.alts.len().saturating_sub(2);
                let case_draws = generate_probit_case_draws(cases.len(), draw_dim, ps.int_points, ps.int_method, ps.int_burn, ps.int_seed);
                let k_ind = state.ind_terms.len();
                let k_case = state.case_terms.len();
                let stride = k_case + if state.noconstant { 0 } else { 1 };
                let p = state.theta.len();
                let mut vals = vec![Cell::Missing; n];
                for (ci, c) in cases.iter().enumerate() {
                    let m = c.rows.len();
                    if st == "xb" {
                        for a in 0..m {
                            let e = crate::choice::case_alt_eta(
                                &c.x_ind[a], &c.z_case, c.alt_indices[a], state.base_idx,
                                c.offsets[a], &state.theta, k_ind, k_case, state.noconstant,
                            );
                            vals[c.rows[a]] = Cell::Number(e);
                        }
                    } else if st == "stdp" {
                        for a in 0..m {
                            let mut xvec = vec![0.0; p];
                            xvec[..k_ind].copy_from_slice(&c.x_ind[a][..k_ind]);
                            let aidx = c.alt_indices[a];
                            if aidx != state.base_idx && stride > 0 {
                                let eq_pos = if aidx < state.base_idx { aidx } else { aidx - 1 };
                                let st_off = k_ind + eq_pos * stride;
                                xvec[st_off..st_off + k_case].copy_from_slice(&c.z_case[..k_case]);
                                if !state.noconstant {
                                    xvec[st_off + k_case] = 1.0;
                                }
                            }
                            let mut var = 0.0;
                            for i in 0..p {
                                for j in 0..p {
                                    var += xvec[i] * state.vcov[i][j] * xvec[j];
                                }
                            }
                            vals[c.rows[a]] = Cell::Number(var.max(0.0).sqrt());
                        }
                    } else if is_ro && st == "pr" {
                        let inc_val = state.incomplete_code.unwrap_or(0.0);
                        let mut ranked: Vec<(usize, f64)> = Vec::new();
                        let mut unranked: Vec<usize> = Vec::new();
                        for (pos, &r) in c.rows.iter().enumerate() {
                            let rv = ds.rows[r][state.depvar_col].as_number().unwrap_or(f64::NAN);
                            if state.incomplete_code.is_some() && (rv - inc_val).abs() < 1e-12 {
                                unranked.push(pos);
                                continue;
                            }
                            ranked.push((pos, rv));
                        }
                        if state.reverse {
                            ranked.sort_by(|a, b| a.1.total_cmp(&b.1));
                        } else {
                            ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
                        }
                        let mut blocks: Vec<Vec<usize>> = Vec::new();
                        for (pos, rv) in ranked {
                            if let Some(last) = blocks.last_mut() {
                                let prev_v = ds.rows[c.rows[last[0]]][state.depvar_col].as_number().unwrap_or(f64::NAN);
                                if (rv - prev_v).abs() < 1e-12 {
                                    last.push(pos);
                                    continue;
                                }
                            }
                            blocks.push(vec![pos]);
                        }
                        let orders = expand_rank_orders(&blocks)?;
                        let mut pr_sum = 0.0;
                        for ord in &orders {
                            pr_sum += eval_roprobit_strict_prob(
                                c, ord, &unranked, &state.theta, k_ind, k_case, state.alts.len(),
                                state.base_idx, state.noconstant, &cov_mat, ps.structural,
                                &case_draws[ci], draw_dim, ps.int_points, ps.antithetics, None,
                            );
                        }
                        for &r in &c.rows {
                            vals[r] = Cell::Number(pr_sum);
                        }
                    } else {
                        // cmmprobit `pr` or cmroprobit `pr1`: first-choice probability per alternative
                        for a in 0..m {
                            let pr_a = eval_mprobit_choice_prob(
                                c, a, &state.theta, k_ind, k_case, state.alts.len(),
                                state.base_idx, state.noconstant, &cov_mat, ps.structural,
                                &case_draws[ci], draw_dim, ps.int_points, ps.antithetics, None,
                            );
                            vals[c.rows[a]] = Cell::Number(pr_a);
                        }
                    }
                }
                let ds_mut = self.dataset.as_mut().unwrap();
                drop_var_if_exact(ds_mut, &out_vars[0]);
                ds_mut.add_variable(out_vars[0].clone(), VariableType::Double, vals)?;
                Ok(true)
            }
            ChoiceModelKind::CmRologit => {
                let st = stat.unwrap_or_else(|| "pr".to_string());
                let groups = group_rows_by_case(ds, state.caseid_col, &qual_mask);
                let mut vals = vec![Cell::Missing; n];
                let p = state.theta.len();
                for (_, rows) in &groups {
                    let mut etas = Vec::with_capacity(rows.len());
                    let mut ok = true;
                    for &r in rows {
                        let mut s = match state.offset_col {
                            Some(oc) => match ds.rows[r][oc].as_number() {
                                Some(v) if v.is_finite() => v,
                                _ => { ok = false; break; }
                            },
                            None => 0.0,
                        };
                        for (j, t) in state.ind_terms.iter().enumerate() {
                            match t.eval(&ds.rows[r]) {
                                Some(v) => s += v * state.theta[j],
                                None => { ok = false; break; }
                            }
                        }
                        if !ok { break; }
                        etas.push(s);
                    }
                    if !ok {
                        continue;
                    }
                    let lse = crate::choice::log_sum_exp(&etas);
                    for (pos, &r) in rows.iter().enumerate() {
                        let v = match st.as_str() {
                            "xb" => etas[pos],
                            "stdp" => {
                                let xvec: Vec<f64> = state.ind_terms.iter().map(|t| t.eval(&ds.rows[r]).unwrap_or(0.0)).collect();
                                let mut var = 0.0;
                                for i in 0..p {
                                    for j in 0..p {
                                        var += xvec[i] * state.vcov[i][j] * xvec[j];
                                    }
                                }
                                var.max(0.0).sqrt()
                            }
                            _ => (etas[pos] - lse).exp(),
                        };
                        vals[r] = Cell::Number(v);
                    }
                }
                let ds_mut = self.dataset.as_mut().unwrap();
                drop_var_if_exact(ds_mut, &out_vars[0]);
                ds_mut.add_variable(out_vars[0].clone(), VariableType::Double, vals)?;
                Ok(true)
            }
            ChoiceModelKind::Nlogit => {
                let ns = state.nlogit.as_ref().unwrap();
                let st = stat.unwrap_or_else(|| "pr".to_string());
                let is_stub = out_vars.len() == 1 && out_vars[0].ends_with('*');
                let (v1_name, v2_name) = if is_stub {
                    let pref = out_vars[0].trim_end_matches('*');
                    (format!("{pref}1"), Some(format!("{pref}2")))
                } else {
                    (out_vars[0].clone(), out_vars.get(1).cloned())
                };
                let groups = group_rows_by_case(ds, state.caseid_col, &qual_mask);
                let mut v1 = vec![Cell::Missing; n];
                let mut v2 = vec![Cell::Missing; n];
                for (ck, rows) in groups {
                    let mut alt_indices = Vec::with_capacity(rows.len());
                    let mut branch_indices = Vec::with_capacity(rows.len());
                    let mut x_ind = Vec::with_capacity(rows.len());
                    let mut w_alt = Vec::with_capacity(rows.len());
                    let mut z_branch = vec![vec![0.0; ns.level1.byalt_terms.len()]; ns.level1.levels.len()];
                    let mut case_ok = true;
                    for &r in &rows {
                        let Some(aidx) = ns.level2_levels.iter().position(|a| a.matches_cell(&ds.rows[r][ns.level2_var_col])) else {
                            case_ok = false;
                            break;
                        };
                        let Some(bidx) = ns.level1.levels.iter().position(|b| b.matches_cell(&ds.rows[r][ns.level1.var_col])) else {
                            case_ok = false;
                            break;
                        };
                        alt_indices.push(aidx);
                        branch_indices.push(bidx);
                        let mut xi = Vec::with_capacity(state.ind_terms.len());
                        for t in &state.ind_terms {
                            match t.eval(&ds.rows[r]) {
                                Some(v) => xi.push(v),
                                None => { case_ok = false; break; }
                            }
                        }
                        if !case_ok { break; }
                        x_ind.push(xi);
                        let mut wa = Vec::with_capacity(ns.alt_byalt_terms.len());
                        for t in &ns.alt_byalt_terms {
                            match t.eval(&ds.rows[r]) {
                                Some(v) => wa.push(v),
                                None => { case_ok = false; break; }
                            }
                        }
                        if !case_ok { break; }
                        w_alt.push(wa);
                        for (j, bt) in ns.level1.byalt_terms.iter().enumerate() {
                            match bt.eval(&ds.rows[r]) {
                                Some(v) => z_branch[bidx][j] = v,
                                None => { case_ok = false; break; }
                            }
                        }
                        if !case_ok { break; }
                    }
                    if !case_ok {
                        continue;
                    }
                    let nc = NlogitCase {
                        case_key: ck,
                        rows: rows.clone(),
                        alt_indices,
                        branch_indices: branch_indices.clone(),
                        chosen_pos: 0,
                        x_ind,
                        z_branch,
                        w_alt,
                        weight: 1.0,
                        cluster_key: None,
                    };
                    let (_, iv, p1, p2, condp, xb1, xb2) = eval_nlogit_case(
                        &nc, &state.theta, state.ind_terms.len(),
                        ns.level1.levels.len(), ns.level1.byalt_terms.len(), ns.level1.base_idx, ns.level1.noconstant,
                        ns.level2_levels.len(), ns.alt_byalt_terms.len(), ns.alt_base_idx, ns.alt_noconstant,
                        ns.nonnormalized,
                    );
                    for (pos, &r) in rows.iter().enumerate() {
                        let t = branch_indices[pos];
                        match st.as_str() {
                            "condp" => {
                                v1[r] = Cell::Number(if hlevel == Some(1) { p1[t] } else { condp[pos] });
                            }
                            "iv" => {
                                v1[r] = Cell::Number(iv[t]);
                            }
                            "xb" => {
                                if is_stub || v2_name.is_some() {
                                    v1[r] = Cell::Number(xb1[t]);
                                    v2[r] = Cell::Number(xb2[pos]);
                                } else {
                                    v1[r] = Cell::Number(if hlevel == Some(1) { xb1[t] } else { xb2[pos] });
                                }
                            }
                            _ => {
                                if is_stub || v2_name.is_some() {
                                    v1[r] = Cell::Number(p1[t]);
                                    v2[r] = Cell::Number(p2[pos]);
                                } else {
                                    v1[r] = Cell::Number(if hlevel == Some(1) { p1[t] } else { p2[pos] });
                                }
                            }
                        }
                    }
                }
                let ds_mut = self.dataset.as_mut().unwrap();
                drop_var_if_exact(ds_mut, &v1_name);
                ds_mut.add_variable(v1_name, VariableType::Double, v1)?;
                if let Some(vn2) = v2_name {
                    drop_var_if_exact(ds_mut, &vn2);
                    ds_mut.add_variable(vn2, VariableType::Double, v2)?;
                }
                Ok(true)
            }
        }
    }
}

/// Abbreviate a string Stata-style (`len <= max_len` unchanged; else prefix + `~` + last char).
fn cm_abbrev(s: &str, max_len: usize) -> String {
    let chars: Vec<char> = s.chars().collect();
    if chars.len() <= max_len {
        return s.to_string();
    }
    if max_len <= 2 {
        return chars[..max_len].iter().collect();
    }
    let keep_head = max_len - 2;
    let mut out: String = chars[..keep_head].iter().collect();
    out.push('~');
    out.push(*chars.last().unwrap());
    out
}

fn cm_lookup_matrix<'a>(mats: &'a HashMap<String, StataMatrix>, name: &str) -> Result<&'a StataMatrix, String> {
    if let Some(m) = mats.get(name) {
        return Ok(m);
    }
    let low = name.to_ascii_lowercase();
    for (k, v) in mats {
        if k.to_ascii_lowercase() == low {
            return Ok(v);
        }
    }
    Err(rc_err(111, format!("matrix {name} not found")))
}

fn build_probit_pattern_spec(
    mats: &HashMap<String, StataMatrix>,
    n_alts: usize,
    base_idx: usize,
    scale_idx: usize,
    corr_opt: Option<&str>,
    std_opt: Option<&str>,
) -> Result<ProbitCovSpec, String> {
    // 1. Standard deviations
    let mut std_map: Vec<Option<usize>> = vec![None; n_alts];
    let mut std_fixed: Vec<f64> = vec![1.0; n_alts];
    let mut std_pat_mat = vec![vec![0.0; n_alts]; 1];
    let mut std_remap: BTreeMap<i64, usize> = BTreeMap::new();
    let mut n_std_params = 0usize;

    let std_s = std_opt.unwrap_or("heteroskedastic").trim();
    let std_low = std_s.to_ascii_lowercase();
    if std_low.starts_with("hom") {
        // All equal to 1.0 (fixed for scale)
        for (j, sf) in std_fixed.iter_mut().enumerate() {
            *sf = 1.0;
            std_pat_mat[0][j] = 1.0;
        }
    } else if std_low.starts_with("pat") {
        let mname = std_s.split_whitespace().nth(1).ok_or_else(|| rc_err(198, "stddev(pattern) requires matrix name"))?;
        let mat = cm_lookup_matrix(mats, mname)?;
        for j in 0..n_alts {
            let v = mat.data.get(j).copied().unwrap_or(f64::NAN);
            if v.is_finite() && v > 0.0 && j != base_idx && j != scale_idx {
                let k = v.round() as i64;
                let idx = *std_remap.entry(k).or_insert_with(|| {
                    let id = n_std_params;
                    n_std_params += 1;
                    id
                });
                std_map[j] = Some(idx);
                std_pat_mat[0][j] = v;
            }
        }
    } else if std_low.starts_with("fix") {
        let mname = std_s.split_whitespace().nth(1).ok_or_else(|| rc_err(198, "stddev(fixed) requires matrix name"))?;
        let mat = cm_lookup_matrix(mats, mname)?;
        for j in 0..n_alts {
            let v = mat.data.get(j).copied().unwrap_or(1.0);
            if v.is_finite() && v > 0.0 {
                std_fixed[j] = v;
            }
        }
    } else {
        // Default heteroskedastic: free for all j != base_idx && j != scale_idx
        for j in 0..n_alts {
            if j != base_idx && j != scale_idx {
                std_map[j] = Some(n_std_params);
                std_pat_mat[0][j] = (n_std_params + 1) as f64;
                n_std_params += 1;
            }
        }
    }

    // 2. Correlations
    let mut cor_map: Vec<Vec<Option<usize>>> = vec![vec![None; n_alts]; n_alts];
    let mut cor_fixed: Vec<Vec<f64>> = vec![vec![0.0; n_alts]; n_alts];
    let mut cor_pat_mat = vec![vec![0.0; n_alts]; n_alts];
    for (i, row) in cor_pat_mat.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let mut cor_remap: BTreeMap<i64, usize> = BTreeMap::new();
    let mut n_cor_params = 0usize;

    let cor_s = corr_opt.unwrap_or("unstructured").trim();
    let cor_low = cor_s.to_ascii_lowercase();
    if cor_low.starts_with("ind") {
        // all off-diag fixed to 0
    } else if cor_low.starts_with("exch") {
        for i in 0..n_alts {
            if i == base_idx { continue; }
            for j in 0..i {
                if j == base_idx { continue; }
                cor_map[i][j] = Some(0);
                cor_pat_mat[i][j] = 1.0;
                cor_pat_mat[j][i] = 1.0;
            }
        }
        n_cor_params = if n_alts >= 3 { 1 } else { 0 };
    } else if cor_low.starts_with("pat") {
        let mname = cor_s.split_whitespace().nth(1).ok_or_else(|| rc_err(198, "correlation(pattern) requires matrix name"))?;
        let mat = cm_lookup_matrix(mats, mname)?;
        if mat.rows != n_alts || mat.cols != n_alts {
            return Err(rc_err(503, format!("matrix {mname} must be {n_alts} x {n_alts}")));
        }
        for i in 0..n_alts {
            if i == base_idx { continue; }
            for j in 0..i {
                if j == base_idx { continue; }
                let v = mat.data[i * mat.cols + j];
                if v.is_finite() && v > 0.0 {
                    let k = v.round() as i64;
                    let idx = *cor_remap.entry(k).or_insert_with(|| {
                        let id = n_cor_params;
                        n_cor_params += 1;
                        id
                    });
                    cor_map[i][j] = Some(idx);
                    cor_pat_mat[i][j] = v;
                    cor_pat_mat[j][i] = v;
                }
            }
        }
    } else if cor_low.starts_with("fix") {
        let mname = cor_s.split_whitespace().nth(1).ok_or_else(|| rc_err(198, "correlation(fixed) requires matrix name"))?;
        let mat = cm_lookup_matrix(mats, mname)?;
        for i in 0..n_alts {
            if i == base_idx { continue; }
            for j in 0..i {
                if j == base_idx { continue; }
                let v = mat.data[i * mat.cols + j];
                if v.is_finite() {
                    cor_fixed[i][j] = v;
                }
            }
        }
    } else {
        // unstructured
        for i in 0..n_alts {
            if i == base_idx { continue; }
            for j in 0..i {
                if j == base_idx { continue; }
                cor_map[i][j] = Some(n_cor_params);
                cor_pat_mat[i][j] = (n_cor_params + 1) as f64;
                cor_pat_mat[j][i] = (n_cor_params + 1) as f64;
                n_cor_params += 1;
            }
        }
    }

    let _ = (std_pat_mat, cor_pat_mat);
    Ok(ProbitCovSpec::Pattern {
        std_map,
        std_fixed,
        n_std_params,
        cor_map,
        cor_fixed,
        n_cor_params,
    })
}

fn print_cm_mat(sm: &StataMatrix, title: &str, note: Option<&str>) {
    println!("\n{title}");
    let mut hdr = format!("{:>12} |", "");
    for cn in &sm.col_names {
        hdr.push_str(&format!(" {:>10}", cn));
    }
    println!("{hdr}");
    println!("{}+{}", "-".repeat(13), "-".repeat(11 * sm.cols + 1));
    for i in 0..sm.rows {
        let mut line = format!("{:>12} |", sm.row_names[i]);
        for j in 0..sm.cols {
            let v = sm.data[i * sm.cols + j];
            line.push_str(&format!(" {:>10}", cm_fmt_g(v, 8)));
        }
        println!("{line}");
    }
    if let Some(n) = note {
        println!("\nNote: {n}");
    }
}

enum CmAtItemRaw {
    Gen { var: String, expr: String },
    Vals { var: String, vals: Vec<f64> },
}

#[derive(Clone)]
enum CmAtItem {
    Gen { col: usize, vals: Vec<Option<f64>> },
    Const { col: usize, val: f64 },
}

impl CmAtItem {
    fn col(&self) -> usize {
        match self {
            CmAtItem::Gen { col, .. } | CmAtItem::Const { col, .. } => *col,
        }
    }

    fn val_at(&self, row: usize) -> Option<f64> {
        match self {
            CmAtItem::Gen { vals, .. } => vals.get(row).copied().flatten(),
            CmAtItem::Const { val, .. } => Some(*val),
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum CmOvOp {
    Add(f64),
    Set(f64),
}

#[derive(Debug, Clone)]
enum CmDydxTarget {
    Continuous {
        col: usize,
        name: String,
        in_alt: bool,
        in_case: bool,
    },
    Discrete {
        col: usize,
        base_val: f64,
        level_val: f64,
        label: String,
        in_alt: bool,
        in_case: bool,
    },
}

impl CmDydxTarget {
    fn stripe_label(&self) -> &str {
        match self {
            CmDydxTarget::Continuous { name, .. } => name.as_str(),
            CmDydxTarget::Discrete { label, .. } => label.as_str(),
        }
    }

    fn in_alt(&self) -> bool {
        match self {
            CmDydxTarget::Continuous { in_alt, .. } | CmDydxTarget::Discrete { in_alt, .. } => *in_alt,
        }
    }

    fn in_case(&self) -> bool {
        match self {
            CmDydxTarget::Continuous { in_case, .. } | CmDydxTarget::Discrete { in_case, .. } => *in_case,
        }
    }
}

struct CmMarginCell {
    d_idx: usize,
    o_pos: usize,
    o_alt: usize,
    ai_pos: usize,
    alt_target: Option<usize>,
    s_idx: usize,
    lv_pos: usize,
    ov_pos: usize,
    estimable: bool,
}

fn cm_term_uses_col(term: &DesignTerm, col: usize) -> bool {
    match term {
        DesignTerm::Continuous(c) | DesignTerm::Indicator { col: c, .. } => *c == col,
        DesignTerm::Product(parts) => parts.iter().any(|p| cm_term_uses_col(p, col)),
    }
}

fn cm_term_uses_col_as_indicator(term: &DesignTerm, col: usize) -> bool {
    match term {
        DesignTerm::Indicator { col: c, .. } => *c == col,
        DesignTerm::Continuous(_) => false,
        DesignTerm::Product(parts) => parts.iter().any(|p| cm_term_uses_col_as_indicator(p, col)),
    }
}

fn cm_term_uses_col_as_continuous(term: &DesignTerm, col: usize) -> bool {
    match term {
        DesignTerm::Continuous(c) => *c == col,
        DesignTerm::Indicator { .. } => false,
        DesignTerm::Product(parts) => parts.iter().any(|p| cm_term_uses_col_as_continuous(p, col)),
    }
}

fn cm_collect_indicator_levels(term: &DesignTerm, col: usize, out: &mut Vec<f64>) {
    match term {
        DesignTerm::Indicator { col: c, level } if *c == col => {
            if !out.iter().any(|&v| (v - *level).abs() < 1e-12) {
                out.push(*level);
            }
        }
        DesignTerm::Product(parts) => {
            for p in parts {
                cm_collect_indicator_levels(p, col, out);
            }
        }
        _ => {}
    }
}

fn cm_set_ov(ovs: &mut Vec<(usize, f64)>, col: usize, val: f64) {
    if let Some(entry) = ovs.iter_mut().find(|(c, _)| *c == col) {
        entry.1 = val;
    } else {
        ovs.push((col, val));
    }
}

fn cm_get_ov(ovs: &[(usize, f64)], col: usize) -> Option<f64> {
    ovs.iter().find(|(c, _)| *c == col).map(|(_, v)| *v)
}

fn cm_eval_term_ov(term: &DesignTerm, row: &[Cell], ovs: &[(usize, f64)]) -> Option<f64> {
    match term {
        DesignTerm::Continuous(c) => cm_get_ov(ovs, *c).or_else(|| row.get(*c).and_then(Cell::as_number)),
        DesignTerm::Indicator { col: c, level } => {
            let v = cm_get_ov(ovs, *c).or_else(|| row.get(*c).and_then(Cell::as_number))?;
            Some(if (v - *level).abs() < 1e-12 { 1.0 } else { 0.0 })
        }
        DesignTerm::Product(parts) => {
            let mut prod = 1.0;
            for p in parts {
                prod *= cm_eval_term_ov(p, row, ovs)?;
            }
            Some(prod)
        }
    }
}

fn cm_parse_outcome_contrast(raw: &str) -> (String, Option<Vec<usize>>) {
    let low = raw.trim().to_ascii_lowercase();
    let op_part = low.split_once('.').map(|(a, _)| a).unwrap_or(&low);
    if let Some(lp) = op_part.find('(') {
        if let Some(rp) = op_part.rfind(')') {
            let op_name = op_part[..lp].trim().to_string();
            let inner = op_part[lp + 1..rp].trim();
            let mut codes = Vec::new();
            for tok in inner.split(|c: char| c.is_whitespace() || c == ',') {
                let t = tok.trim();
                if t.is_empty() {
                    continue;
                }
                if let Some((a, b)) = t.split_once('/') {
                    if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                        for k in lo..=hi {
                            codes.push(k);
                        }
                        continue;
                    }
                }
                if let Ok(k) = t.parse::<usize>() {
                    codes.push(k);
                }
            }
            return (op_name, (!codes.is_empty()).then_some(codes));
        }
    }
    (op_part.to_string(), None)
}

fn cm_parse_at_items(raw: &str) -> Result<Vec<CmAtItemRaw>, String> {
    // Normalize whitespace around '=' outside parens so `trcost = generate(...)` parses uniformly
    let chars: Vec<char> = raw.chars().collect();
    let mut normalized = String::with_capacity(chars.len());
    let mut depth = 0usize;
    let mut i = 0usize;
    while i < chars.len() {
        let ch = chars[i];
        if ch == '(' {
            depth += 1;
            normalized.push(ch);
            i += 1;
        } else if ch == ')' {
            depth = depth.saturating_sub(1);
            normalized.push(ch);
            i += 1;
        } else if ch == '=' && depth == 0 {
            while normalized.ends_with(|c: char| c.is_whitespace()) {
                normalized.pop();
            }
            normalized.push('=');
            i += 1;
            while i < chars.len() && chars[i].is_whitespace() {
                i += 1;
            }
        } else {
            normalized.push(ch);
            i += 1;
        }
    }
    let mut out = Vec::new();
    for tok in cm_opt_tokens(&normalized) {
        if let Some((lhs, rhs)) = tok.split_once('=') {
            let var = lhs.trim().to_string();
            let r = rhs.trim();
            if let Some(expr) = cm_opt_paren(r, &["generate", "gen", "g"]) {
                out.push(CmAtItemRaw::Gen {
                    var,
                    expr: expr.trim().to_string(),
                });
            } else {
                let inner = if r.starts_with('(') && r.ends_with(')') {
                    &r[1..r.len() - 1]
                } else {
                    r
                };
                let nl = parse_numlist(inner.trim())?;
                let vals: Vec<f64> = nl
                    .into_iter()
                    .map(|s| s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid number in at(): {s}"))))
                    .collect::<Result<Vec<_>, _>>()?;
                if vals.is_empty() {
                    return Err(rc_err(198, format!("empty numlist in at({tok})")));
                }
                out.push(CmAtItemRaw::Vals { var, vals });
            }
        }
    }
    Ok(out)
}

fn cm_wald_sub(b: &[f64], v: &[Vec<f64>], idxs: &[usize]) -> (usize, f64, f64) {
    let k = idxs.len();
    if k == 0 {
        return (0, 0.0, f64::NAN);
    }
    let b_sub: Vec<f64> = idxs.iter().map(|&i| b[i]).collect();
    let mut v_sub = vec![vec![0.0; k]; k];
    for i in 0..k {
        for j in 0..k {
            v_sub[i][j] = v[idxs[i]][idxs[j]];
        }
    }
    let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(&v_sub);
    let max_ev = evals.iter().map(|ev| ev.abs()).fold(0.0_f64, f64::max);
    let tol = max_ev.max(1e-30) * 1e-10;
    let mut df = 0usize;
    let mut chi2 = 0.0_f64;
    for col in 0..k {
        if evals[col] > tol {
            let mut proj = 0.0;
            for r in 0..k {
                proj += evecs[r][col] * b_sub[r];
            }
            chi2 += (proj * proj) / evals[col];
            df += 1;
        }
    }
    let pv = if df > 0 { chi2_sf(chi2.max(0.0), df as f64) } else { f64::NAN };
    (df, chi2, pv)
}
