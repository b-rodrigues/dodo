//! Stata interpreter bindings for `dsge`, `dsgenl`, `estat policy|transition|stable|steady|covariance`,
//! and `predict` after `dsge`/`dsgenl`.

use super::*;
use crate::dsge::{
    build_r_table, control_autocov, delta_method_vcov, estimate_dsge, kalman_filter,
    parse_linear_dsge, parse_nonlinear_dsge, split_parenthesized_eqs, ConstraintSystem, DsgeConfig,
    DsgeEstimation, DsgeKind, DsgeModel,
};
use crate::interpreter::coef_table::fmt_g;
use crate::interpreter::parser::{
    parse_paren_option, split_comma, split_names, split_option_tokens, split_qualifiers,
};
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::regression::{normal_cdf, normal_inv_cdf};

/// Format a Stata time scalar (`%tq`, `%tm`, `%ty`, `%td`, or generic numeric).
pub(super) fn format_time_value(v: f64, tsfmt: &str) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    let iv = v.round() as i64;
    let fl = tsfmt.to_ascii_lowercase();
    if fl.contains("tq") {
        let year = 1960 + iv.div_euclid(4);
        let qtr = iv.rem_euclid(4) + 1;
        format!("{year}q{qtr}")
    } else if fl.contains("tm") {
        let year = 1960 + iv.div_euclid(12);
        let mo = iv.rem_euclid(12) + 1;
        format!("{year}m{mo}")
    } else if fl.contains("ty") || (v - v.round()).abs() < 1e-9 {
        format!("{iv}")
    } else {
        format!("{v}")
    }
}

fn fmt_stata_coef(x: f64, width: usize) -> String {
    if !x.is_finite() {
        return format!("{:>width$}", ".");
    }
    let ax = x.abs();
    if ax == 0.0 {
        return format!("{:>width$}", "0");
    }
    let raw = fmt_g(x, 7);
    let trimmed = if raw.starts_with("0.") {
        raw[1..].to_string()
    } else if raw.starts_with("-0.") {
        format!("-{}", &raw[2..])
    } else {
        raw
    };
    format!("{trimmed:>width$}")
}

fn fmt_stata_se(x: f64, width: usize) -> String {
    if !x.is_finite() || x <= 0.0 {
        return format!("{:>width$}", ".");
    }
    let raw = fmt_g(x, 7);
    let trimmed = if raw.starts_with("0.") {
        raw[1..].to_string()
    } else {
        raw
    };
    format!("{trimmed:>width$}")
}

fn fmt_stata_z(x: f64) -> String {
    if !x.is_finite() {
        format!("{:>7}", ".")
    } else {
        format!("{x:>7.2}")
    }
}

fn fmt_stata_p(x: f64) -> String {
    if !x.is_finite() {
        format!("{:>7}", ".")
    } else {
        format!("{x:>7.3}")
    }
}

fn expand_numlist_basic(spec: &str) -> Vec<usize> {
    let mut out = Vec::new();
    let norm = spec.replace(',', " ");
    for tok in norm.split_whitespace() {
        if let Some((a, b)) = tok.split_once('/').or_else(|| tok.split_once('-')) {
            if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                let (s, e) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                for k in s..=e {
                    out.push(k);
                }
                continue;
            }
        }
        if let Ok(k) = tok.parse::<usize>() {
            out.push(k);
        }
    }
    out
}

/// Split trailing qualifiers (`if ...`, `in ...`) after the last `)` of DSGE equations.
fn split_dsge_eqs_and_qualifiers(main: &str) -> Result<(Vec<String>, String), String> {
    let chars: Vec<char> = main.chars().collect();
    let mut i = 0usize;
    let mut eq_end = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= chars.len() || chars[i] != '(' {
            break;
        }
        let mut depth = 0usize;
        let mut matched = false;
        while i < chars.len() {
            match chars[i] {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        i += 1;
                        eq_end = i;
                        matched = true;
                        break;
                    }
                }
                _ => {}
            }
            i += 1;
        }
        if !matched {
            return Err(rc_err(198, "unmatched '(' in DSGE equation list"));
        }
    }
    let eq_part: String = chars[..eq_end].iter().collect();
    let qual_part: String = chars[eq_end..].iter().collect();
    let eqs = split_parenthesized_eqs(&eq_part)?;
    Ok((eqs, qual_part.trim().to_string()))
}

/// Split top-level comma outside `(...)` and `{...}`.
fn split_dsge_comma(s: &str) -> (&str, &str) {
    let mut dp = 0usize;
    let mut db = 0usize;
    let mut in_q = false;
    for (idx, ch) in s.char_indices() {
        match ch {
            '"' => in_q = !in_q,
            '(' if !in_q => dp += 1,
            ')' if !in_q => dp = dp.saturating_sub(1),
            '{' if !in_q => db += 1,
            '}' if !in_q => db = db.saturating_sub(1),
            ',' if !in_q && dp == 0 && db == 0 => return (&s[..idx], &s[idx + 1..]),
            _ => {}
        }
    }
    (s, "")
}

/// Expand `stub*` or explicit names into `expected` variable names.
fn expand_predict_names(spec: &str, expected: usize, label: &str) -> Result<Vec<String>, String> {
    let toks = split_names(spec);
    if toks.is_empty() {
        return Err(rc_err(198, format!("predict requires {expected} {label} variable name(s)")));
    }
    if toks.len() == 1 && toks[0].ends_with('*') {
        let stub = toks[0].trim_end_matches('*');
        return Ok((1..=expected).map(|i| format!("{stub}{i}")).collect());
    }
    if toks.len() > expected || (label != "state" && toks.len() != expected) {
        return Err(rc_err(
            102,
            format!(
                "predict expected {expected} {label} variable(s), got {}",
                toks.len()
            ),
        ));
    }
    Ok(toks)
}

fn mat_to_stata(
    data_2d: &[Vec<f64>],
    row_names: Vec<String>,
    row_eqs: Vec<String>,
    col_names: Vec<String>,
    col_eqs: Vec<String>,
) -> StataMatrix {
    let rows = data_2d.len();
    let cols = if rows == 0 { 0 } else { data_2d[0].len() };
    let mut data = Vec::with_capacity(rows * cols);
    for row in data_2d {
        data.extend_from_slice(row);
    }
    StataMatrix {
        rows,
        cols,
        data,
        row_names,
        row_eqs,
        col_names,
        col_eqs,
    }
}

fn row_vec_to_stata(vals: &[f64], col_names: Vec<String>, col_eqs: Vec<String>) -> StataMatrix {
    StataMatrix {
        rows: 1,
        cols: vals.len(),
        data: vals.to_vec(),
        row_names: vec!["y1".to_string()],
        row_eqs: vec!["_".to_string()],
        col_names,
        col_eqs,
    }
}

fn normalize_param_lookup(name: &str) -> String {
    let t = name.trim();
    let t = t.strip_prefix("/structural:").unwrap_or(t);
    let t = t.strip_prefix("structural:").unwrap_or(t);
    let t = t.strip_prefix("/:").unwrap_or(t);
    let t = t.strip_prefix('/').unwrap_or(t);
    t.trim().to_string()
}

fn resolve_param_idx(model: &DsgeModel, raw: &str) -> Option<usize> {
    let key = normalize_param_lookup(raw);
    for (i, nm) in model.param_names.iter().enumerate() {
        if nm == &key {
            return Some(i);
        }
    }
    let np = model.n_param();
    for (j, s) in model.shocks.iter().enumerate() {
        if format!("sd(e.{s})") == key {
            return Some(np + j);
        }
    }
    None
}

impl Interpreter {
    pub(super) fn exec_dsge(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_dsge_common(DsgeKind::Linear, rest, quiet)
    }

    pub(super) fn exec_dsgenl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_dsge_common(DsgeKind::Nonlinear, rest, quiet)
    }

    fn exec_dsge_common(&mut self, kind: DsgeKind, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let cmd_name = match kind {
            DsgeKind::Linear => "dsge",
            DsgeKind::Nonlinear => "dsgenl",
        };
        let (main, opts_raw) = split_dsge_comma(trimmed);

        // Replay mode if no equations supplied
        if main.trim().is_empty() {
            let est = self
                .last_dsge
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mut level = self.level;
            let mut coeflegend = false;
            let mut nocnsreport = false;
            for tok in split_option_tokens(opts_raw) {
                let low = tok.to_ascii_lowercase();
                if low == "coeflegend" || low == "coefl" {
                    coeflegend = true;
                } else if low == "nocnsreport" || low == "nocnsr" {
                    nocnsreport = true;
                } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                    level = inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                }
            }
            self.store_dsge_results(&est, level);
            if !quiet {
                self.print_dsge_output(&est, level, coeflegend, nocnsreport);
            }
            return Ok(());
        }

        let (eq_strs, qual_str) = split_dsge_eqs_and_qualifiers(main)?;
        let mut cfg = DsgeConfig {
            quiet,
            ..DsgeConfig::default()
        };
        let mut level = self.level;
        let mut coeflegend = false;
        let mut nocnsreport = false;
        let mut cns_spec: Option<String> = None;
        let mut from_spec: Option<String> = None;
        let mut observed = Vec::new();
        let mut unobserved = Vec::new();
        let mut exostate = Vec::new();
        let mut endostate = Vec::new();
        let mut linear_approx = false;
        let mut steady_init_mat: Option<String> = None;

        for tok in split_option_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "solve" || low == "sol" {
                cfg.solve_only = true;
            } else if low == "noidencheck" || low == "noiden" {
                cfg.noidencheck = true;
            } else if low == "nodemean" || low == "nodem" {
                cfg.nodemean = true;
            } else if low == "post" {
                cfg.post_on_err = true;
            } else if low == "nolog" || low == "nol" {
                cfg.nolog = true;
            } else if low == "log" {
                cfg.nolog = false;
            } else if low == "difficult" || low == "diff" {
                // accepted
            } else if low == "coeflegend" || low == "coefl" {
                coeflegend = true;
            } else if low == "nocnsreport" || low == "nocnsr" {
                nocnsreport = true;
            } else if low == "linearapprox" || low == "linearapp" || low == "linapprox" {
                linear_approx = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["constraints", "constraint", "cns", "c"]) {
                cns_spec = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["from"]) {
                from_spec = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
                let v = inner.trim().to_ascii_lowercase();
                if v == "robust" || v == "rob" || v == "r" {
                    cfg.robust = true;
                } else if v == "oim" {
                    cfg.robust = false;
                } else {
                    return Err(rc_err(198, format!("vce({inner}) not supported by {cmd_name}")));
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&tok, &["iterate", "iter"]) {
                cfg.max_iter = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&tok, &["technique", "tech"]) {
                cfg.technique = inner.trim().to_string();
                let parts: Vec<&str> = inner.split_whitespace().collect();
                if parts.first().is_some_and(|s| s.eq_ignore_ascii_case("bfgs")) {
                    if let Some(n) = parts.get(1).and_then(|s| s.parse::<usize>().ok()) {
                        cfg.bfgs_iters = n;
                    } else {
                        cfg.bfgs_iters = cfg.max_iter;
                    }
                } else if parts.first().is_some_and(|s| s.eq_ignore_ascii_case("nr")) {
                    cfg.bfgs_iters = 0;
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["tolerance", "tol"]) {
                cfg.tol = inner.trim().parse::<f64>().unwrap_or(cfg.tol);
            } else if let Some(inner) = parse_paren_option(&tok, &["ltolerance", "ltol"]) {
                cfg.ltol = inner.trim().parse::<f64>().unwrap_or(cfg.ltol);
            } else if let Some(inner) = parse_paren_option(&tok, &["nrtolerance", "nrtol"]) {
                cfg.nrtol = inner.trim().parse::<f64>().unwrap_or(cfg.nrtol);
            } else if let Some(inner) = parse_paren_option(&tok, &["idtolerance", "idtol"]) {
                cfg.idtol = inner.trim().parse::<f64>().unwrap_or(cfg.idtol);
            } else if let Some(inner) = parse_paren_option(&tok, &["lintolerance", "lintol"]) {
                cfg.lintol = inner.trim().parse::<f64>().unwrap_or(cfg.lintol);
            } else if let Some(inner) = parse_paren_option(&tok, &["steadytolerance", "steadytol"]) {
                cfg.steady_tol = inner.trim().parse::<f64>().unwrap_or(cfg.steady_tol);
            } else if let Some(inner) = parse_paren_option(&tok, &["steadyinit"]) {
                steady_init_mat = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&tok, &["observed", "obs"]) {
                observed = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["unobserved", "unobs"]) {
                unobserved = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["exostate", "exost"]) {
                exostate = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["endostate", "endost"]) {
                endostate = split_names(&inner);
            } else if matches!(
                low.as_str(),
                "noci" | "nopvalues" | "nolstretch" | "trace" | "gradient" | "showstep" | "hessian" | "showtolerance"
            ) || parse_paren_option(&tok, &["cformat", "pformat", "sformat"]).is_some()
            {
                // accepted reporting/maximization options
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed")));
            }
        }

        // Verify tsset
        let tvar = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "time variable not set; use tsset"))?;

        // Parse model
        let model = match kind {
            DsgeKind::Linear => parse_linear_dsge(&eq_strs)?,
            DsgeKind::Nonlinear => parse_nonlinear_dsge(
                &eq_strs,
                &observed,
                &unobserved,
                &exostate,
                &endostate,
                linear_approx,
            )?,
        };

        // Load steadyinit matrix if supplied
        if let Some(ref mname) = steady_init_mat {
            let m = resolve_matrix(
                mname,
                &self.matrices,
                &self.r_matrices,
                &self.e_matrices,
                self.last_regression.as_ref(),
            )
            .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?;
            cfg.steady_init = Some(m.data.clone());
        }

        // Build initial parameter vector & constraints
        let mut init_theta = model.default_theta();
        if let Some(ref fs) = from_spec {
            self.apply_dsge_from(fs, &model, &mut init_theta)?;
        }
        let cns = if let Some(ref cs) = cns_spec {
            self.build_dsge_constraints(cs, &model, &init_theta)?
        } else {
            ConstraintSystem::unconstrained(&init_theta)
        };

        // Extract sample data
        let (y_data, t_vals, sample_mask, tsfmt) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let t_col = ds.column_index(&tvar)?;
            let tsfmt = ds.variables[t_col].format.clone();
            let obs_cols: Vec<usize> = model
                .observed
                .iter()
                .map(|nm| ds.column_index(nm))
                .collect::<Result<Vec<_>, _>>()?;
            let (_, quals) = split_qualifiers(&qual_str)?;
            let mask_q = self.selected_mask(ds, &quals)?;
            let mut rows_info: Vec<(f64, usize, Vec<Option<f64>>)> = Vec::new();
            let mut sample_mask = vec![false; ds.row_count()];
            for (r, &sel) in mask_q.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(tv) = ds.rows[r][t_col].as_number() else {
                    continue;
                };
                if !tv.is_finite() {
                    continue;
                }
                let vals: Vec<Option<f64>> = obs_cols
                    .iter()
                    .map(|&c| ds.rows[r][c].as_number().filter(|v| v.is_finite()))
                    .collect();
                if vals.iter().all(Option::is_some) {
                    sample_mask[r] = true;
                    rows_info.push((tv, r, vals));
                }
            }
            rows_info.sort_by(|a, b| a.0.total_cmp(&b.0));
            if rows_info.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let y_data: Vec<Vec<Option<f64>>> = rows_info.iter().map(|(_, _, v)| v.clone()).collect();
            let t_vals: Vec<f64> = rows_info.iter().map(|(tv, _, _)| *tv).collect();
            (y_data, t_vals, sample_mask, tsfmt)
        };
        let t_min = *t_vals.first().unwrap();
        let t_max = *t_vals.last().unwrap();
        let t_mins = format_time_value(t_min, &tsfmt);
        let t_maxs = format_time_value(t_max, &tsfmt);
        let cmdline = format!("{cmd_name} {}", rest.trim());

        let est = estimate_dsge(
            model,
            init_theta,
            cns,
            y_data,
            t_vals,
            sample_mask,
            tvar,
            t_min,
            t_max,
            t_mins,
            t_maxs,
            tsfmt,
            cmdline,
            &cfg,
        )?;

        self.store_dsge_results(&est, level);
        if !quiet {
            self.print_dsge_output(&est, level, coeflegend, nocnsreport);
        }
        Ok(())
    }

    fn apply_dsge_from(
        &self,
        spec: &str,
        model: &DsgeModel,
        theta: &mut [f64],
    ) -> Result<(), String> {
        let (main, subopts) = split_comma(spec.trim());
        let is_copy = subopts
            .split_whitespace()
            .any(|t| t.eq_ignore_ascii_case("copy"));
        let trimmed = main.trim();
        if trimmed.is_empty() {
            return Ok(());
        }
        if trimmed.contains('=') {
            // name=val list (e.g. `psi=1.5 chi=0.8` or `beta=0.96 eta=1 ...`)
            for tok in trimmed.split_whitespace() {
                if let Some((nm, vs)) = tok.split_once('=') {
                    let val = vs
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid from() value '{vs}'")))?;
                    if let Some(idx) = resolve_param_idx(model, nm) {
                        theta[idx] = val;
                    }
                }
            }
            return Ok(());
        }
        // Matrix name
        let mat = resolve_matrix(
            trimmed,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| rc_err(111, format!("matrix {trimmed} not found")))?;
        if is_copy || mat.has_default_col_names() {
            let n = mat.data.len().min(theta.len());
            theta[..n].copy_from_slice(&mat.data[..n]);
        } else {
            let mut matched_any = false;
            for j in 0..mat.cols {
                let cn = mat.col_names.get(j).map(String::as_str).unwrap_or("");
                let eq = mat.col_eqs.get(j).map(String::as_str).unwrap_or("");
                let full = if !eq.is_empty() && eq != "_" {
                    format!("{eq}:{cn}")
                } else {
                    cn.to_string()
                };
                if let Some(idx) = resolve_param_idx(model, &full)
                    .or_else(|| resolve_param_idx(model, cn))
                {
                    theta[idx] = mat.data[j];
                    matched_any = true;
                }
            }
            if !matched_any {
                let n = mat.data.len().min(theta.len());
                theta[..n].copy_from_slice(&mat.data[..n]);
            }
        }
        Ok(())
    }

    fn build_dsge_constraints(
        &self,
        spec: &str,
        model: &DsgeModel,
        init_theta: &[f64],
    ) -> Result<ConstraintSystem, String> {
        let ids = expand_numlist_basic(spec);
        let p = model.n_total_param();
        let env = self.scalar_env();
        let mut rows = Vec::new();
        for id in ids {
            let Some(raw) = self.constraints.get(&id) else {
                continue;
            };
            let Some((lhs, rhs)) = raw.split_once('=') else {
                return Err(rc_err(198, format!("invalid constraint {id}: {raw}")));
            };
            let rhs_val = match evaluate(rhs.trim(), &env)? {
                Cell::Number(v) if v.is_finite() => v,
                _ => return Err(rc_err(198, format!("invalid RHS in constraint {id}: {raw}"))),
            };
            let mut coeffs = vec![0.0; p];
            let lhs_t = lhs.trim();
            // Handle `_b[name]` or `[/eq]name`
            let mut pname_clean = lhs_t.to_string();
            if let Some(rest) = lhs_t.strip_prefix("_b[") {
                if let Some(end) = rest.find(']') {
                    pname_clean = rest[..end].to_string();
                }
            } else if lhs_t.starts_with('[') {
                if let Some(end) = lhs_t.find(']') {
                    let eq = &lhs_t[1..end];
                    let nm = lhs_t[end + 1..].trim();
                    pname_clean = format!("{eq}:{nm}");
                }
            }
            let idx = resolve_param_idx(model, &pname_clean)
                .ok_or_else(|| rc_err(111, format!("parameter '{lhs_t}' not found in model")))?;
            coeffs[idx] = 1.0;
            let stripes = model.param_stripes();
            let (eq, nm) = &stripes[idx];
            let desc = format!("[{eq}]{nm} = {}", fmt_g(rhs_val, 8));
            rows.push((coeffs, rhs_val, desc));
        }
        ConstraintSystem::from_equations(init_theta, &rows)
    }

    pub(super) fn store_dsge_results(&mut self, est: &DsgeEstimation, level: f64) {
        let model = &est.model;
        let cmd = match model.kind {
            DsgeKind::Linear => "dsge",
            DsgeKind::Nonlinear => "dsgenl",
        };
        let title = match model.kind {
            DsgeKind::Linear => "DSGE model",
            DsgeKind::Nonlinear => "First-order DSGE model",
        };
        let p = model.n_total_param();
        let stripes = model.param_stripes();
        let col_eqs: Vec<String> = stripes.iter().map(|(e, _)| e.clone()).collect();
        let col_names: Vec<String> = stripes.iter().map(|(_, n)| n.clone()).collect();
        let np = model.n_param();
        let is_sd: Vec<bool> = (0..p).map(|j| j >= np).collect();

        let mut e_results = HashMap::new();
        e_results.insert("N".to_string(), Cell::Number(est.y_data.len() as f64));
        e_results.insert("k".to_string(), Cell::Number(p as f64));
        e_results.insert("k_eq".to_string(), Cell::Number((1 + model.n_shock()) as f64));
        e_results.insert("k_dv".to_string(), Cell::Number(model.observed.len() as f64));
        e_results.insert("k_state".to_string(), Cell::Number(model.n_state() as f64));
        e_results.insert("k_control".to_string(), Cell::Number(model.n_control() as f64));
        e_results.insert("k_shock".to_string(), Cell::Number(model.n_shock() as f64));
        e_results.insert("k_observed".to_string(), Cell::Number(model.observed.len() as f64));
        e_results.insert("k_stable".to_string(), Cell::Number(est.sol.k_stable as f64));
        e_results.insert(
            "ll".to_string(),
            if est.ll.is_finite() {
                Cell::Number(est.ll)
            } else {
                Cell::Missing
            },
        );
        e_results.insert("tmin".to_string(), Cell::Number(est.t_min));
        e_results.insert("tmax".to_string(), Cell::Number(est.t_max));
        e_results.insert("rank".to_string(), Cell::Number(est.rank as f64));
        e_results.insert("ic".to_string(), Cell::Number(est.ic as f64));
        e_results.insert("rc".to_string(), Cell::Number(est.rc as f64));
        e_results.insert(
            "converged".to_string(),
            Cell::Number(if est.converged { 1.0 } else { 0.0 }),
        );
        e_results.insert("cmd".to_string(), Cell::String(cmd.to_string()));
        e_results.insert("cmdline".to_string(), Cell::String(est.cmdline.clone()));
        e_results.insert("depvar".to_string(), Cell::String(model.observed.join(" ")));
        e_results.insert("state".to_string(), Cell::String(model.states.join(" ")));
        e_results.insert("control".to_string(), Cell::String(model.controls.join(" ")));
        e_results.insert("observed".to_string(), Cell::String(model.observed.join(" ")));
        if model.kind == DsgeKind::Nonlinear {
            e_results.insert("shock".to_string(), Cell::String(model.shocks.join(" ")));
        }
        e_results.insert("title".to_string(), Cell::String(title.to_string()));
        e_results.insert("tvar".to_string(), Cell::String(est.t_var.clone()));
        e_results.insert("tmins".to_string(), Cell::String(est.t_mins.clone()));
        e_results.insert("tmaxs".to_string(), Cell::String(est.t_maxs.clone()));
        e_results.insert("tsfmt".to_string(), Cell::String(est.tsfmt.clone()));
        e_results.insert("vce".to_string(), Cell::String(est.vce.clone()));
        e_results.insert(
            "vcetype".to_string(),
            Cell::String(if est.vce == "robust" { "Robust" } else { "" }.to_string()),
        );
        e_results.insert("opt".to_string(), Cell::String("ml".to_string()));
        e_results.insert("method".to_string(), Cell::String("lf".to_string()));
        e_results.insert("idencheck".to_string(), Cell::String(est.idencheck.clone()));
        e_results.insert("technique".to_string(), Cell::String("bfgs nr".to_string()));
        e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        e_results.insert("estat_cmd".to_string(), Cell::String("".to_string()));
        e_results.insert("predict".to_string(), Cell::String("".to_string()));
        e_results.insert("marginsnotok".to_string(), Cell::String("_ALL".to_string()));

        let mut e_matrices = HashMap::new();
        e_matrices.insert(
            "b".to_string(),
            row_vec_to_stata(&est.theta, col_names.clone(), col_eqs.clone()),
        );
        e_matrices.insert(
            "V".to_string(),
            mat_to_stata(
                &est.vcov,
                col_names.clone(),
                col_eqs.clone(),
                col_names.clone(),
                col_eqs.clone(),
            ),
        );
        e_matrices.insert(
            "V_modelbased".to_string(),
            mat_to_stata(
                &est.vcov_modelbased,
                col_names.clone(),
                col_eqs.clone(),
                col_names.clone(),
                col_eqs.clone(),
            ),
        );
        e_matrices.insert(
            "gradient".to_string(),
            row_vec_to_stata(&est.gradient, col_names.clone(), col_eqs.clone()),
        );
        if !est.cns.cns_mat.is_empty() {
            let mut cn = col_names.clone();
            cn.push("_r".to_string());
            let mut ce = col_eqs.clone();
            ce.push("_".to_string());
            let rn = (1..=est.cns.cns_mat.len())
                .map(|i| format!("c{i}"))
                .collect();
            let re = vec!["_".to_string(); est.cns.cns_mat.len()];
            e_matrices.insert("Cns".to_string(), mat_to_stata(&est.cns.cns_mat, rn, re, cn, ce));
        }
        e_matrices.insert(
            "ilog".to_string(),
            row_vec_to_stata(
                &est.ilog,
                (1..=est.ilog.len()).map(|i| format!("c{i}")).collect(),
                vec!["_".to_string(); est.ilog.len()],
            ),
        );
        let eig_mags: Vec<f64> = est
            .sol
            .eigs
            .iter()
            .map(|&(re, im)| (re * re + im * im).sqrt())
            .collect();
        e_matrices.insert(
            "eigenvalues".to_string(),
            row_vec_to_stata(
                &eig_mags,
                (1..=eig_mags.len()).map(|i| format!("c{i}")).collect(),
                vec!["_".to_string(); eig_mags.len()],
            ),
        );
        e_matrices.insert(
            "policy".to_string(),
            mat_to_stata(
                &est.sol.g,
                model.controls.clone(),
                vec!["_".to_string(); model.n_control()],
                model.states.clone(),
                vec!["_".to_string(); model.n_state()],
            ),
        );
        e_matrices.insert(
            "transition".to_string(),
            mat_to_stata(
                &est.sol.h,
                model.states.iter().map(|s| format!("F.{s}")).collect(),
                vec!["_".to_string(); model.n_state()],
                model.states.clone(),
                vec!["_".to_string(); model.n_state()],
            ),
        );
        e_matrices.insert(
            "shock_coeff".to_string(),
            mat_to_stata(
                &est.sol.m,
                model.states.clone(),
                vec!["_".to_string(); model.n_state()],
                model.shocks.iter().map(|s| format!("e.{s}")).collect(),
                vec!["_".to_string(); model.n_shock()],
            ),
        );
        if model.kind == DsgeKind::Nonlinear {
            let mut ss_names = model.states.clone();
            ss_names.extend(model.controls.iter().cloned());
            e_matrices.insert(
                "steady".to_string(),
                row_vec_to_stata(
                    &est.sol.steady,
                    ss_names,
                    vec!["_".to_string(); model.n_var()],
                ),
            );
        }

        // Populate _b[...] and _se[...] lookup maps with both full and bare names
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, (eq, nm)) in stripes.iter().enumerate() {
            let bv = est.theta[j];
            let vj = est.vcov[j][j];
            let sv = if vj > 1e-24 { vj.sqrt() } else { 0.0 };
            b_map.insert(format!("{eq}:{nm}"), bv);
            b_map.insert(nm.clone(), bv);
            se_map.insert(format!("{eq}:{nm}"), sv);
            se_map.insert(nm.clone(), sv);
        }

        // Store r(table)
        let rtab_data = build_r_table(&est.theta, &est.vcov, level, &is_sd);
        let r_names = vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
            .into_iter()
            .map(str::to_string)
            .collect();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert(
            "table".to_string(),
            StataMatrix {
                rows: 9,
                cols: p,
                data: rtab_data,
                row_names: r_names,
                row_eqs: vec!["_".to_string(); 9],
                col_names,
                col_eqs,
            },
        );

        self.e_results = e_results;
        self.e_matrices = e_matrices;
        self.e_sample = Some(est.sample_mask.clone());
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.last_regression = None;
        self.last_dsge = Some(est.clone());
    }

    pub(super) fn print_dsge_output(
        &self,
        est: &DsgeEstimation,
        level: f64,
        coeflegend: bool,
        nocnsreport: bool,
    ) {
        let model = &est.model;
        let title = match model.kind {
            DsgeKind::Linear => "DSGE model",
            DsgeKind::Nonlinear => "First-order DSGE model",
        };
        let ll_str = crate::dsge::format_ll_stata(est.ll);
        println!("{title}");
        println!(
            "Sample: {:<32} Number of obs = {:>6}",
            format!("{} thru {}", est.t_mins, est.t_maxs),
            est.y_data.len()
        );
        println!("Log likelihood = {ll_str}");
        if !nocnsreport {
            for (i, d) in est.cns.descriptions.iter().enumerate() {
                println!(" ({:>2}) {d}", i + 1);
            }
        }
        println!();

        let dep_hdr = if model.observed.len() == 1 {
            model.observed[0].as_str()
        } else {
            ""
        };
        let lvl_int = if (level - level.round()).abs() < 1e-6 {
            format!("{}", level.round() as i64)
        } else {
            format!("{level}")
        };
        let alpha = (1.0 - level / 100.0) / 2.0;
        let z_crit = -normal_inv_cdf(alpha);

        if coeflegend {
            println!("{dep_hdr:>13} | Coefficient  Legend");
            println!("--------------+--------------------------------");
            println!("/structural   |");
            for (j, nm) in model.param_names.iter().enumerate() {
                println!(
                    "{nm:>13} | {}  _b[{nm}]",
                    fmt_stata_coef(est.theta[j], 11)
                );
            }
            println!("--------------+--------------------------------");
            for (k, s) in model.shocks.iter().enumerate() {
                let j = model.n_param() + k;
                let lbl = format!("sd(e.{s})");
                println!(
                    "{lbl:>13} | {}  _b[/:{lbl}]",
                    fmt_stata_coef(est.theta[j], 11)
                );
            }
        } else {
            let vce_lbl = if est.vce == "robust" { "Robust" } else { "" };
            if !vce_lbl.is_empty() {
                println!("{:>26}  {:>11}", "", vce_lbl);
            }
            println!(
                "{dep_hdr:>13} | Coefficient   Std. err.       z    P>|z|     [{lvl_int}% conf. interval]"
            );
            println!("--------------+----------------------------------------------------------------");
            println!("/structural   |");
            for (j, nm) in model.param_names.iter().enumerate() {
                let bj = est.theta[j];
                if est.cns.is_fixed[j] {
                    println!(
                        "{nm:>13} | {}  (constrained)",
                        fmt_stata_coef(bj, 11)
                    );
                    continue;
                }
                let vj = est.vcov[j][j];
                if !est.solve_only && vj > 1e-24 {
                    let se = vj.sqrt();
                    let z = bj / se;
                    let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                    let lo = bj - z_crit * se;
                    let hi = bj + z_crit * se;
                    println!(
                        "{nm:>13} | {} {} {}  {}    {}   {}",
                        fmt_stata_coef(bj, 11),
                        fmt_stata_se(se, 11),
                        fmt_stata_z(z),
                        fmt_stata_p(pv),
                        fmt_stata_coef(lo, 11),
                        fmt_stata_coef(hi, 11)
                    );
                } else {
                    println!(
                        "{nm:>13} | {}           .       .        .              .             .",
                        fmt_stata_coef(bj, 11)
                    );
                }
            }
            println!("--------------+----------------------------------------------------------------");
            for (k, s) in model.shocks.iter().enumerate() {
                let j = model.n_param() + k;
                let bj = est.theta[j];
                let lbl = format!("sd(e.{s})");
                let vj = est.vcov[j][j];
                if !est.solve_only && vj > 1e-24 {
                    let se = vj.sqrt();
                    let lo = bj - z_crit * se;
                    let hi = bj + z_crit * se;
                    println!(
                        "{lbl:>13} | {} {}                       {}   {}",
                        fmt_stata_coef(bj, 11),
                        fmt_stata_se(se, 11),
                        fmt_stata_coef(lo, 11),
                        fmt_stata_coef(hi, 11)
                    );
                } else {
                    println!(
                        "{lbl:>13} | {}           .                                .             .",
                        fmt_stata_coef(bj, 11)
                    );
                }
            }
        }
        println!("-------------------------------------------------------------------------------");
        if est.idencheck == "skipped" {
            println!("Note: Skipped identification check.");
        }
        if !est.sol.stable {
            println!("Warning: Model cannot be solved at current parameter values. Current values");
            println!("         imply a model that is not saddle-path stable.");
        } else if est.solve_only {
            if model.kind == DsgeKind::Nonlinear {
                println!("Note: Model solved at specified parameters; maximization options ignored.");
            } else {
                println!("Note: Model solved at specified parameters.");
            }
        }
    }

    // -----------------------------------------------------------------------
    // estat policy | transition | stable | steady | covariance
    // -----------------------------------------------------------------------

    pub(super) fn exec_estat_dsge_policy(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_, opts_part) = split_comma(rest.trim());
        let mut compact = false;
        let mut post = false;
        let mut level = self.level;
        for tok in split_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if low == "compact" || low == "comp" {
                compact = true;
            } else if low == "post" {
                post = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let ny = est.model.n_control();
        let nx = est.model.n_state();
        let (vals, vcov) = delta_method_vcov(&est, |_th, sol| {
            let mut v = Vec::with_capacity(ny * nx);
            for row in &sol.g {
                v.extend_from_slice(row);
            }
            v
        })?;
        let mut col_eqs = Vec::with_capacity(ny * nx);
        let mut col_names = Vec::with_capacity(ny * nx);
        for cnm in &est.model.controls {
            for snm in &est.model.states {
                col_eqs.push(cnm.clone());
                col_names.push(snm.clone());
            }
        }
        let pol_mat = mat_to_stata(
            &est.sol.g,
            est.model.controls.clone(),
            vec!["_".to_string(); ny],
            est.model.states.clone(),
            vec!["_".to_string(); nx],
        );
        let b_mat = row_vec_to_stata(&vals, col_names.clone(), col_eqs.clone());
        let v_mat = mat_to_stata(&vcov, col_names.clone(), col_eqs.clone(), col_names.clone(), col_eqs.clone());

        if !quiet {
            if compact {
                println!("Policy matrix");
                print!("{:>13} |", "");
                for snm in &est.model.states {
                    print!(" {snm:>11}");
                }
                println!();
                for (i, cnm) in est.model.controls.iter().enumerate() {
                    print!("{cnm:>13} |");
                    for j in 0..nx {
                        print!(" {}", fmt_stata_coef(est.sol.g[i][j], 11));
                    }
                    println!();
                }
            } else {
                print_delta_table(
                    "Policy matrix",
                    &col_eqs,
                    &col_names,
                    &vals,
                    &vcov,
                    level,
                );
                if !est.cns.descriptions.is_empty() || est.solve_only {
                    println!("Note: Standard errors reported as missing for constrained policy matrix values.");
                }
            }
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("policy".to_string(), pol_mat.clone());
        self.r_matrices.insert("b".to_string(), b_mat.clone());
        self.r_matrices.insert("V".to_string(), v_mat.clone());
        if post {
            self.post_dsge_estat(&col_eqs, &col_names, &vals, &vcov, b_mat, v_mat, Some(("policy", pol_mat)));
        }
        Ok(())
    }

    pub(super) fn exec_estat_dsge_transition(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_, opts_part) = split_comma(rest.trim());
        let mut compact = false;
        let mut post = false;
        let mut level = self.level;
        for tok in split_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if low == "compact" || low == "comp" {
                compact = true;
            } else if low == "post" {
                post = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let nx = est.model.n_state();
        let (vals, vcov) = delta_method_vcov(&est, |_th, sol| {
            let mut v = Vec::with_capacity(nx * nx);
            for row in &sol.h {
                v.extend_from_slice(row);
            }
            v
        })?;
        let mut col_eqs = Vec::with_capacity(nx * nx);
        let mut col_names = Vec::with_capacity(nx * nx);
        for s1 in &est.model.states {
            for s2 in &est.model.states {
                col_eqs.push(format!("F.{s1}"));
                col_names.push(s2.clone());
            }
        }
        let tr_mat = mat_to_stata(
            &est.sol.h,
            est.model.states.iter().map(|s| format!("F.{s}")).collect(),
            vec!["_".to_string(); nx],
            est.model.states.clone(),
            vec!["_".to_string(); nx],
        );
        let b_mat = row_vec_to_stata(&vals, col_names.clone(), col_eqs.clone());
        let v_mat = mat_to_stata(&vcov, col_names.clone(), col_eqs.clone(), col_names.clone(), col_eqs.clone());

        if !quiet {
            if compact {
                println!("Transition matrix of state variables");
                print!("{:>13} |", "");
                for snm in &est.model.states {
                    print!(" {snm:>11}");
                }
                println!();
                for (i, snm) in est.model.states.iter().enumerate() {
                    println!("{snm:>13} |");
                    print!("{:>13} |", "F1.");
                    for j in 0..nx {
                        print!(" {}", fmt_stata_coef(est.sol.h[i][j], 11));
                    }
                    println!();
                }
            } else {
                print_delta_table(
                    "Transition matrix of state variables",
                    &col_eqs,
                    &col_names,
                    &vals,
                    &vcov,
                    level,
                );
                println!("Note: Standard errors reported as missing for constrained transition matrix values.");
            }
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("transition".to_string(), tr_mat.clone());
        self.r_matrices.insert("b".to_string(), b_mat.clone());
        self.r_matrices.insert("V".to_string(), v_mat.clone());
        if post {
            self.post_dsge_estat(&col_eqs, &col_names, &vals, &vcov, b_mat, v_mat, Some(("transition", tr_mat)));
        }
        Ok(())
    }

    pub(super) fn exec_estat_dsge_stable(&mut self, quiet: bool) -> Result<(), String> {
        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let nx = est.model.n_state();
        let n_tot = est.sol.eigs.len();
        let mut stable_list = Vec::new();
        let mut unstable_list = Vec::new();
        for &(re, im) in &est.sol.eigs {
            let mag = (re * re + im * im).sqrt();
            if mag.is_finite() && mag < 1.0 - 1e-12 {
                stable_list.push((re, im, mag));
            } else {
                unstable_list.push((re, im, mag));
            }
        }
        let is_stable = stable_list.len() == nx;
        if !quiet {
            println!("Stability results");
            println!();
            println!("{:>12}   Eigenvalues", "");
            println!("---------------------------");
            for &(re, im, _mag) in &stable_list {
                let s = if im.abs() < 1e-10 {
                    fmt_stata_coef(re, 12)
                } else {
                    format!("{:>12}", format!("{:.4}+{:.4}i", re, im.abs()))
                };
                println!("{:>12}   {s}", "stable");
            }
            for &(re, im, _mag) in &unstable_list {
                let s = if !re.is_finite() {
                    format!("{:>12}", "inf")
                } else if im.abs() < 1e-10 {
                    fmt_stata_coef(re, 12)
                } else {
                    format!("{:>12}", format!("{:.4}+{:.4}i", re, im.abs()))
                };
                println!("{:>12}   {s}", "unstable");
            }
            println!("---------------------------");
            if is_stable {
                println!("The process is saddle-path stable.");
            } else {
                println!("The process is not saddle-path stable.");
                println!(
                    "The process is saddle-path stable when there are {nx} stable eigenvalues and {} unstable eigenvalues.",
                    n_tot.saturating_sub(nx)
                );
            }
        }
        let mut mags = Vec::with_capacity(n_tot);
        for &(_, _, m) in stable_list.iter().chain(unstable_list.iter()) {
            mags.push(m);
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert(
            "stable".to_string(),
            Cell::Number(if is_stable { 1.0 } else { 0.0 }),
        );
        self.r_matrices.insert(
            "eigenvalues".to_string(),
            row_vec_to_stata(
                &mags,
                (1..=mags.len()).map(|i| format!("c{i}")).collect(),
                vec!["_".to_string(); mags.len()],
            ),
        );
        Ok(())
    }

    pub(super) fn exec_estat_dsge_steady(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if est.model.kind != DsgeKind::Nonlinear {
            return Err(rc_err(321, "estat steady is valid only after dsgenl"));
        }
        let (_, opts_part) = split_comma(rest.trim());
        let mut compact = false;
        let mut level = self.level;
        for tok in split_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if low == "compact" || low == "comp" {
                compact = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let mut names = est.model.states.clone();
        names.extend(est.model.controls.iter().cloned());
        let (vals, vcov) = delta_method_vcov(&est, |_th, sol| sol.steady.clone())?;
        let eqs = vec![String::new(); names.len()];
        if !quiet {
            if compact {
                println!("Location of model steady-state");
                println!("{:>13} | Coefficient", "");
                for (nm, &v) in names.iter().zip(vals.iter()) {
                    println!("{nm:>13} | {v:>11.2}");
                }
            } else {
                print_delta_table(
                    "Location of model steady-state",
                    &eqs,
                    &names,
                    &vals,
                    &vcov,
                    level,
                );
                if !est.cns.descriptions.is_empty() || est.solve_only {
                    println!("Note: Standard errors reported as missing for constrained steady-state values.");
                }
            }
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert(
            "steady".to_string(),
            row_vec_to_stata(&vals, names, vec!["_".to_string(); vals.len()]),
        );
        Ok(())
    }

    pub(super) fn exec_estat_dsge_covariance(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_part) = split_comma(rest.trim());
        let mut add_cov_raw = Vec::new();
        let mut nocov = false;
        let mut post = false;
        let mut level = self.level;
        for tok in split_option_tokens(opts_part) {
            let low = tok.to_ascii_lowercase();
            if low == "nocovariance" || low == "nocov" {
                nocov = true;
            } else if low == "post" {
                post = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["addcovariance", "addcov"]) {
                add_cov_raw = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        if nocov && !add_cov_raw.is_empty() {
            return Err(rc_err(
                198,
                "options nocovariance and addcovariance() may not be combined",
            ));
        }

        let parse_ctrl_lag = |tok: &str| -> Result<(usize, usize, String), String> {
            let (lag, base) = if let Some((op, nm)) = tok.split_once('.') {
                let op_low = op.to_ascii_lowercase();
                let ord = if op_low == "l" {
                    1usize
                } else if let Some(dig) = op_low.strip_prefix('l') {
                    dig.parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid lag operator '{op}.'")))?
                } else {
                    return Err(rc_err(198, format!("invalid operator '{op}.' in estat covariance")));
                };
                (ord, nm.to_string())
            } else {
                (0usize, tok.to_string())
            };
            let ci = est
                .model
                .controls
                .iter()
                .position(|c| c == &base)
                .ok_or_else(|| rc_err(111, format!("control variable '{base}' not found")))?;
            let disp = if lag == 0 {
                base
            } else if lag == 1 {
                format!("L.{base}")
            } else {
                format!("L{lag}.{base}")
            };
            Ok((ci, lag, disp))
        };

        let varlist_raw = split_names(main.trim());
        let primary: Vec<(usize, usize, String)> = if varlist_raw.is_empty() {
            est.model
                .controls
                .iter()
                .enumerate()
                .map(|(i, c)| (i, 0, c.clone()))
                .collect()
        } else {
            varlist_raw
                .iter()
                .map(|t| parse_ctrl_lag(t))
                .collect::<Result<Vec<_>, _>>()?
        };
        let add_list: Vec<(usize, usize, String)> = add_cov_raw
            .iter()
            .map(|t| parse_ctrl_lag(t))
            .collect::<Result<Vec<_>, _>>()?;

        // Build requested covariance items: `(eq, label, c1, lag1, c2, lag2)`
        let mut items: Vec<(String, String, usize, usize, usize, usize)> = Vec::new();
        for (idx, &(c1, l1, ref nm1)) in primary.iter().enumerate() {
            items.push((nm1.clone(), format!("var({nm1})"), c1, l1, c1, l1));
            if !nocov {
                if add_list.is_empty() {
                    for &(c2, l2, ref nm2) in primary.iter().skip(idx + 1) {
                        items.push((
                            nm1.clone(),
                            format!("cov({nm1},{nm2})"),
                            c1,
                            l1,
                            c2,
                            l2,
                        ));
                    }
                } else {
                    // Pair with other primary variables (using canonical index order so (y,c) matches Stata)
                    for (jdx, &(c2, l2, ref nm2)) in primary.iter().enumerate() {
                        if jdx == idx {
                            continue;
                        }
                        let (a, b) = if idx < jdx {
                            (nm1, nm2)
                        } else {
                            (nm2, nm1)
                        };
                        items.push((
                            nm1.clone(),
                            format!("cov({a},{b})"),
                            c1,
                            l1,
                            c2,
                            l2,
                        ));
                    }
                    // Pair with addcovariance list
                    for &(c2, l2, ref nm2) in &add_list {
                        items.push((
                            nm1.clone(),
                            format!("cov({nm1},{nm2})"),
                            c1,
                            l1,
                            c2,
                            l2,
                        ));
                    }
                }
            }
        }

        let (vals, vcov) = delta_method_vcov(&est, |_th, sol| {
            items
                .iter()
                .map(|&(_, _, c1, l1, c2, l2)| control_autocov(sol, c1, l1, c2, l2))
                .collect()
        })?;
        let col_eqs: Vec<String> = items.iter().map(|(e, _, _, _, _, _)| e.clone()).collect();
        let col_names: Vec<String> = items.iter().map(|(_, n, _, _, _, _)| n.clone()).collect();
        let b_mat = row_vec_to_stata(&vals, col_names.clone(), col_eqs.clone());
        let v_mat = mat_to_stata(&vcov, col_names.clone(), col_eqs.clone(), col_names.clone(), col_eqs.clone());

        if !quiet {
            print_delta_table(
                "Estimated covariances of model variables",
                &col_eqs,
                &col_names,
                &vals,
                &vcov,
                level,
            );
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), b_mat.clone());
        self.r_matrices.insert("V".to_string(), v_mat.clone());
        if post {
            self.post_dsge_estat(&col_eqs, &col_names, &vals, &vcov, b_mat, v_mat, None);
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn post_dsge_estat(
        &mut self,
        col_eqs: &[String],
        col_names: &[String],
        vals: &[f64],
        vcov: &[Vec<f64>],
        b_mat: StataMatrix,
        v_mat: StataMatrix,
        extra_mat: Option<(&str, StataMatrix)>,
    ) {
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        if let Some((nm, mat)) = extra_mat {
            self.e_matrices.insert(nm.to_string(), mat);
        }
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for j in 0..vals.len() {
            let full = if col_eqs[j].is_empty() {
                col_names[j].clone()
            } else {
                format!("{}:{}", col_eqs[j], col_names[j])
            };
            let se = if vcov[j][j] > 1e-24 {
                vcov[j][j].sqrt()
            } else {
                0.0
            };
            b_map.insert(full.clone(), vals[j]);
            b_map.entry(col_names[j].clone()).or_insert(vals[j]);
            se_map.insert(full, se);
            se_map.entry(col_names[j].clone()).or_insert(se);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.last_regression = None;
    }

    // -----------------------------------------------------------------------
    // predict after dsge / dsgenl
    // -----------------------------------------------------------------------

    pub(super) fn exec_predict_dsge(&mut self, rest: &str) -> Result<(), String> {
        let est = self
            .last_dsge
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_raw) = split_comma(rest.trim());
        let (var_part, qual_part) = split_qualifiers(main)?;
        let mut want_states = false;
        let mut want_xb = false;
        let mut smethod = "onestep";
        let mut rmse_spec: Option<String> = None;
        let mut dynamic_expr: Option<String> = None;

        for tok in split_option_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "states" || low == "state" || low == "st" {
                want_states = true;
            } else if low == "xb" {
                want_xb = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["smethod", "smeth"]) {
                let m = inner.trim().to_ascii_lowercase();
                if m.starts_with("filt") {
                    smethod = "filter";
                } else if m.starts_with("one") {
                    smethod = "onestep";
                } else {
                    return Err(rc_err(198, format!("invalid smethod({inner})")));
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["rmse"]) {
                rmse_spec = Some(inner);
            } else if let Some(inner) = parse_paren_option(&tok, &["dynamic", "dyn"]) {
                dynamic_expr = Some(inner);
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed")));
            }
        }
        if smethod == "filter" && !want_states {
            return Err(rc_err(198, "smethod(filter) may only be specified with states"));
        }
        if !want_states && !want_xb && !self.options.quiet {
            println!("(option xb assumed; fitted values)");
        }
        let dyn_t: Option<f64> = if let Some(ref dexpr) = dynamic_expr {
            match evaluate(dexpr.trim(), &self.scalar_env())? {
                Cell::Number(v) if v.is_finite() => Some(v),
                _ => return Err(rc_err(198, format!("invalid dynamic({dexpr})"))),
            }
        } else {
            None
        };

        let expected = if want_states {
            est.model.n_state()
        } else {
            est.model.observed.len()
        };
        let target_names = expand_predict_names(&var_part, expected, if want_states { "state" } else { "observed" })?;
        let rmse_names = if let Some(ref rs) = rmse_spec {
            Some(expand_predict_names(rs, expected, "rmse")?)
        } else {
            None
        };

        // Run Kalman filter over all dataset rows ordered by `t_var`
        let (rows_order, y_rows, mask_q) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let t_col = ds.column_index(&est.t_var)?;
            let obs_cols: Vec<usize> = est
                .model
                .observed
                .iter()
                .map(|nm| ds.column_index(nm))
                .collect::<Result<Vec<_>, _>>()?;
            let mask_q = self.selected_mask(ds, &qual_part)?;
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .filter_map(|r| ds.rows[r][t_col].as_number().filter(|v| v.is_finite()).map(|v| (v, r)))
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let y_rows: Vec<Vec<Option<f64>>> = order
                .iter()
                .map(|&(_, r)| {
                    obs_cols
                        .iter()
                        .map(|&c| ds.rows[r][c].as_number().filter(|v| v.is_finite()))
                        .collect()
                })
                .collect();
            (order, y_rows, mask_q)
        };

        let dyn_idx = dyn_t.and_then(|dt| rows_order.iter().position(|&(tv, _)| tv >= dt - 1e-9));
        let kf = kalman_filter(&est.model, &est.sol, &y_rows, &est.means, dyn_idx, true)?;

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let nrows = ds.row_count();
        for (j, nm) in target_names.iter().enumerate() {
            let mut col = vec![Cell::Missing; nrows];
            for (pos, &(_, r)) in rows_order.iter().enumerate() {
                if !mask_q[r] {
                    continue;
                }
                let val = if want_states {
                    if smethod == "filter" {
                        kf.x_filt[pos][j]
                    } else {
                        kf.x_pred[pos][j]
                    }
                } else {
                    kf.y_pred[pos][j]
                };
                if val.is_finite() {
                    col[r] = Cell::Number(val);
                }
            }
            let lbl = if want_states {
                format!("xb states prediction, {}, {smethod}", est.model.states[j])
            } else {
                format!("xb prediction, {}, {smethod}", est.model.observed[j])
            };
            ds.add_variable(nm.clone(), VariableType::Double, col)?;
            if let Some(ci) = ds.variable_index(nm) {
                ds.variables[ci].label = lbl;
            }
        }
        if let Some(rnames) = rmse_names {
            for (j, nm) in rnames.iter().enumerate() {
                let mut col = vec![Cell::Missing; nrows];
                for (pos, &(_, r)) in rows_order.iter().enumerate() {
                    if !mask_q[r] {
                        continue;
                    }
                    let val = if want_states {
                        if smethod == "filter" {
                            kf.x_filt_rmse[pos][j]
                        } else {
                            kf.x_pred_rmse[pos][j]
                        }
                    } else {
                        kf.y_rmse[pos][j]
                    };
                    if val.is_finite() {
                        col[r] = Cell::Number(val);
                    }
                }
                ds.add_variable(nm.clone(), VariableType::Double, col)?;
            }
        }
        self.data_changed = true;
        Ok(())
    }
}

fn print_delta_table(
    title: &str,
    eqs: &[String],
    names: &[String],
    vals: &[f64],
    vcov: &[Vec<f64>],
    level: f64,
) {
    let lvl_int = if (level - level.round()).abs() < 1e-6 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level}")
    };
    let alpha = (1.0 - level / 100.0) / 2.0;
    let z_crit = -normal_inv_cdf(alpha);

    println!("{title}");
    println!();
    println!("{:>26}Delta-method", "");
    println!(
        "{:>13} | Coefficient   Std. err.       z    P>|z|     [{lvl_int}% conf. interval]",
        ""
    );
    println!("--------------+----------------------------------------------------------------");
    let mut prev_eq: Option<&str> = None;
    for j in 0..vals.len() {
        let eq = eqs[j].as_str();
        if !eq.is_empty() && prev_eq != Some(eq) {
            if prev_eq.is_some() {
                println!("--------------+----------------------------------------------------------------");
            }
            println!("{eq:<13} |");
        }
        prev_eq = Some(eq);
        let bj = vals[j];
        let vj = vcov[j][j];
        if vj > 1e-24 {
            let se = vj.sqrt();
            let z = bj / se;
            let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
            let lo = bj - z_crit * se;
            let hi = bj + z_crit * se;
            println!(
                "{:>13} | {} {} {}  {}    {}   {}",
                names[j],
                fmt_stata_coef(bj, 11),
                fmt_stata_se(se, 11),
                fmt_stata_z(z),
                fmt_stata_p(pv),
                fmt_stata_coef(lo, 11),
                fmt_stata_coef(hi, 11)
            );
        } else if bj == 0.0 {
            println!("{:>13} | {}  (omitted)", names[j], fmt_stata_coef(0.0, 11));
        } else {
            println!(
                "{:>13} | {}           .       .        .              .             .",
                names[j],
                fmt_stata_coef(bj, 11)
            );
        }
    }
    println!("-------------------------------------------------------------------------------");
}
