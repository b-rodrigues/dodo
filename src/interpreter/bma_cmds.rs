#![allow(clippy::needless_range_loop)]
//! Interpreter command handlers for Stata 19 Bayesian Model Averaging (`[BMA]`):
//! `bmaregress`, `bmacoefsample`, `bmagraph`, `bmapredict`, `bmastats`, and
//! `bayesstats summary` after `bmacoefsample`.

use super::*;
use crate::output::{print, println};
use crate::bma::{
    compute_ess_single, draw_coef_samples, fit_bma, fmt_commas_usize, fmt_stata_g,
    hpd_interval_sorted, quantile_sorted, render_bma_coefdensity_svg, render_bma_msize_svg,
    render_bma_pmp_svg, render_bma_varmap_svg, rng_normal, sample_mean, sample_var,
    student_t_logpdf, BmaFitOptions, BmaGPrior, BmaHeredity, BmaModelPrior, BmaPredictor,
    BmaResult,
};
use crate::rng::Mt64;
use std::collections::BTreeSet;
use std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Parsing helpers
// ---------------------------------------------------------------------------

fn split_top_comma(s: &str) -> (&str, &str) {
    let mut depth = 0usize;
    let mut in_quote = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_quote = !in_quote,
            '(' if !in_quote => depth += 1,
            ')' if !in_quote => depth = depth.saturating_sub(1),
            ',' if !in_quote && depth == 0 => return (&s[..i], s[i + 1..].trim()),
            _ => {}
        }
    }
    (s, "")
}

fn split_top_tokens(s: &str) -> Vec<String> {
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

fn opt_paren<'a>(tok: &'a str, names: &[&str]) -> Option<&'a str> {
    let lp = tok.find('(')?;
    let rp = tok.rfind(')')?;
    if rp < lp {
        return None;
    }
    let key = tok[..lp].trim().to_ascii_lowercase();
    if names.iter().any(|n| key == *n) {
        Some(tok[lp + 1..rp].trim())
    } else {
        None
    }
}

fn split_if_in_clause(s: &str) -> (&str, Option<&str>, Option<&str>) {
    // Handle leading `if ...` or `in ...` (e.g., `bmastats lps if sample == 5`).
    let s_trim = s.trim();
    if s_trim.len() >= 3
        && s_trim[..2].eq_ignore_ascii_case("if")
        && s_trim.as_bytes()[2].is_ascii_whitespace()
    {
        return ("", Some(s_trim[2..].trim()), None);
    }
    if s_trim.len() >= 3
        && s_trim[..2].eq_ignore_ascii_case("in")
        && s_trim.as_bytes()[2].is_ascii_whitespace()
    {
        return ("", None, Some(s_trim[2..].trim()));
    }
    // Find top-level ` if ` or ` in ` outside parens/quotes.
    let bytes = s.as_bytes();
    let mut depth = 0usize;
    let mut in_quote = false;
    let mut if_pos: Option<usize> = None;
    let mut in_pos: Option<usize> = None;
    let mut i = 0usize;
    while i < bytes.len() {
        let ch = bytes[i] as char;
        if ch == '"' {
            in_quote = !in_quote;
        } else if !in_quote {
            if ch == '(' {
                depth += 1;
            } else if ch == ')' {
                depth = depth.saturating_sub(1);
            } else if depth == 0 && ch.is_ascii_whitespace() {
                let rem = &s[i..];
                let trimmed = rem.trim_start();
                let ws_len = rem.len() - trimmed.len();
                if if_pos.is_none()
                    && trimmed.len() >= 3
                    && trimmed[..2].eq_ignore_ascii_case("if")
                    && trimmed.as_bytes()[2].is_ascii_whitespace()
                {
                    if_pos = Some(i + ws_len);
                } else if in_pos.is_none()
                    && trimmed.len() >= 3
                    && trimmed[..2].eq_ignore_ascii_case("in")
                    && trimmed.as_bytes()[2].is_ascii_whitespace()
                {
                    in_pos = Some(i + ws_len);
                }
            }
        }
        i += ch.len_utf8();
    }
    match (if_pos, in_pos) {
        (Some(pif), Some(pin)) if pif < pin => (
            s[..pif].trim(),
            Some(s[pif + 2..pin].trim()),
            Some(s[pin + 2..].trim()),
        ),
        (Some(pif), Some(pin)) => (
            s[..pin].trim(),
            Some(s[pif + 2..].trim()),
            Some(s[pin + 2..pif].trim()),
        ),
        (Some(pif), None) => (s[..pif].trim(), Some(s[pif + 2..].trim()), None),
        (None, Some(pin)) => (s[..pin].trim(), None, Some(s[pin + 2..].trim())),
        (None, None) => (s.trim(), None, None),
    }
}

fn value_label_for(interp: &Interpreter, var: &str, code: i64) -> String {
    if let Some(ds) = interp.dataset.as_ref() {
        if let Ok(col) = ds.column_index(var) {
            let lblname = &ds.variables[col].value_label;
            if !lblname.is_empty() {
                if let Some(set) = ds.value_labels.iter().find(|s| s.name() == lblname) {
                    if let Some(e) = set.entries().iter().find(|e| e.value() as i64 == code) {
                        return e.label().to_string();
                    }
                }
            }
        }
    }
    code.to_string()
}

fn resolve_var_range(interp: &Interpreter, tok: &str) -> Vec<String> {
    if let Some((a, b)) = tok.split_once('-') {
        let a = a.trim();
        let b = b.trim();
        if !a.is_empty() && !b.is_empty() && !a.contains('.') && !b.contains('.') && !a.contains('#') {
            if let Some(ds) = interp.dataset.as_ref() {
                if let (Ok(ia), Ok(ib)) = (ds.column_index(a), ds.column_index(b)) {
                    let (lo, hi) = if ia <= ib { (ia, ib) } else { (ib, ia) };
                    return (lo..=hi).map(|idx| ds.variables[idx].name.clone()).collect();
                }
            }
        }
    }
    vec![tok.to_string()]
}

fn strip_factor_prefix(tok: &str) -> (bool, String) {
    if let Some(rest) = tok.strip_prefix("i.").or_else(|| tok.strip_prefix("I.")) {
        (true, rest.to_string())
    } else if let Some(rest) = tok.strip_prefix("c.").or_else(|| tok.strip_prefix("C.")) {
        (false, rest.to_string())
    } else {
        (false, tok.to_string())
    }
}

fn get_row_mask(
    interp: &Interpreter,
    if_expr: Option<&str>,
    in_expr: Option<&str>,
) -> Result<Vec<usize>, String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no dataset loaded"))?;
    let n = ds.row_count();
    let mut mask = vec![true; n];
    if let Some(in_s) = in_expr {
        let (lo, hi) = parse_in_range(in_s, n)?;
        for (i, m) in mask.iter_mut().enumerate() {
            *m = i + 1 >= lo && i < hi;
        }
    }
    if let Some(cond) = if_expr {
        if !cond.trim().is_empty() {
            let ds_ref = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no dataset loaded"))?;
            for (i, m) in mask.iter_mut().enumerate() {
                if !*m {
                    continue;
                }
                let mut env = interp.scalar_env();
                env.dataset = Some(ds_ref);
                env.row = Some(i);
                let ok = evaluate(cond, &env)?.truthy();
                *m = ok;
            }
        }
    }
    Ok(mask
        .into_iter()
        .enumerate()
        .filter_map(|(i, ok)| if ok { Some(i) } else { None })
        .collect())
}

fn parse_in_range(in_s: &str, n: usize) -> Result<(usize, usize), String> {
    let s = in_s.trim();
    if let Some((a, b)) = s.split_once('/') {
        let lo = if a.trim().eq_ignore_ascii_case("f") {
            1
        } else {
            a.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid in range"))?
        };
        let hi = if b.trim().eq_ignore_ascii_case("l") {
            n
        } else {
            b.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid in range"))?
        };
        Ok((lo, hi))
    } else {
        let idx = s.parse::<usize>().map_err(|_| rc_err(198, "invalid in range"))?;
        Ok((idx, idx))
    }
}

fn eval_bma_design_on_rows(
    interp: &Interpreter,
    predictors: &[BmaPredictor],
    rows: &[usize],
) -> Result<(Vec<Vec<f64>>, Vec<bool>), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no dataset loaded"))?;
    let p = predictors.len();
    let nr = rows.len();
    let mut x_cols = vec![vec![0.0; nr]; p];
    let mut ok_row = vec![true; nr];
    for (k, pred) in predictors.iter().enumerate() {
        let c1 = ds.column_index(&pred.raw_var).map_err(|_| rc_err(111, format!("variable {} not found", pred.raw_var)))?;
        let c2 = if let Some(ref rv2) = pred.raw_var2 {
            Some(ds.column_index(rv2).map_err(|_| rc_err(111, format!("variable {rv2} not found")))?)
        } else {
            None
        };
        for (ri, &row) in rows.iter().enumerate() {
            let v1 = match ds.rows[row][c1] {
                Cell::Number(v) if v.is_finite() => v,
                _ => {
                    ok_row[ri] = false;
                    continue;
                }
            };
            let x1 = match pred.factor_level {
                Some(lv) => if v1.round() as i64 == lv { 1.0 } else { 0.0 },
                None => v1,
            };
            if let Some(col2) = c2 {
                let v2 = match ds.rows[row][col2] {
                    Cell::Number(v) if v.is_finite() => v,
                    _ => {
                        ok_row[ri] = false;
                        continue;
                    }
                };
                let x2 = match pred.factor_level2 {
                    Some(lv2) => if v2.round() as i64 == lv2 { 1.0 } else { 0.0 },
                    None => v2,
                };
                x_cols[k][ri] = x1 * x2;
            } else {
                x_cols[k][ri] = x1;
            }
        }
    }
    Ok((x_cols, ok_row))
}

type ExpandedBmaTerms = (Vec<BmaPredictor>, Vec<Vec<f64>>, Vec<f64>, Vec<usize>, bool);

fn expand_bma_terms(
    interp: &Interpreter,
    raw_tokens: &[String],
    base_rows: &[usize],
    depvar: &str,
) -> Result<ExpandedBmaTerms, String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(3, "no dataset loaded"))?;
    let dep_col = ds.column_index(depvar).map_err(|_| rc_err(111, format!("variable {depvar} not found")))?;

    // Collect all referenced base variable names to perform listwise deletion.
    let mut expanded_toks = Vec::new();
    for t in raw_tokens {
        for r in resolve_var_range(interp, t) {
            expanded_toks.push(r);
        }
    }
    let mut req_vars: BTreeSet<String> = BTreeSet::new();
    for tok in &expanded_toks {
        if let Some((a, b)) = tok.split_once("##") {
            req_vars.insert(strip_factor_prefix(a).1);
            req_vars.insert(strip_factor_prefix(b).1);
        } else if let Some((a, b)) = tok.split_once('#') {
            req_vars.insert(strip_factor_prefix(a).1);
            req_vars.insert(strip_factor_prefix(b).1);
        } else {
            req_vars.insert(strip_factor_prefix(tok).1);
        }
    }
    let mut req_cols = vec![dep_col];
    for v in &req_vars {
        req_cols.push(ds.column_index(v).map_err(|_| rc_err(111, format!("variable {v} not found")))?);
    }
    let rows: Vec<usize> = base_rows
        .iter()
        .copied()
        .filter(|&r| {
            req_cols.iter().all(|&c| matches!(ds.rows[r][c], Cell::Number(v) if v.is_finite()))
        })
        .collect();
    let n = rows.len();
    let y: Vec<f64> = rows
        .iter()
        .map(|&r| match ds.rows[r][dep_col] {
            Cell::Number(v) => v,
            _ => f64::NAN,
        })
        .collect();

    let mut predictors: Vec<BmaPredictor> = Vec::new();
    let mut x_cols: Vec<Vec<f64>> = Vec::new();
    let mut has_interactions = false;
    let mut group_counter = 0usize;

    let push_factor = |vname: &str,
                           predictors: &mut Vec<BmaPredictor>,
                           x_cols: &mut Vec<Vec<f64>>,
                           group_counter: &mut usize|
     -> Result<Vec<(i64, String, usize)>, String> {
        let col = ds.column_index(vname)?;
        let mut lvs: Vec<i64> = Vec::new();
        for &r in &rows {
            if let Cell::Number(v) = ds.rows[r][col] {
                let iv = v.round() as i64;
                if !lvs.contains(&iv) {
                    lvs.push(iv);
                }
            }
        }
        lvs.sort();
        let mut added = Vec::new();
        for &lv in lvs.iter().skip(1) {
            let lbl = value_label_for(interp, vname, lv);
            let idx = predictors.len();
            *group_counter += 1;
            let vec_col: Vec<f64> = rows
                .iter()
                .map(|&r| match ds.rows[r][col] {
                    Cell::Number(v) if v.round() as i64 == lv => 1.0,
                    _ => 0.0,
                })
                .collect();
            predictors.push(BmaPredictor {
                name: lbl.clone(),
                raw_var: vname.to_string(),
                factor_level: Some(lv),
                raw_var2: None,
                factor_level2: None,
                group_id: *group_counter,
                always: false,
                parents: Vec::new(),
            });
            x_cols.push(vec_col);
            added.push((lv, lbl, idx));
        }
        Ok(added)
    };

    for tok in &expanded_toks {
        if let Some((left, right)) = tok.split_once("##") {
            has_interactions = true;
            let (is_fa, va) = strip_factor_prefix(left);
            let (is_fb, vb) = strip_factor_prefix(right);
            let a_items = if is_fa {
                push_factor(&va, &mut predictors, &mut x_cols, &mut group_counter)?
            } else {
                let col = ds.column_index(&va)?;
                let idx = predictors.len();
                group_counter += 1;
                let vc: Vec<f64> = rows
                    .iter()
                    .map(|&r| match ds.rows[r][col] {
                        Cell::Number(v) => v,
                        _ => 0.0,
                    })
                    .collect();
                predictors.push(BmaPredictor {
                    name: va.clone(),
                    raw_var: va.clone(),
                    factor_level: None,
                    raw_var2: None,
                    factor_level2: None,
                    group_id: group_counter,
                    always: false,
                    parents: Vec::new(),
                });
                x_cols.push(vc);
                vec![(0, va.clone(), idx)]
            };
            let b_items = if is_fb {
                push_factor(&vb, &mut predictors, &mut x_cols, &mut group_counter)?
            } else {
                let col = ds.column_index(&vb)?;
                let idx = predictors.len();
                group_counter += 1;
                let vc: Vec<f64> = rows
                    .iter()
                    .map(|&r| match ds.rows[r][col] {
                        Cell::Number(v) => v,
                        _ => 0.0,
                    })
                    .collect();
                predictors.push(BmaPredictor {
                    name: vb.clone(),
                    raw_var: vb.clone(),
                    factor_level: None,
                    raw_var2: None,
                    factor_level2: None,
                    group_id: group_counter,
                    always: false,
                    parents: Vec::new(),
                });
                x_cols.push(vc);
                vec![(0, vb.clone(), idx)]
            };
            for &(lva, ref lbla, ia) in &a_items {
                for &(lvb, ref lblb, ib) in &b_items {
                    let vc: Vec<f64> = (0..n).map(|ri| x_cols[ia][ri] * x_cols[ib][ri]).collect();
                    let s: f64 = vc.iter().sum();
                    if s == 0.0 || s == n as f64 {
                        continue; // empty / constant interaction cell
                    }
                    group_counter += 1;
                    predictors.push(BmaPredictor {
                        name: format!("{lbla}#{lblb}"),
                        raw_var: va.clone(),
                        factor_level: if is_fa { Some(lva) } else { None },
                        raw_var2: Some(vb.clone()),
                        factor_level2: if is_fb { Some(lvb) } else { None },
                        group_id: group_counter,
                        always: false,
                        parents: vec![ia, ib],
                    });
                    x_cols.push(vc);
                }
            }
        } else {
            let (is_f, vname) = strip_factor_prefix(tok);
            if is_f {
                push_factor(&vname, &mut predictors, &mut x_cols, &mut group_counter)?;
            } else {
                let col = ds.column_index(&vname)?;
                group_counter += 1;
                let vc: Vec<f64> = rows
                    .iter()
                    .map(|&r| match ds.rows[r][col] {
                        Cell::Number(v) => v,
                        _ => 0.0,
                    })
                    .collect();
                predictors.push(BmaPredictor {
                    name: vname.clone(),
                    raw_var: vname,
                    factor_level: None,
                    raw_var2: None,
                    factor_level2: None,
                    group_id: group_counter,
                    always: false,
                    parents: Vec::new(),
                });
                x_cols.push(vc);
            }
        }
    }
    Ok((predictors, x_cols, y, rows, has_interactions))
}

fn ensure_dta_ext(name: &str) -> String {
    let trimmed = name.trim().trim_matches('"');
    if trimmed.to_ascii_lowercase().ends_with(".dta") {
        trimmed.to_string()
    } else {
        format!("{trimmed}.dta")
    }
}

fn parse_saving_opt(inner: &str) -> String {
    let (file_part, _) = split_top_comma(inner);
    ensure_dta_ext(file_part)
}

fn save_bma_models_dta(cwd: &Path, filename: &str, res: &BmaResult) -> Result<(), String> {
    let p = res.predictors.len();
    let m = res.models.len();
    let mut vars = vec![
        VariableMeta {
            name: "model".to_string(),
            storage_type: VariableType::Long,
            format: "%9.0g".to_string(),
            label: "Model index".to_string(),
            value_label: String::new(),
        },
        VariableMeta {
            name: "msize".to_string(),
            storage_type: VariableType::Int,
            format: "%9.0g".to_string(),
            label: "Model size".to_string(),
            value_label: String::new(),
        },
        VariableMeta {
            name: "pmp".to_string(),
            storage_type: VariableType::Double,
            format: "%9.0g".to_string(),
            label: "Analytical PMP".to_string(),
            value_label: String::new(),
        },
    ];
    for pred in &res.predictors {
        let mut nm: String = pred
            .name
            .chars()
            .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
            .collect();
        if nm.chars().next().is_none_or(|c| c.is_ascii_digit()) {
            nm = format!("v_{nm}");
        }
        vars.push(VariableMeta {
            name: nm,
            storage_type: VariableType::Byte,
            format: "%9.0g".to_string(),
            label: pred.name.clone(),
            value_label: String::new(),
        });
    }
    let mut rows = Vec::with_capacity(m);
    for (i, mod_item) in res.models.iter().enumerate() {
        let mut r = Vec::with_capacity(3 + p);
        r.push(Cell::Number((i + 1) as f64));
        r.push(Cell::Number(mod_item.size as f64));
        r.push(Cell::Number(mod_item.pmp_a));
        for k in 0..p {
            r.push(Cell::Number(if ((mod_item.mask >> k) & 1) == 1 { 1.0 } else { 0.0 }));
        }
        rows.push(r);
    }
    let ds = Dataset {
        release: Release::V118,
        byte_order: ByteOrder::LittleEndian,
        dataset_label: "BMA visited models".to_string(),
        timestamp: None,
        variables: vars,
        rows,
        value_labels: Vec::new(),
        characteristics: Vec::new(),
        sort_order: Vec::new(),
        sort_preserve_tags: Vec::new(),
    };
    let path = if Path::new(filename).is_absolute() {
        PathBuf::from(filename)
    } else {
        cwd.join(filename)
    };
    ds.to_dta(&path)?;
    Ok(())
}

fn save_bma_coef_dta(cwd: &Path, filename: &str, res: &BmaResult) -> Result<(), String> {
    let cs = res.coef_samples.as_ref().ok_or_else(|| rc_err(301, "no coefficient sample"))?;
    let p = res.predictors.len();
    let mut vars = Vec::with_capacity(p + 3);
    for pred in &res.predictors {
        let mut nm: String = pred
            .name
            .chars()
            .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
            .collect();
        if nm.chars().next().is_none_or(|c| c.is_ascii_digit()) {
            nm = format!("v_{nm}");
        }
        vars.push(VariableMeta {
            name: nm,
            storage_type: VariableType::Double,
            format: "%9.0g".to_string(),
            label: pred.name.clone(),
            value_label: String::new(),
        });
    }
    for nm in ["_cons", "sigma2", "g"] {
        vars.push(VariableMeta {
            name: nm.to_string(),
            storage_type: VariableType::Double,
            format: "%9.0g".to_string(),
            label: nm.to_string(),
            value_label: String::new(),
        });
    }
    let rows: Vec<Vec<Cell>> = cs
        .draws
        .iter()
        .map(|d| d.iter().map(|&v| Cell::Number(v)).collect())
        .collect();
    let ds = Dataset {
        release: Release::V118,
        byte_order: ByteOrder::LittleEndian,
        dataset_label: "BMA posterior coefficient samples".to_string(),
        timestamp: None,
        variables: vars,
        rows,
        value_labels: Vec::new(),
        characteristics: Vec::new(),
        sort_order: Vec::new(),
        sort_preserve_tags: Vec::new(),
    };
    let path = if Path::new(filename).is_absolute() {
        PathBuf::from(filename)
    } else {
        cwd.join(filename)
    };
    ds.to_dta(&path)?;
    Ok(())
}

fn print_bma_output(
    res: &BmaResult,
    noheader: bool,
    notable: bool,
    inputorder: bool,
    pipcutoff: f64,
    quiet: bool,
) {
    if quiet {
        return;
    }
    let p = res.predictors.len();
    let n_groups = res.predictors.iter().map(|x| x.group_id).collect::<BTreeSet<_>>().len();
    let n_always = res.predictors.iter().filter(|x| x.always).count();
    let msize_disp = format!("{:.3}", res.msize_mean_a);
    let shrink = res.g_val / (1.0 + res.g_val);
    let samp_lbl = if res.is_sampling {
        "MC3 sampling"
    } else {
        "Model enumeration"
    };

    if !noheader {
        println!(
            "{:<42} {:>17} = {:>9}",
            "Bayesian model averaging",
            "No. of obs",
            fmt_commas_usize(res.n_obs)
        );
        println!(
            "{:<42} {:>17} = {:>9}",
            "Linear regression", "No. of predictors", p
        );
        println!("{:<42} {:>17} = {:>9}", samp_lbl, "Groups", n_groups);
        println!("{:<42} {:>17} = {:>9}", "", "Always", n_always);
        if res.has_interactions {
            println!("Heredity: {}", res.heredity.label());
        }
        println!();
        println!(
            "{:<42} {:>17} = {:>9}",
            "",
            "No. of models",
            fmt_commas_usize(res.models.len())
        );
        println!(
            "{:<42} {:>17} = {:>9}",
            "", "For CPMP >= .9", res.k_models_cpmp
        );
        if res.is_sampling {
            println!(
                "{:<42} {:>17} = {:>9}",
                "",
                "Burn-in",
                fmt_commas_usize(res.burnin)
            );
            println!(
                "{:<42} {:>17} = {:>9}",
                "",
                "MCMC sample size",
                fmt_commas_usize(res.mcmcsize)
            );
            println!(
                "{:<42} {:>17} = {:>9.4}",
                "", "Acceptance rate", res.accept_rate
            );
        }
        println!();
        println!(
            "{:<42} {:>17} = {:>9}",
            format!("Models: {}", res.m_prior.label()),
            "Mean model size",
            msize_disp
        );
        println!("{:<42}", "Cons.: Noninformative");
        println!("{:<42}", "Coef.: Zellner's g");
        let sigma2_disp = if res.sigma2_mean.abs() >= 1e5 {
            fmt_stata_g(res.sigma2_mean, 4)
        } else {
            let s = format!("{:.3}", res.sigma2_mean);
            if let Some(r) = s.strip_prefix("0.") {
                format!(".{r}")
            } else {
                s
            }
        };
        println!(
            "{:<42} {:>17} = {:>9}",
            format!("g: {}", res.g_prior.label(res.g_val)),
            "Mean sigma2",
            sigma2_disp
        );
        println!("Shrinkage, g/(1+g) = {:.4}", shrink);
        println!("sigma2: Noninformative");
        if res.is_sampling {
            println!("Sampling correlation = {:.4}", res.samp_corr);
        }
        println!();
    }

    if !notable {
        println!("{}", "-".repeat(72));
        println!(
            "{:>16}   {:>12} {:>12} {:>8} {:>10}",
            res.depvar, "Mean", "Std. dev.", "Group", "PIP"
        );
        println!("{}", "-".repeat(72));
        let mut idxs: Vec<usize> = (0..p).collect();
        if !inputorder {
            idxs.sort_by(|&a, &b| res.pips[b].total_cmp(&res.pips[a]).then_with(|| a.cmp(&b)));
        }
        let mut omitted = 0usize;
        for &k in &idxs {
            if !inputorder && res.pips[k] < pipcutoff {
                omitted += 1;
                continue;
            }
            let pred = &res.predictors[k];
            println!(
                "{:>16}   {:>12} {:>12} {:>8} {:>10}",
                pred.name,
                fmt_stata_g(res.b_mean[k], 7),
                fmt_stata_g(res.b_sd[k], 7),
                pred.group_id,
                fmt_stata_g(res.pips[k], if res.pips[k].abs() < 0.1 { 6 } else { 5 })
            );
        }
        println!(
            "{:>16}   {:>12} {:>12} {:>8} {:>10}",
            "_cons",
            fmt_stata_g(res.b_mean[p], 6),
            fmt_stata_g(res.b_sd[p], 7),
            0,
            "1"
        );
        println!("{}", "-".repeat(72));
        println!(
            "Note: Coefficient posterior means and std. dev. estimated from {} models.",
            fmt_commas_usize(res.models.len())
        );
        if res.m_prior.is_default() && res.g_prior.is_default() {
            println!("Note: Default priors are used for models and parameter g.");
        }
        if omitted > 0 {
            println!(
                "Note: {omitted} predictors with PIP less than {} not shown.",
                fmt_stata_g(pipcutoff, 4)
            );
        }
    }
}

fn store_bma_e_results(interp: &mut Interpreter, res: &BmaResult) {
    let p = res.predictors.len();
    let n_groups = res.predictors.iter().map(|x| x.group_id).collect::<BTreeSet<_>>().len();
    let n_always = res.predictors.iter().filter(|x| x.always).count();
    interp.e_results.clear();
    interp.e_matrices.clear();
    interp.e_results.insert("cmd".to_string(), Cell::String("bmaregress".to_string()));
    interp.e_results.insert("cmdline".to_string(), Cell::String(res.cmdline.clone()));
    interp.e_results.insert("depvar".to_string(), Cell::String(res.depvar.clone()));
    interp.e_results.insert("N".to_string(), Cell::Number(res.n_obs as f64));
    interp.e_results.insert("p".to_string(), Cell::Number(p as f64));
    interp.e_results.insert("p_groups".to_string(), Cell::Number(n_groups as f64));
    interp.e_results.insert("p_always".to_string(), Cell::Number(n_always as f64));
    interp.e_results.insert("k_models".to_string(), Cell::Number(res.models.len() as f64));
    interp.e_results.insert("k_models_cpmp".to_string(), Cell::Number(res.k_models_cpmp as f64));
    interp.e_results.insert("k_models_all".to_string(), Cell::Number(res.k_models_all));
    interp.e_results.insert("msize_mean".to_string(), Cell::Number(res.msize_mean_a));
    interp.e_results.insert("msize_mean_a".to_string(), Cell::Number(res.msize_mean_a));
    if let Some(mf) = res.msize_mean_f {
        interp.e_results.insert("msize_mean_f".to_string(), Cell::Number(mf));
    }
    interp.e_results.insert("msize_mean_prior".to_string(), Cell::Number(res.msize_mean_prior));
    interp.e_results.insert("g".to_string(), Cell::Number(res.g_val));
    interp.e_results.insert("sigma2".to_string(), Cell::Number(res.sigma2_mean));
    interp.e_results.insert("shrinkage".to_string(), Cell::Number(res.g_val / (1.0 + res.g_val)));
    if res.is_sampling {
        interp.e_results.insert("mcmcsize".to_string(), Cell::Number(res.mcmcsize as f64));
        interp.e_results.insert("burnin".to_string(), Cell::Number(res.burnin as f64));
        interp.e_results.insert("thinning".to_string(), Cell::Number(res.thinning as f64));
        interp.e_results.insert("arate".to_string(), Cell::Number(res.accept_rate));
        interp.e_results.insert("sampcorr".to_string(), Cell::Number(res.samp_corr));
    }
    if let Some(ref mf) = res.model_filename {
        interp.e_results.insert("modelfilename".to_string(), Cell::String(mf.clone()));
    }
    let mut colnames: Vec<String> = res.predictors.iter().map(|x| x.name.clone()).collect();
    colnames.push("_cons".to_string());
    let mut b_mat = StataMatrix::new(1, p + 1, res.b_mean.clone());
    b_mat.set_col_names(&colnames);
    let mut pip_mat = StataMatrix::new(1, p + 1, res.pips.clone());
    pip_mat.set_col_names(&colnames);
    let mut grp: Vec<f64> = res.predictors.iter().map(|x| x.group_id as f64).collect();
    grp.push(0.0);
    let mut grp_mat = StataMatrix::new(1, p + 1, grp);
    grp_mat.set_col_names(&colnames);
    let mut v_flat = Vec::with_capacity((p + 1) * (p + 1));
    for row in &res.v_bma {
        v_flat.extend_from_slice(row);
    }
    let mut v_mat = StataMatrix::new(p + 1, p + 1, v_flat);
    v_mat.set_row_names(&colnames);
    v_mat.set_col_names(&colnames);
    interp.e_matrices.insert("b_bma".to_string(), b_mat);
    interp.e_matrices.insert("V_bma".to_string(), v_mat);
    interp.e_matrices.insert("pip".to_string(), pip_mat);
    interp.e_matrices.insert("group".to_string(), grp_mat);
}

// ---------------------------------------------------------------------------
// Command implementations on Interpreter
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_bmaregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, opts_raw) = split_top_comma(rest.trim());
        let opt_toks = split_top_tokens(opts_raw);

        let mut noheader = false;
        let mut notable = false;
        let mut inputorder = false;
        let mut pipcutoff = 0.01_f64;
        let mut saving_file: Option<String> = None;
        let mut force_sampling = false;
        let mut force_enumeration = false;
        let mut mcmcsize = 10_000usize;
        let mut burnin = 2_500usize;
        let mut thinning = 1usize;
        let mut rseed: Option<u64> = None;
        let mut m_prior = BmaModelPrior::BetaBinomial { a: 1.0, b: 1.0 };
        let mut g_prior = BmaGPrior::Benchmark;
        let mut heredity = BmaHeredity::Strong;

        for tok in &opt_toks {
            let low = tok.to_ascii_lowercase();
            if low == "noheader" {
                noheader = true;
            } else if low == "notable" {
                notable = true;
            } else if low == "inputorder" {
                inputorder = true;
            } else if low == "sampling" {
                force_sampling = true;
            } else if low == "enumeration" {
                force_enumeration = true;
            } else if let Some(inner) = opt_paren(tok, &["pipcutoff"]) {
                pipcutoff = inner.parse::<f64>().unwrap_or(0.01);
            } else if let Some(inner) = opt_paren(tok, &["saving"]) {
                saving_file = Some(parse_saving_opt(inner));
            } else if let Some(inner) = opt_paren(tok, &["mcmcsize"]) {
                mcmcsize = inner.parse::<usize>().unwrap_or(10_000);
            } else if let Some(inner) = opt_paren(tok, &["burnin"]) {
                burnin = inner.parse::<usize>().unwrap_or(2_500);
            } else if let Some(inner) = opt_paren(tok, &["thinning"]) {
                thinning = inner.parse::<usize>().unwrap_or(1).max(1);
            } else if let Some(inner) = opt_paren(tok, &["rseed"]) {
                rseed = inner.parse::<u64>().ok();
            } else if let Some(inner) = opt_paren(tok, &["heredity"]) {
                heredity = match inner.to_ascii_lowercase().as_str() {
                    "weak" => BmaHeredity::Weak,
                    "none" => BmaHeredity::None,
                    _ => BmaHeredity::Strong,
                };
            } else if let Some(inner) = opt_paren(tok, &["mprior"]) {
                let parts: Vec<&str> = inner.split_whitespace().collect();
                if let Some(kind) = parts.first() {
                    match kind.to_ascii_lowercase().as_str() {
                        "uniform" => m_prior = BmaModelPrior::Uniform,
                        "betabinomial" | "bb" => {
                            let a = parts.get(1).and_then(|s| s.parse::<f64>().ok()).unwrap_or(1.0);
                            let b = parts.get(2).and_then(|s| s.parse::<f64>().ok()).unwrap_or(1.0);
                            m_prior = BmaModelPrior::BetaBinomial { a, b };
                        }
                        "binomial" => {
                            let q = parts.get(1).and_then(|s| s.parse::<f64>().ok()).unwrap_or(0.5);
                            m_prior = BmaModelPrior::Binomial { probs: vec![q] };
                        }
                        _ => {}
                    }
                }
            } else if let Some(inner) = opt_paren(tok, &["gprior"]) {
                let parts: Vec<&str> = inner.split_whitespace().collect();
                if let Some(kind) = parts.first() {
                    match kind.to_ascii_lowercase().as_str() {
                        "bench" | "benchmark" => g_prior = BmaGPrior::Benchmark,
                        "uip" => g_prior = BmaGPrior::Uip,
                        "ric" => g_prior = BmaGPrior::Ric,
                        "sqrtn" => g_prior = BmaGPrior::SqrtN,
                        "ebl" => g_prior = BmaGPrior::Ebl,
                        "fixed" => {
                            if let Some(g) = parts.get(1).and_then(|s| s.parse::<f64>().ok()) {
                                g_prior = BmaGPrior::Fixed(g);
                            }
                        }
                        _ => {}
                    }
                }
            }
        }

        // Replay mode
        if main_raw.trim().is_empty() {
            let mut res = self
                .last_bma
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if let Some(ref sf) = saving_file {
                save_bma_models_dta(&self.cwd, sf, &res)?;
                res.model_filename = Some(sf.clone());
                self.e_results.insert("modelfilename".to_string(), Cell::String(sf.clone()));
                if !quiet {
                    println!("note: file {sf} saved.");
                }
                self.last_bma = Some(res.clone());
            }
            let cut = if opt_toks.iter().any(|t| t.to_ascii_lowercase().starts_with("pipcutoff(")) {
                pipcutoff
            } else {
                res.pipcutoff
            };
            print_bma_output(&res, noheader, notable, inputorder, cut, quiet);
            return Ok(());
        }

        let (varlist_raw, if_expr, in_expr) = split_if_in_clause(main_raw);
        let vtoks = split_top_tokens(varlist_raw);
        if vtoks.len() < 2 {
            return Err(rc_err(102, "too few variables specified"));
        }
        let depvar = vtoks[0].clone();
        let indep_toks = vtoks[1..].to_vec();
        let base_rows = get_row_mask(self, if_expr, in_expr)?;
        let (predictors, x_cols, y, _rows, has_interactions) =
            expand_bma_terms(self, &indep_toks, &base_rows, &depvar)?;

        if let Some(s) = rseed {
            self.rng_state.borrow_mut().reseed(s);
        }
        let seed = rseed.unwrap_or_else(|| self.rng_state.borrow_mut().next_u64());
        let fit_opts = BmaFitOptions {
            m_prior,
            g_prior,
            heredity,
            has_interactions,
            force_sampling,
            force_enumeration,
            mcmcsize,
            burnin,
            thinning,
            seed,
            pipcutoff,
        };
        let mut res = fit_bma(
            &depvar,
            predictors,
            &x_cols,
            &y,
            &fit_opts,
            &format!("bmaregress {}", rest.trim()),
        )?;
        if let Some(ref sf) = saving_file {
            save_bma_models_dta(&self.cwd, sf, &res)?;
            res.model_filename = Some(sf.clone());
            if !quiet {
                println!("note: file {sf} saved.");
            }
        }
        print_bma_output(&res, noheader, notable, inputorder, pipcutoff, quiet);
        store_bma_e_results(self, &res);
        self.last_bma = Some(res);
        Ok(())
    }

    pub(super) fn exec_bmacoefsample(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_raw) = split_top_comma(rest.trim());
        let mut mcmcsize = 10_000usize;
        let mut rseed: Option<u64> = None;
        let mut saving_file: Option<String> = None;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["mcmcsize"]) {
                mcmcsize = inner.parse::<usize>().unwrap_or(10_000);
            } else if let Some(inner) = opt_paren(&tok, &["rseed"]) {
                rseed = inner.parse::<u64>().ok();
            } else if let Some(inner) = opt_paren(&tok, &["saving"]) {
                saving_file = Some(parse_saving_opt(inner));
            }
        }
        let mut res = self
            .last_bma
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let seed = rseed.unwrap_or_else(|| self.rng_state.borrow_mut().next_u64());
        let mut cs = draw_coef_samples(&res, mcmcsize, seed);
        if !quiet {
            println!("Simulation ({mcmcsize}) ... done");
        }
        res.coef_samples = Some(cs.clone());
        if let Some(ref sf) = saving_file {
            save_bma_coef_dta(&self.cwd, sf, &res)?;
            cs.filename = Some(sf.clone());
            res.coef_samples = Some(cs);
            self.e_results.insert("filename".to_string(), Cell::String(sf.clone()));
            if !quiet {
                println!("file {sf} saved.");
            }
        }
        self.e_results.insert("cmd2".to_string(), Cell::String("bmacoefsample".to_string()));
        self.e_results.insert("mcmcsize2".to_string(), Cell::Number(mcmcsize as f64));
        self.last_bma = Some(res);
        Ok(())
    }

    pub(super) fn exec_bma_bayesstats(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_raw, after_raw) = split_word(trimmed);
        let sub = sub_raw.trim_end_matches(',').to_ascii_lowercase();
        let after_adj = if sub_raw.ends_with(',') {
            format!(", {after_raw}")
        } else {
            after_raw.to_string()
        };
        if sub != "summary" {
            return Err(rc_err(198, format!("unknown bayesstats subcommand '{sub_raw}'")));
        }
        let res = self
            .last_bma
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let cs = res
            .coef_samples
            .as_ref()
            .ok_or_else(|| rc_err(301, "run bmacoefsample first"))?;
        let (spec_raw, opts_raw) = split_top_comma(&after_adj);
        let mut hpd = false;
        let mut clevel = 95.0_f64;
        for tok in split_top_tokens(opts_raw) {
            if tok.eq_ignore_ascii_case("hpd") {
                hpd = true;
            } else if let Some(inner) = opt_paren(&tok, &["clevel"]) {
                clevel = inner.parse::<f64>().unwrap_or(95.0);
            }
        }
        let p = res.predictors.len();
        let mut all_names: Vec<String> = res.predictors.iter().map(|x| x.name.clone()).collect();
        all_names.push("_cons".to_string());
        all_names.push("sigma2".to_string());
        all_names.push("g".to_string());

        let spec_toks = split_top_tokens(spec_raw);
        let sel_idxs: Vec<usize> = if spec_toks.is_empty() {
            (0..all_names.len()).collect()
        } else {
            let mut v = Vec::new();
            for st in spec_toks {
                let clean = st.trim_start_matches('{').trim_end_matches('}');
                if let Some(i) = all_names.iter().position(|n| n == clean) {
                    v.push(i);
                }
            }
            if v.is_empty() {
                (0..all_names.len()).collect()
            } else {
                v
            }
        };

        let n_mcmc = cs.mcmcsize;
        let mut rows_mat = Vec::with_capacity(sel_idxs.len() * 6);
        let mut out_names = Vec::new();
        if !quiet {
            println!(
                "{:<40} MCMC sample size = {}",
                "Posterior summary statistics",
                fmt_commas_usize(n_mcmc)
            );
            println!();
            println!("{}", "-".repeat(78));
            let ci_type = if hpd { "HPD" } else { "Equal-tailed" };
            println!("{:>14} | {:>42} {}", "", "", ci_type);
            println!(
                "{:>14} | {:>10} {:>10} {:>9} {:>10} [{:.0}% cred. interval]",
                "", "Mean", "Std. dev.", "MCSE", "Median", clevel
            );
            println!("{}", "-".repeat(78));
        }
        let alpha = 1.0 - clevel / 100.0;
        for &idx in &sel_idxs {
            let col: Vec<f64> = cs.draws.iter().map(|r| r[idx]).collect();
            let mean = sample_mean(&col);
            let sd = sample_var(&col, mean).max(0.0).sqrt();
            let ess = compute_ess_single(&col, 500, 0.01);
            let mcse = sd / ess.sqrt();
            let mut sorted = col;
            sorted.sort_by(|a, b| a.total_cmp(b));
            let median = quantile_sorted(&sorted, 0.5);
            let (lo, hi) = if hpd {
                hpd_interval_sorted(&sorted, clevel)
            } else {
                (
                    quantile_sorted(&sorted, 0.5 * alpha),
                    quantile_sorted(&sorted, 1.0 - 0.5 * alpha),
                )
            };
            rows_mat.extend_from_slice(&[mean, sd, mcse, median, lo, hi]);
            out_names.push(all_names[idx].clone());
            if !quiet {
                println!(
                    "{:>14} | {:>10} {:>10} {:>9} {:>10} {:>10} {:>10}",
                    all_names[idx],
                    fmt_stata_g(mean, 7),
                    fmt_stata_g(sd, 7),
                    fmt_stata_g(mcse, 6),
                    fmt_stata_g(median, 7),
                    fmt_stata_g(lo, 7),
                    fmt_stata_g(hi, 7)
                );
            }
        }
        if !quiet {
            println!("{}", "-".repeat(78));
        }
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(n_mcmc as f64));
        self.r_results.insert("clevel".to_string(), Cell::Number(clevel));
        self.r_results.insert("hpd".to_string(), Cell::Number(if hpd { 1.0 } else { 0.0 }));
        self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
        let mut smat = StataMatrix::new(sel_idxs.len(), 6, rows_mat);
        smat.set_row_names(&out_names);
        smat.set_col_names(&[
            "Mean".to_string(),
            "Std_dev".to_string(),
            "MCSE".to_string(),
            "Median".to_string(),
            "Lower".to_string(),
            "Upper".to_string(),
        ]);
        self.r_matrices.insert("summary".to_string(), smat);
        let _ = p;
        Ok(())
    }

    pub(super) fn exec_bmapredict(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_bma
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main_raw, opts_raw) = split_top_comma(rest.trim());
        let (vars_raw, if_expr, in_expr) = split_if_in_clause(main_raw);
        let vnames = split_top_tokens(vars_raw);
        if vnames.is_empty() {
            return Err(rc_err(102, "newvar required"));
        }
        let mut want_mean = false;
        let mut want_std = false;
        let mut want_cri = false;
        let mut use_mcmc = false;
        let mut clevel = 95.0_f64;
        let mut rseed: Option<u64> = None;
        for tok in split_top_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "mean" {
                want_mean = true;
            } else if low == "std" {
                want_std = true;
            } else if low == "cri" {
                want_cri = true;
            } else if low == "mcmcsample" {
                use_mcmc = true;
            } else if let Some(inner) = opt_paren(&tok, &["clevel"]) {
                clevel = inner.parse::<f64>().unwrap_or(95.0);
            } else if let Some(inner) = opt_paren(&tok, &["rseed"]) {
                rseed = inner.parse::<u64>().ok();
            }
        }
        if !want_mean && !want_std && !want_cri {
            want_mean = true;
        }
        let n_tot = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no dataset loaded"))?
            .row_count();
        let rows = get_row_mask(self, if_expr, in_expr)?;
        let (x_cols, ok_row) = eval_bma_design_on_rows(self, &res.predictors, &rows)?;
        let p = res.predictors.len();

        if want_cri {
            if vnames.len() < 2 {
                return Err(rc_err(102, "two new variables required for cri"));
            }
            let cs = res
                .coef_samples
                .as_ref()
                .ok_or_else(|| rc_err(301, "run bmacoefsample first"))?;
            if !quiet {
                println!("computing credible intervals using simulation.");
            }
            let seed = rseed.unwrap_or_else(|| self.rng_state.borrow_mut().next_u64());
            let mut rng = Mt64::new(seed);
            let alpha = 1.0 - clevel / 100.0;
            let mut lo_col = vec![Cell::Missing; n_tot];
            let mut hi_col = vec![Cell::Missing; n_tot];
            let t_draws = cs.draws.len();
            let mut sims = Vec::with_capacity(t_draws);
            for (ri, &row_idx) in rows.iter().enumerate() {
                if !ok_row[ri] {
                    continue;
                }
                sims.clear();
                for d in &cs.draws {
                    let mut mu = d[p];
                    for k in 0..p {
                        mu += d[k] * x_cols[k][ri];
                    }
                    let sd = d[p + 1].max(0.0).sqrt();
                    sims.push(mu + sd * rng_normal(&mut rng));
                }
                sims.sort_by(|a, b| a.total_cmp(b));
                lo_col[row_idx] = Cell::Number(quantile_sorted(&sims, 0.5 * alpha));
                hi_col[row_idx] = Cell::Number(quantile_sorted(&sims, 1.0 - 0.5 * alpha));
            }
            if let Some(ds) = self.dataset.as_mut() {
                let _ = ds.drop_variable(&vnames[0]);
                let _ = ds.drop_variable(&vnames[1]);
                ds.add_variable(vnames[0].clone(), VariableType::Double, lo_col)?;
                ds.add_variable(vnames[1].clone(), VariableType::Double, hi_col)?;
            }
            return Ok(());
        }

        if want_mean && use_mcmc {
            let cs = res
                .coef_samples
                .as_ref()
                .ok_or_else(|| rc_err(301, "run bmacoefsample first"))?;
            if !quiet {
                println!("computing posterior predictive means using simulation.");
            }
            let seed = rseed.unwrap_or_else(|| self.rng_state.borrow_mut().next_u64());
            let mut rng = Mt64::new(seed);
            let t_draws = cs.draws.len() as f64;
            let mut out_col = vec![Cell::Missing; n_tot];
            for (ri, &row_idx) in rows.iter().enumerate() {
                if !ok_row[ri] {
                    continue;
                }
                let mut acc = 0.0;
                for d in &cs.draws {
                    let mut mu = d[p];
                    for k in 0..p {
                        mu += d[k] * x_cols[k][ri];
                    }
                    let sd = d[p + 1].max(0.0).sqrt();
                    acc += mu + sd * rng_normal(&mut rng);
                }
                out_col[row_idx] = Cell::Number(acc / t_draws);
            }
            if let Some(ds) = self.dataset.as_mut() {
                let _ = ds.drop_variable(&vnames[0]);
                ds.add_variable(vnames[0].clone(), VariableType::Double, out_col)?;
            }
            return Ok(());
        }

        if want_std {
            if !quiet {
                println!("computing analytical posterior predictive std. deviations.");
            }
            let mut out_col = vec![Cell::Missing; n_tot];
            for (ri, &row_idx) in rows.iter().enumerate() {
                if !ok_row[ri] {
                    continue;
                }
                let mut x1 = vec![0.0; p + 1];
                for k in 0..p {
                    x1[k] = x_cols[k][ri];
                }
                x1[p] = 1.0;
                let mut qf = 0.0;
                for a in 0..=p {
                    for b in 0..=p {
                        qf += x1[a] * res.v_bma[a][b] * x1[b];
                    }
                }
                out_col[row_idx] = Cell::Number((res.sigma2_mean + qf).max(0.0).sqrt());
            }
            if let Some(ds) = self.dataset.as_mut() {
                let _ = ds.drop_variable(&vnames[0]);
                ds.add_variable(vnames[0].clone(), VariableType::Double, out_col)?;
            }
            return Ok(());
        }

        // Analytical posterior predictive mean
        if !quiet {
            println!("computing analytical posterior predictive means.");
        }
        let mut out_col = vec![Cell::Missing; n_tot];
        for (ri, &row_idx) in rows.iter().enumerate() {
            if !ok_row[ri] {
                continue;
            }
            let mut mu = res.b_mean[p];
            for (b, col) in res.b_mean.iter().zip(x_cols.iter()).take(p) {
                mu += b * col[ri];
            }
            out_col[row_idx] = Cell::Number(mu);
        }
        if let Some(ds) = self.dataset.as_mut() {
            let _ = ds.drop_variable(&vnames[0]);
            ds.add_variable(vnames[0].clone(), VariableType::Double, out_col)?;
        }
        Ok(())
    }

    pub(super) fn exec_bmastats(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_raw, after_raw) = split_word(trimmed);
        let sub = sub_raw.trim_end_matches(',').to_ascii_lowercase();
        let after_adj = if sub_raw.ends_with(',') {
            format!(", {after_raw}")
        } else {
            after_raw.to_string()
        };
        let res = self
            .last_bma
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        match sub.as_str() {
            "pip" => self.exec_bmastats_pip(&res, &after_adj, quiet),
            "models" => self.exec_bmastats_models(&res, &after_adj, quiet),
            "msize" => self.exec_bmastats_msize(&res, &after_adj, quiet),
            "lps" => self.exec_bmastats_lps(&res, &after_adj, quiet),
            "jointness" => self.exec_bmastats_jointness(&res, &after_adj, quiet),
            _ => Err(rc_err(198, format!("unknown bmastats subcommand '{sub_raw}'"))),
        }
    }

    fn exec_bmastats_pip(&mut self, res: &BmaResult, rest: &str, quiet: bool) -> Result<(), String> {
        let (vars_raw, opts_raw) = split_top_comma(rest.trim());
        let mut inputorder = false;
        let mut show_all = false;
        let mut cutoff = 0.01_f64;
        for tok in split_top_tokens(opts_raw) {
            let low = tok.to_ascii_lowercase();
            if low == "inputorder" {
                inputorder = true;
            } else if low == "all" {
                show_all = true;
            } else if let Some(inner) = opt_paren(&tok, &["cutoff"]) {
                cutoff = inner.parse::<f64>().unwrap_or(0.01);
            }
        }
        let p = res.predictors.len();
        let vtoks = split_top_tokens(vars_raw);
        let is_subset = !vtoks.is_empty();
        let mut idxs: Vec<usize> = if is_subset {
            let mut out = Vec::new();
            for vt in &vtoks {
                let (is_f, vn) = strip_factor_prefix(vt);
                for (k, pred) in res.predictors.iter().enumerate() {
                    if is_f {
                        if pred.raw_var == vn && pred.raw_var2.is_none() && !out.contains(&k) {
                            out.push(k);
                        }
                    } else if (pred.name == vn || pred.raw_var == vn) && !out.contains(&k) {
                        out.push(k);
                    }
                }
            }
            out
        } else {
            (0..p).collect()
        };
        if !inputorder {
            idxs.sort_by(|&a, &b| res.pips[b].total_cmp(&res.pips[a]).then_with(|| a.cmp(&b)));
        }
        let mut shown = Vec::new();
        let mut omitted = 0usize;
        for &k in &idxs {
            if !show_all && !is_subset && res.pips[k] < cutoff {
                omitted += 1;
            } else {
                shown.push(k);
            }
        }
        let n_groups = res.predictors.iter().map(|x| x.group_id).collect::<BTreeSet<_>>().len();
        let n_always = res.predictors.iter().filter(|x| x.always).count();
        if !quiet {
            println!("Posterior inclusion probability (PIP)");
            println!("{:<32} {:>16} = {:>6}", "", "No. of obs", res.n_obs);
            println!("{:<32} {:>16} = {:>6}", "", "No. of predictors", p);
            println!("{:<32} {:>16} = {:>6}", "", "Groups", n_groups);
            println!("{:<32} {:>16} = {:>6}", "", "Always", n_always);
            println!("{:<32} {:>16} = {:>6}", "", "Reported", shown.len());
            println!("{:<32} {:>16} = {:>6}", "", "No. of models", res.models.len());
            println!(
                "{:<32} {:>16} = {:>6.3}",
                "", "Mean model size", res.msize_mean_a
            );
            println!("{}", "-".repeat(52));
            println!("{:>20}   {:>12} {:>8}", "", "PIP", "Group");
            println!("{}", "-".repeat(52));
            for &k in &shown {
                println!(
                    "{:>20}   {:>12} {:>8}",
                    res.predictors[k].name,
                    fmt_stata_g(res.pips[k], if res.pips[k].abs() < 0.1 { 6 } else { 5 }),
                    res.predictors[k].group_id
                );
            }
            if !is_subset {
                println!("{:>20}   {:>12} {:>8}", "_cons", "1", 0);
            }
            println!("{}", "-".repeat(52));
            println!("Note: Using analytical PMPs.");
            if omitted > 0 {
                println!(
                    "Note: {omitted} predictors with PIP less than {} not reported.",
                    fmt_stata_g(cutoff, 4)
                );
            }
        }
        self.r_results.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p as f64));
        self.r_results.insert("p_groups".to_string(), Cell::Number(n_groups as f64));
        self.r_results.insert("p_always".to_string(), Cell::Number(n_always as f64));
        self.r_results.insert("p_rpt".to_string(), Cell::Number(shown.len() as f64));
        self.r_results.insert("k_models".to_string(), Cell::Number(res.models.len() as f64));
        self.r_results.insert("msize_mean".to_string(), Cell::Number(res.msize_mean_a));
        self.r_results.insert("pmptype".to_string(), Cell::String("analytical".to_string()));
        if is_subset {
            let vlist_clean: Vec<String> = vtoks.iter().map(|t| strip_factor_prefix(t).1).collect();
            self.r_results.insert("varnames".to_string(), Cell::String(vlist_clean.join(" ")));
        }
        let mut sflat = Vec::with_capacity(shown.len() * 2);
        let mut rnames = Vec::with_capacity(shown.len());
        for &k in &shown {
            sflat.push(res.pips[k]);
            sflat.push(res.predictors[k].group_id as f64);
            rnames.push(res.predictors[k].name.clone());
        }
        let mut sm = StataMatrix::new(shown.len(), 2, sflat);
        sm.set_row_names(&rnames);
        sm.set_col_names(&["PIP".to_string(), "Group".to_string()]);
        self.r_matrices.insert("summary".to_string(), sm);
        Ok(())
    }

    fn exec_bmastats_models(&mut self, res: &BmaResult, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_raw) = split_top_comma(rest.trim());
        let mut top_k: Option<usize> = None;
        let mut cum_target: Option<f64> = None;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["top"]) {
                top_k = inner.parse::<usize>().ok();
            } else if let Some(inner) = opt_paren(&tok, &["cumulative"]) {
                cum_target = inner.parse::<f64>().ok();
            }
        }
        let rpt = if let Some(ct) = cum_target {
            let mut acc = 0.0;
            let mut cnt = 0usize;
            for m in &res.models {
                acc += m.pmp_a;
                cnt += 1;
                if acc >= ct - 1e-12 {
                    break;
                }
            }
            cnt
        } else {
            top_k.unwrap_or(5).min(res.models.len())
        };
        let p = res.predictors.len();
        if !quiet {
            println!("Computing model probabilities ...");
            println!("Model summary      Number of models:");
            println!("                   Visited = {}", res.models.len());
            println!("                   Reported = {rpt}");
            let prob_hdr = if cum_target.is_some() {
                "Analytical CPMP"
            } else {
                "Analytical PMP"
            };
            println!("{}", "-".repeat(42));
            println!("{:>6}   {:>16} {:>12}", "Model", prob_hdr, "Model size");
            println!("{}", "-".repeat(42));
            let mut cpmp = 0.0;
            for (i, m) in res.models[..rpt].iter().enumerate() {
                cpmp += m.pmp_a;
                let pv = if cum_target.is_some() { cpmp } else { m.pmp_a };
                println!(
                    "{:>6}   {:>16} {:>12}",
                    i + 1,
                    fmt_stata_g(pv, if pv.abs() < 0.1 { 5 } else { 4 }),
                    m.size
                );
            }
            println!("{}", "-".repeat(42));
            println!("Variable-inclusion summary");
            let mut var_order: Vec<usize> = (0..p).collect();
            var_order.sort_by(|&a, &b| res.pips[b].total_cmp(&res.pips[a]));
            for &k in &var_order {
                let any_in = res.models[..rpt].iter().any(|m| ((m.mask >> k) & 1) == 1);
                if !any_in {
                    continue;
                }
                let marks: Vec<&str> = res.models[..rpt]
                    .iter()
                    .map(|m| if ((m.mask >> k) & 1) == 1 { "x" } else { " " })
                    .collect();
                println!("{:>14}   {}", res.predictors[k].name, marks.join("  "));
            }
            println!("Legend:");
            println!("  x - estimated");
        }
        self.r_results.insert("pmptype".to_string(), Cell::String("analytical".to_string()));
        self.r_results.insert("k_models".to_string(), Cell::Number(res.models.len() as f64));
        self.r_results.insert("k_models_rpt".to_string(), Cell::Number(rpt as f64));
        let mut sum_flat = Vec::with_capacity(rpt * 2);
        let mut cpmp = 0.0;
        let mut rank_flat = Vec::with_capacity(rpt);
        for (i, m) in res.models[..rpt].iter().enumerate() {
            cpmp += m.pmp_a;
            sum_flat.push(if cum_target.is_some() { cpmp } else { m.pmp_a });
            sum_flat.push(m.size as f64);
            rank_flat.push((i + 1) as f64);
        }
        let mut vincl = Vec::with_capacity(p * rpt);
        for k in 0..p {
            for m in &res.models[..rpt] {
                vincl.push(if ((m.mask >> k) & 1) == 1 { 1.0 } else { 0.0 });
            }
        }
        self.r_matrices.insert("summary".to_string(), StataMatrix::new(rpt, 2, sum_flat));
        self.r_matrices.insert("rank".to_string(), StataMatrix::new(1, rpt, rank_flat));
        self.r_matrices.insert("varinclmat".to_string(), StataMatrix::new(p, rpt, vincl));
        Ok(())
    }

    fn exec_bmastats_msize(&mut self, res: &BmaResult, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_raw) = split_top_comma(rest.trim());
        let with_const = split_top_tokens(opts_raw)
            .iter()
            .any(|t| t.eq_ignore_ascii_case("constant"));
        let p = res.predictors.len();
        let shift = if with_const { 1 } else { 0 };
        let min_s = res.models.iter().map(|m| m.size).min().unwrap_or(0) + shift;
        let max_s = res.models.iter().map(|m| m.size).max().unwrap_or(p) + shift;
        let prior_mean = res.msize_mean_prior + shift as f64;
        let post_mean_a = res.msize_mean_a + shift as f64;
        let prior_med = (p / 2 + shift) as f64;
        let mut cum = 0.0;
        let mut post_med = min_s as f64;
        let mut by_size = vec![0.0; p + 1];
        for m in &res.models {
            if m.size <= p {
                by_size[m.size] += m.pmp_a;
            }
        }
        for (s, &w) in by_size.iter().enumerate() {
            cum += w;
            if cum >= 0.5 {
                post_med = (s + shift) as f64;
                break;
            }
        }
        if !quiet {
            println!("Model-size summary");
            println!("Number of models = {}", res.models.len());
            println!("Minimum = {min_s}");
            println!("Maximum = {max_s}");
            println!("{}", "-".repeat(42));
            println!("{:>18}   {:>10} {:>10}", "", "Mean", "Median");
            println!("{}", "-".repeat(42));
            println!("Prior");
            println!("{:>18}   {:>10.4} {:>10}", "Analytical", prior_mean, prior_med as usize);
            println!("Posterior");
            println!("{:>18}   {:>10.4} {:>10}", "Analytical", post_mean_a, post_med as usize);
            println!("{}", "-".repeat(42));
            if !res.is_sampling {
                println!("Note: Frequency summaries not available.");
            }
        }
        self.r_results.insert("k_models".to_string(), Cell::Number(res.models.len() as f64));
        self.r_results.insert("msize_mean_prior".to_string(), Cell::Number(prior_mean));
        self.r_results.insert("msize_mean_a".to_string(), Cell::Number(post_mean_a));
        self.r_results.insert("constant".to_string(), Cell::Number(shift as f64));
        Ok(())
    }

    fn exec_bmastats_lps(&mut self, res: &BmaResult, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, _) = split_top_comma(rest.trim());
        let (_, if_expr, in_expr) = split_if_in_clause(main_raw);
        let rows = get_row_mask(self, if_expr, in_expr)?;
        let (x_cols, ok_row) = eval_bma_design_on_rows(self, &res.predictors, &rows)?;
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no dataset loaded"))?;
        let dep_col = ds.column_index(&res.depvar)?;
        let df = (res.n_obs as f64 - 1.0).max(1.0);
        let nf = res.n_obs as f64;
        let p = res.predictors.len();

        let mut lps_vals = Vec::new();
        for (ri, &row_idx) in rows.iter().enumerate() {
            if !ok_row[ri] {
                continue;
            }
            let y_star = match ds.rows[row_idx][dep_col] {
                Cell::Number(v) if v.is_finite() => v,
                _ => continue,
            };
            let mut z_star = vec![0.0; p];
            for k in 0..p {
                z_star[k] = x_cols[k][ri] - res.x_means[k];
            }
            let mut terms = Vec::with_capacity(res.models.len());
            for m in &res.models {
                if m.pmp_a <= 0.0 {
                    continue;
                }
                let delta = m.g_used / (1.0 + m.g_used);
                let mut mu = res.y_mean;
                let mut qf = 0.0;
                for (a, &ia) in m.inc.iter().enumerate() {
                    mu += delta * z_star[ia] * m.beta_ols[a];
                    for (b, &ib) in m.inc.iter().enumerate() {
                        qf += z_star[ia] * m.ztz_inv[a][b] * z_star[ib];
                    }
                }
                let scale = ((m.s2_delta / df) * (1.0 + 1.0 / nf + delta * qf)).max(1e-18).sqrt();
                terms.push(m.pmp_a.ln() + student_t_logpdf(y_star, df, mu, scale));
            }
            let lse = crate::bma::log_sum_exp(&terms);
            lps_vals.push(-lse);
        }
        let n_eval = lps_vals.len();
        let lps_mean = sample_mean(&lps_vals);
        let lps_min = lps_vals.iter().copied().fold(f64::INFINITY, f64::min);
        let lps_max = lps_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let entropy = 0.5 * (1.0 + (2.0 * PI * res.sigma2_mean).ln());

        if !quiet {
            println!("Log predictive-score (LPS)");
            println!("Number of observations = {n_eval}");
            println!("Posterior mean sigma2 = {}", fmt_stata_g(res.sigma2_mean, 5));
            println!("Entropy                = {}", fmt_stata_g(entropy, 6));
            println!("{}", "-".repeat(48));
            println!(
                "{:>10}   {:>11} {:>11} {:>11}",
                "", "Mean", "Minimum", "Maximum"
            );
            println!("{}", "-".repeat(48));
            println!(
                "{:>10}   {:>11} {:>11} {:>11}",
                "LPS",
                fmt_stata_g(lps_mean, 7),
                fmt_stata_g(lps_min, 7),
                fmt_stata_g(lps_max, 7)
            );
            println!("{}", "-".repeat(48));
            println!("Note: Using analytical PMPs.");
        }
        self.r_results.insert("N".to_string(), Cell::Number(n_eval as f64));
        self.r_results.insert("sigma2".to_string(), Cell::Number(res.sigma2_mean));
        self.r_results.insert("entropy".to_string(), Cell::Number(entropy));
        self.r_results.insert("pmptype".to_string(), Cell::String("analytical".to_string()));
        let mut sm = StataMatrix::new(1, 3, vec![lps_mean, lps_min, lps_max]);
        sm.set_row_names(&["LPS".to_string()]);
        sm.set_col_names(&["Mean".to_string(), "Min".to_string(), "Max".to_string()]);
        self.r_matrices.insert("summary".to_string(), sm);
        Ok(())
    }

    fn exec_bmastats_jointness(&mut self, res: &BmaResult, rest: &str, quiet: bool) -> Result<(), String> {
        let (vars_raw, _) = split_top_comma(rest.trim());
        let vtoks = split_top_tokens(vars_raw);
        let mut idxs = Vec::new();
        for vt in &vtoks {
            if let Some(i) = res.predictors.iter().position(|p| p.name == *vt || p.raw_var == *vt) {
                idxs.push(i);
            }
        }
        if idxs.len() < 2 {
            return Err(rc_err(102, "at least two predictors required for bmastats jointness"));
        }
        let pair_probs = |u: usize, v: usize| -> (f64, f64, f64, f64, f64, f64) {
            let (mut p00, mut p01, mut p10, mut p11) = (0.0, 0.0, 0.0, 0.0);
            for m in &res.models {
                let hu = ((m.mask >> u) & 1) == 1;
                let hv = ((m.mask >> v) & 1) == 1;
                match (hu, hv) {
                    (false, false) => p00 += m.pmp_a,
                    (false, true) => p01 += m.pmp_a,
                    (true, false) => p10 += m.pmp_a,
                    (true, true) => p11 += m.pmp_a,
                }
            }
            (p00, p01, p10, p11, p10 + p11, p01 + p11)
        };
        let dw_fn = |p00: f64, p01: f64, p10: f64, p11: f64| -> f64 {
            let num = p11 * p00;
            let den = p01 * p10;
            if num <= 0.0 || den <= 0.0 {
                f64::NAN
            } else {
                (num / den).ln()
            }
        };

        if !quiet {
            println!("Computing model probabilities ...");
        }
        let vnames: Vec<String> = idxs.iter().map(|&i| res.predictors[i].name.clone()).collect();
        self.r_results.insert("pmptype".to_string(), Cell::String("analytical".to_string()));
        self.r_results.insert("varnames".to_string(), Cell::String(vnames.join(" ")));

        if idxs.len() == 2 {
            let (p00, p01, p10, p11, pu, pv) = pair_probs(idxs[0], idxs[1]);
            let dw = dw_fn(p00, p01, p10, p11);
            let ls1 = if pu + pv - p11 > 0.0 { p11 / (pu + pv - p11) } else { f64::NAN };
            let ls2 = if p10 + p01 > 0.0 { p11 / (p10 + p01) } else { f64::NAN };
            let yq_den = p11 * p00 + p10 * p01;
            let yq = if yq_den > 0.0 { (p11 * p00 - p10 * p01) / yq_den } else { f64::NAN };

            if !quiet {
                println!("Variables: {} {}", vnames[0], vnames[1]);
                println!("{}", "-".repeat(42));
                println!("{:<22} {:>14}", "Doppelhofer-Weeks", fmt_stata_g(dw, 7));
                println!("{:<22} {:>14}", "Ley-Steel type 1", fmt_stata_g(ls1, 7));
                println!("{:<22} {:>14}", "Ley-Steel type 2", fmt_stata_g(ls2, 7));
                println!("{:<22} {:>14}", "Yule's Q", fmt_stata_g(yq, 7));
                println!("{}", "-".repeat(42));
                println!("Note: Using analytical PMPs.");
                if !dw.is_finite() || !ls1.is_finite() || !ls2.is_finite() || !yq.is_finite() {
                    println!("Note: Some measures are undefined.");
                }
            }
            self.r_results.insert("p00".to_string(), Cell::Number(p00));
            self.r_results.insert("p01".to_string(), Cell::Number(p01));
            self.r_results.insert("p10".to_string(), Cell::Number(p10));
            self.r_results.insert("p11".to_string(), Cell::Number(p11));
            self.r_results.insert("dw".to_string(), if dw.is_finite() { Cell::Number(dw) } else { Cell::Missing });
            self.r_results.insert("ls1".to_string(), if ls1.is_finite() { Cell::Number(ls1) } else { Cell::Missing });
            self.r_results.insert("ls2".to_string(), if ls2.is_finite() { Cell::Number(ls2) } else { Cell::Missing });
            self.r_results.insert("yq".to_string(), if yq.is_finite() { Cell::Number(yq) } else { Cell::Missing });
        } else {
            if !quiet {
                println!("Doppelhofer-Weeks jointness");
                print!("{:>14}  ", "");
                for vn in &vnames {
                    print!(" {:>11}", vn);
                }
                println!();
                for (a, &ia) in idxs.iter().enumerate() {
                    print!("{:>14}  ", vnames[a]);
                    for (b, &ib) in idxs.iter().enumerate() {
                        if a == b {
                            print!(" {:>11}", ".");
                        } else {
                            let (p00, p01, p10, p11, _, _) = pair_probs(ia, ib);
                            let dw = dw_fn(p00, p01, p10, p11);
                            print!(" {:>11}", fmt_stata_g(dw, 7));
                        }
                    }
                    println!();
                }
                println!("Note: Using analytical PMPs.");
            }
        }
        Ok(())
    }

    pub(super) fn exec_bmagraph(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_raw, after_raw) = split_word(trimmed);
        let sub = sub_raw.trim_end_matches(',').to_ascii_lowercase();
        let after_adj = if sub_raw.ends_with(',') {
            format!(", {after_raw}")
        } else {
            after_raw.to_string()
        };
        let res = self
            .last_bma
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (spec_raw, opts_raw) = split_top_comma(&after_adj);
        let opt_toks = split_top_tokens(opts_raw);

        match sub.as_str() {
            "coefdensity" => {
                let mut lcolor = String::new();
                for tok in &opt_toks {
                    if let Some(inner) = opt_paren(tok, &["lcolor"]) {
                        lcolor = inner.to_string();
                    }
                }
                let p = res.predictors.len();
                let stoks = split_top_tokens(spec_raw);
                let idxs: Vec<usize> = if stoks.is_empty() || stoks.iter().any(|t| t == "_all") {
                    (0..p).collect()
                } else {
                    let mut v = Vec::new();
                    for t in stoks {
                        let clean = t.trim_start_matches('{').trim_end_matches('}');
                        if clean == "_cons" {
                            v.push(p);
                        } else if let Some(i) = res.predictors.iter().position(|pr| pr.name == clean) {
                            v.push(i);
                        }
                    }
                    if v.is_empty() { (0..p).collect() } else { v }
                };
                self.last_graph_svg = Some(render_bma_coefdensity_svg(&res, &idxs, &lcolor));
                Ok(())
            }
            "msize" => {
                if !res.is_sampling && !quiet {
                    println!("note: frequency posterior model-size distribution not available.");
                }
                self.last_graph_svg = Some(render_bma_msize_svg(&res));
                Ok(())
            }
            "pmp" => {
                let cumulative = opt_toks.iter().any(|t| t.eq_ignore_ascii_case("cumulative"));
                self.last_graph_svg = Some(render_bma_pmp_svg(&res, cumulative));
                Ok(())
            }
            "varmap" => {
                if !quiet {
                    println!("Computing model probabilities ...");
                }
                let mut top_k = None;
                let mut equalwidths = false;
                let mut pipcutoff = 0.0_f64;
                for tok in &opt_toks {
                    if tok.eq_ignore_ascii_case("equalwidths") {
                        equalwidths = true;
                    } else if let Some(inner) = opt_paren(tok, &["top"]) {
                        top_k = inner.parse::<usize>().ok();
                    } else if let Some(inner) = opt_paren(tok, &["pipcutoff"]) {
                        pipcutoff = inner.parse::<f64>().unwrap_or(0.0);
                    }
                }
                self.last_graph_svg = Some(render_bma_varmap_svg(&res, top_k, equalwidths, pipcutoff));
                Ok(())
            }
            _ => Err(rc_err(198, format!("unknown bmagraph subcommand '{sub_raw}'"))),
        }
    }
}
