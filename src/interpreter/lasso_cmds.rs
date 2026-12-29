use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::Path;

use dta::stata::dta::variable_type::VariableType;
use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::output::println;
use crate::lasso::inference::{pattern_specificity, run_inference, voi_sublasso_label};
use crate::lasso::plots::{render_coefpath_svg, render_cv_or_bic_svg, XUnits};
use crate::lasso::selection::{
    ensure_postselection_for_entry, fit_sub_lasso, recompute_cox_baseline,
};
use crate::lasso::solver::{
    compute_deviance, compute_null_deviance, normalize_weights, CoxData,
};
use crate::lasso::{
    dataset_depvar_checksum, split_always_and_other, AdaptiveInit, CrossGridMode, InferenceMeta,
    LassoCmdKind, LassoFitConfig, LassoModel, LassoState, LassoTermSpec, NoMinPolicy, PluginType,
    SelectionMethod, SubLasso,
};
use crate::matrix::StataMatrix;
use crate::regression::{
    expand_rhs_design, expand_rhs_design_all_levels,
    normal_cdf, normal_inv_cdf, DesignTerm, FittedRegression, ModelKind,
};
use crate::rng::Mt64;

use super::coef_table;
use super::{
    parse_paren_option, split_comma, split_names, split_option_tokens, split_qualifiers,
    split_word, strip_quotes, storage_type_from_name, is_type_name, Interpreter,
};

type ParsedLassoWeight = (Vec<String>, Option<(String, String)>);

fn parse_lasso_weight(tokens: &[String]) -> Result<ParsedLassoWeight, String> {
    // Handles `[fweight=w]` or `[iweight=w]` or `[aw=w]` inside main tokens.
    let joined = tokens.join(" ");
    if let Some(lb) = joined.find('[') {
        if let Some(rb_rel) = joined[lb..].find(']') {
            let rb = lb + rb_rel;
            let inner = joined[lb + 1..rb].trim();
            let before = joined[..lb].trim();
            let after = joined[rb + 1..].trim();
            let rest = format!("{before} {after}");
            let (wt_raw, wvar_raw) = inner
                .split_once('=')
                .ok_or_else(|| rc_err(198, format!("invalid weight specification: [{inner}]")))?;
            let wtype = match wt_raw.trim().to_ascii_lowercase().as_str() {
                "fw" | "fweight" | "fweights" => "fweight".to_string(),
                "iw" | "iweight" | "iweights" => "iweight".to_string(),
                "aw" | "aweight" | "aweights" => {
                    return Err(rc_err(101, "aweight not allowed"))
                }
                "pw" | "pweight" | "pweights" => {
                    return Err(rc_err(101, "pweight not allowed"))
                }
                other => return Err(rc_err(198, format!("weight type {other} not allowed"))),
            };
            return Ok((split_names(&rest), Some((wtype, wvar_raw.trim().to_string()))));
        }
    }
    Ok((tokens.to_vec(), None))
}

fn split_top_level_tokens(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    for ch in s.chars() {
        if ch == '(' {
            depth += 1;
            cur.push(ch);
        } else if ch == ')' {
            depth = depth.saturating_sub(1);
            cur.push(ch);
        } else if ch.is_whitespace() && depth == 0 {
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

fn parse_selection_spec(inner: &str, cfg: &mut LassoFitConfig) -> Result<(), String> {
    let (m_raw, sub_opts) = split_comma(inner);
    let m = m_raw.trim().to_ascii_lowercase();
    match m.as_str() {
        "cv" => cfg.selection = SelectionMethod::Cv,
        "adaptive" | "adapt" => cfg.selection = SelectionMethod::Adaptive,
        "plugin" | "plug" => cfg.selection = SelectionMethod::Plugin,
        "bic" => cfg.selection = SelectionMethod::Bic,
        "none" => cfg.selection = SelectionMethod::None,
        other => return Err(rc_err(198, format!("invalid selection({other})"))),
    }
    for opt in split_option_tokens(sub_opts) {
        let low = opt.to_ascii_lowercase();
        match low.as_str() {
            "alllambdas" | "alllambda" | "all" => cfg.alllambdas = true,
            "serule" | "se" => cfg.serule = true,
            "stopok" => cfg.no_min_policy = NoMinPolicy::StopOk,
            "strict" => cfg.no_min_policy = NoMinPolicy::Strict,
            "gridminok" => cfg.no_min_policy = NoMinPolicy::GridMinOk,
            "heteroskedastic" | "het" => cfg.plugin_type = PluginType::Heteroskedastic,
            "homoskedastic" | "hom" => cfg.plugin_type = PluginType::Homoskedastic,
            "unpenalized" => cfg.adapt_init = AdaptiveInit::Unpenalized,
            "ridge" => cfg.adapt_init = AdaptiveInit::Ridge,
            "postselection" | "post" => cfg.bic_postselection = true,
            _ => {
                if let Some(v) = parse_paren_option(&opt, &["folds", "fold", "f"]) {
                    let nf: usize = v
                        .trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid folds({v})")))?;
                    if nf < 2 {
                        return Err(rc_err(198, "folds() must be >= 2"));
                    }
                    cfg.folds = nf;
                } else if let Some(v) = parse_paren_option(&opt, &["steps", "step"]) {
                    let ns: usize = v
                        .trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid steps({v})")))?;
                    if ns < 2 {
                        return Err(rc_err(198, "steps() must be >= 2"));
                    }
                    cfg.adapt_steps = ns;
                } else if let Some(v) = parse_paren_option(&opt, &["power", "pow"]) {
                    let pw: f64 = v
                        .trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid power({v})")))?;
                    if !(0.25..=2.0).contains(&pw) {
                        return Err(rc_err(198, "power() must be in [0.25, 2]"));
                    }
                    cfg.adapt_power = pw;
                } else {
                    return Err(rc_err(198, format!("invalid selection suboption: {opt}")));
                }
            }
        }
    }
    Ok(())
}

fn parse_grid_spec(inner: &str, cfg: &mut LassoFitConfig) -> Result<(), String> {
    let (n_raw, sub_opts) = split_comma(inner);
    let ng: usize = n_raw
        .trim()
        .parse()
        .map_err(|_| rc_err(198, format!("invalid grid({inner})")))?;
    if ng == 0 {
        return Err(rc_err(198, "grid() count must be >= 1"));
    }
    cfg.n_grid = ng;
    for opt in split_option_tokens(sub_opts) {
        if let Some(v) = parse_paren_option(&opt, &["ratio", "r"]) {
            let r: f64 = v
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid ratio({v})")))?;
            if r <= 0.0 || r >= 1.0 {
                return Err(rc_err(198, "ratio() must be in (0, 1)"));
            }
            cfg.ratio = Some(r);
        } else if let Some(v) = parse_paren_option(&opt, &["min", "m"]) {
            let m: f64 = v
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid min({v})")))?;
            if m <= 0.0 {
                return Err(rc_err(198, "min() must be > 0"));
            }
            cfg.min_lambda = Some(m);
        } else {
            return Err(rc_err(198, format!("invalid grid suboption: {opt}")));
        }
    }
    Ok(())
}

fn parse_lasso_common_opt(opt: &str, cfg: &mut LassoFitConfig) -> Result<bool, String> {
    let low = opt.to_ascii_lowercase();
    match low.as_str() {
        "noconstant" | "nocons" | "noco" => {
            cfg.noconstant = true;
            return Ok(true);
        }
        "nolog" => {
            cfg.nolog = true;
            return Ok(true);
        }
        "log" => {
            cfg.nolog = false;
            return Ok(true);
        }
        _ => {}
    }
    if let Some(v) = parse_paren_option(opt, &["selection", "sel"]) {
        parse_selection_spec(&v, cfg)?;
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["grid"]) {
        parse_grid_spec(&v, cfg)?;
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["stop"]) {
        cfg.stop = v
            .trim()
            .parse()
            .map_err(|_| rc_err(198, format!("invalid stop({v})")))?;
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["cvtolerance", "cvtol"]) {
        cfg.cv_tol = v
            .trim()
            .parse()
            .map_err(|_| rc_err(198, format!("invalid cvtolerance({v})")))?;
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["bictolerance", "bictol"]) {
        cfg.bic_tol = v
            .trim()
            .parse()
            .map_err(|_| rc_err(198, format!("invalid bictolerance({v})")))?;
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["tolerance", "tol"]) {
        cfg.tol = v
            .trim()
            .parse()
            .map_err(|_| rc_err(198, format!("invalid tolerance({v})")))?;
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["dtolerance", "dtol"]) {
        cfg.dtol = Some(
            v.trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid dtolerance({v})")))?,
        );
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["rseed"]) {
        let s: u64 = v
            .trim()
            .parse()
            .map_err(|_| rc_err(198, format!("invalid rseed({v})")))?;
        cfg.rseed = Some(s);
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["offset", "off"]) {
        cfg.offset_var = Some(v.trim().to_string());
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["exposure", "exp"]) {
        cfg.exposure_var = Some(v.trim().to_string());
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["cluster", "clust", "cl"]) {
        cfg.cluster_var = Some(v.trim().to_string());
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["alphas", "alpha"]) {
        let mut list = Vec::new();
        for tok in v.split_whitespace() {
            let a: f64 = tok
                .parse()
                .map_err(|_| rc_err(198, format!("invalid alpha value '{tok}'")))?;
            if !(0.0..=1.0).contains(&a) {
                return Err(rc_err(198, "alpha() values must be in [0, 1]"));
            }
            list.push(a);
        }
        if !list.is_empty() {
            cfg.alphas = list;
        }
        return Ok(true);
    }
    if let Some(v) = parse_paren_option(opt, &["crossgrid"]) {
        cfg.crossgrid = match v.trim().to_ascii_lowercase().as_str() {
            "augmented" | "aug" => CrossGridMode::Augmented,
            "union" => CrossGridMode::Union,
            "different" | "diff" => CrossGridMode::Different,
            other => return Err(rc_err(198, format!("invalid crossgrid({other})"))),
        };
        return Ok(true);
    }
    Ok(false)
}

fn format_base_term_label(
    name: &str,
    base_singles: &std::collections::HashSet<String>,
) -> String {
    let mark_part = |part: &str| -> String {
        if let Some((lvl, var)) = part.split_once('.') {
            if lvl.parse::<f64>().is_ok() {
                return format!("{lvl}b.{var}");
            }
        }
        part.to_string()
    };
    if !name.contains('#') {
        return mark_part(name);
    }
    let parts: Vec<&str> = name.split('#').collect();
    let any_single_base = parts.iter().any(|p| base_singles.contains(*p));
    parts
        .iter()
        .map(|p| {
            if any_single_base {
                if base_singles.contains(*p) {
                    mark_part(p)
                } else {
                    (*p).to_string()
                }
            } else {
                mark_part(p)
            }
        })
        .collect::<Vec<_>>()
        .join("#")
}

/// Build display names and base-level flags aligned strictly 1-to-1 with active `voi_names`.
fn build_voi_display_entries(
    ds: &Dataset,
    voi_names: &[String],
    exog_tokens: &[String],
    endog_tokens: &[String],
    rows: &[usize],
) -> Result<(Vec<String>, Vec<bool>), String> {
    let mut all_tokens = Vec::with_capacity(exog_tokens.len() + endog_tokens.len());
    all_tokens.extend(exog_tokens.iter().cloned());
    all_tokens.extend(endog_tokens.iter().cloned());
    let (all_names, _) = expand_rhs_design_all_levels(ds, &all_tokens, rows)?;
    let active_set: std::collections::HashSet<&str> =
        voi_names.iter().map(String::as_str).collect();
    let base_singles: std::collections::HashSet<String> = all_names
        .iter()
        .filter(|n| !n.contains('#') && !active_set.contains(n.as_str()))
        .cloned()
        .collect();
    let mut display_names = Vec::with_capacity(all_names.len());
    let mut is_base = Vec::with_capacity(all_names.len());
    let mut seen_active: std::collections::HashSet<&str> = std::collections::HashSet::new();
    let mut active_seq: Vec<&str> = Vec::with_capacity(voi_names.len());
    for nm in &all_names {
        if active_set.contains(nm.as_str()) {
            if seen_active.insert(nm.as_str()) {
                display_names.push(nm.clone());
                is_base.push(false);
                active_seq.push(nm.as_str());
            }
        } else {
            display_names.push(format_base_term_label(nm, &base_singles));
            is_base.push(true);
        }
    }
    let exact_match = active_seq.len() == voi_names.len()
        && active_seq
            .iter()
            .zip(voi_names.iter())
            .all(|(a, b)| *a == b.as_str());
    if exact_match {
        Ok((display_names, is_base))
    } else {
        Ok((voi_names.to_vec(), vec![false; voi_names.len()]))
    }
}

fn parse_cluster_ids(ds: &Dataset, rows: &[usize], clustvar: &str) -> Result<(Vec<usize>, usize), String> {
    let col = ds.column_index(clustvar)?;
    let mut map: BTreeMap<String, usize> = BTreeMap::new();
    let mut out = Vec::with_capacity(rows.len());
    for &r in rows {
        let key = match &ds.rows[r][col] {
            Cell::Number(v) => {
                let norm = if *v == 0.0 { 0.0 } else { *v };
                format!("N:{:016x}", norm.to_bits())
            }
            Cell::String(s) => format!("S:{s}"),
            _ => return Err(rc_err(498, "missing cluster value in estimation sample")),
        };
        let next = map.len();
        let id = *map.entry(key).or_insert(next);
        out.push(id);
    }
    Ok((out, map.len()))
}

fn build_e_b_v_from_sub(sub: &SubLasso) -> (StataMatrix, StataMatrix, HashMap<String, f64>, HashMap<String, f64>) {
    let names = sub.format_e_b_names();
    let k = names.len();
    let mut b_data = vec![0.0; k];
    let mut b_map = HashMap::new();
    let mut se_map = HashMap::new();
    if let Some(g) = sub.selected_entry() {
        for (j, &val) in g.beta_raw.iter().enumerate() {
            b_data[j] = val;
            b_map.insert(names[j].clone(), val);
            se_map.insert(names[j].clone(), f64::NAN);
        }
        if !sub.noconstant && sub.model != LassoModel::Cox {
            b_data[k - 1] = g.intercept_raw;
            b_map.insert("_cons".to_string(), g.intercept_raw);
            se_map.insert("_cons".to_string(), f64::NAN);
        }
    }
    let b_mat = StataMatrix {
        rows: 1,
        cols: k,
        data: b_data,
        row_names: vec!["y1".to_string()],
        col_names: names.clone(),
        row_eqs: vec![String::new()],
        col_eqs: vec![String::new(); k],
    };
    let v_mat = StataMatrix {
        rows: k,
        cols: k,
        data: vec![0.0; k * k],
        row_names: names.clone(),
        col_names: names,
        row_eqs: vec![String::new(); k],
        col_eqs: vec![String::new(); k],
    };
    (b_mat, v_mat, b_map, se_map)
}

fn print_sub_lasso_summary(sub: &SubLasso, cmd_title: &str) {
    println!(
        "{:<48} No. of obs        = {:>10}",
        cmd_title,
        format_int(sub.n_obs)
    );
    println!(
        "{:<48} No. of covariates = {:>10}",
        "",
        format_int(sub.term_names.len() + sub.omitted_names.len())
    );
    let sel_str = match sub.selection {
        SelectionMethod::Cv => "Cross-validation".to_string(),
        SelectionMethod::Adaptive => "Adaptive".to_string(),
        SelectionMethod::Plugin => format!(
            "Plugin {}",
            sub.plugin_type.map(|p| p.as_str()).unwrap_or("heteroskedastic")
        ),
        SelectionMethod::Bic => "BIC".to_string(),
        SelectionMethod::None => "None".to_string(),
    };
    if sub.selection == SelectionMethod::Cv {
        println!(
            "Selection: {:<37} No. of CV folds   = {:>10}",
            sel_str, sub.n_folds
        );
    } else if sub.selection == SelectionMethod::Adaptive {
        println!(
            "Selection: {:<37} No. of lasso steps= {:>10}",
            sel_str, sub.n_steps
        );
    } else {
        println!("Selection: {sel_str}");
    }
    println!();
    let is_lin = sub.model == LassoModel::Linear;
    let is_cv_or_ad = matches!(sub.selection, SelectionMethod::Cv | SelectionMethod::Adaptive);
    if sub.is_elasticnet {
        println!("-------------------------------------------------------------------------------");
        println!(
            "{:<7} {:>5} {:>16} {:>11} {:>8} {:>11} {:>12}",
            "alpha",
            "ID",
            "Description",
            "lambda",
            "Nonzero",
            if is_lin { "OS R-sq" } else { "OS dev.rat" },
            if is_cv_or_ad {
                if is_lin { "CV MPE" } else { "CV dev." }
            } else {
                "BIC"
            }
        );
        println!("-------------------------------------------------------------------------------");
        for &alpha in &sub.alphas {
            let group: Vec<_> = sub
                .grid
                .iter()
                .filter(|g| (g.alpha - alpha).abs() <= 1e-6)
                .collect();
            if group.is_empty() {
                continue;
            }
            println!("{alpha:.3}");
            let mut show_ids: Vec<usize> = Vec::new();
            show_ids.push(group.first().unwrap().id);
            if let Some(pos) = group.iter().position(|g| g.id == sub.id_sel) {
                if pos > 0 {
                    show_ids.push(group[pos - 1].id);
                }
                show_ids.push(group[pos].id);
                if pos + 1 < group.len() {
                    show_ids.push(group[pos + 1].id);
                }
            }
            show_ids.push(group.last().unwrap().id);
            show_ids.sort();
            show_ids.dedup();
            for sid in show_ids {
                let g = group.iter().find(|x| x.id == sid).unwrap();
                let star = if g.id == sub.id_sel { "*" } else { " " };
                let desc = describe_grid_row(g.id, group.first().unwrap().id, group.last().unwrap().id, sub.id_sel);
                let os = g.r2_os.unwrap_or(g.r2_in);
                let metric = if is_cv_or_ad {
                    g.cvm.unwrap_or(g.dev)
                } else {
                    g.bic.unwrap_or(g.dev)
                };
                println!(
                    "        {star}{:>3} {:>16} {:>11} {:>8} {:>11.4} {:>12}",
                    g.id,
                    desc,
                    coef_table::fmt_g(g.display_lambda, 9),
                    g.n_nonzero,
                    os,
                    coef_table::fmt_g(metric, 9)
                );
            }
        }
        println!("-------------------------------------------------------------------------------");
        println!("* alpha and lambda selected by {}.", sub.selection_criterion);
    } else {
        println!("-------------------------------------------------------------------------------");
        let r2_lbl = if is_cv_or_ad {
            if is_lin { "OS R-sq" } else { "OS dev.rat" }
        } else if is_lin {
            "In-sample R2"
        } else {
            "Dev. ratio"
        };
        let metric_lbl = if is_cv_or_ad {
            if is_lin { "CV MPE" } else { "CV dev." }
        } else {
            "BIC"
        };
        println!(
            "  {:>4} {:>16} {:>11} {:>8} {:>12} {:>12}",
            "ID", "Description", "lambda", "Nonzero", r2_lbl, metric_lbl
        );
        println!("-------------------------------------------------------------------------------");
        let group: Vec<_> = if sub.selection == SelectionMethod::Adaptive {
            sub.grid.iter().filter(|g| g.step == sub.n_steps).collect()
        } else {
            sub.grid.iter().collect()
        };
        if !group.is_empty() {
            let mut show_ids: Vec<usize> = Vec::new();
            let first_id = group.first().unwrap().id;
            let last_id = group.last().unwrap().id;
            show_ids.push(first_id);
            if let Some(pos) = group.iter().position(|g| g.id == sub.id_sel) {
                if pos > 0 {
                    show_ids.push(group[pos - 1].id);
                }
                show_ids.push(group[pos].id);
                if pos + 1 < group.len() {
                    show_ids.push(group[pos + 1].id);
                }
            }
            show_ids.push(last_id);
            show_ids.sort();
            show_ids.dedup();
            for sid in show_ids {
                let g = group.iter().find(|x| x.id == sid).unwrap();
                let star = if g.id == sub.id_sel { "*" } else { " " };
                let desc = describe_grid_row(g.id, first_id, last_id, sub.id_sel);
                let r2v = if is_cv_or_ad {
                    g.r2_os.unwrap_or(g.r2_in)
                } else {
                    g.r2_in
                };
                let metric = if is_cv_or_ad {
                    g.cvm.unwrap_or(g.dev)
                } else {
                    g.bic.unwrap_or(g.dev)
                };
                println!(
                    "{star} {:>4} {:>16} {:>11} {:>8} {:>12.4} {:>12}",
                    g.id,
                    desc,
                    coef_table::fmt_g(g.display_lambda, 9),
                    g.n_nonzero,
                    r2v,
                    coef_table::fmt_g(metric, 9)
                );
            }
        }
        println!("-------------------------------------------------------------------------------");
        if sub.selection == SelectionMethod::Plugin {
            println!(
                "* lambda selected by plugin formula assuming {} errors.",
                sub.plugin_type.map(|p| p.as_str()).unwrap_or("heteroskedastic")
            );
        } else {
            println!("* lambda selected by {}.", sub.selection_criterion);
        }
    }
}

fn describe_grid_row(id: usize, first_id: usize, last_id: usize, sel_id: usize) -> &'static str {
    if id == sel_id {
        "selected lambda"
    } else if id == first_id {
        "first lambda"
    } else if id == last_id {
        "last lambda"
    } else if id < sel_id {
        "lambda before"
    } else {
        "lambda after"
    }
}

fn format_int(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out.chars().rev().collect()
}

fn model_title(cmd: LassoCmdKind, model: LassoModel) -> String {
    let prefix = match cmd {
        LassoCmdKind::Elasticnet => "Elastic net",
        LassoCmdKind::Sqrtlasso => "Square-root lasso",
        _ => "Lasso",
    };
    let m = match model {
        LassoModel::Linear => "linear",
        LassoModel::Logit => "logit",
        LassoModel::Probit => "probit",
        LassoModel::Poisson => "Poisson",
        LassoModel::Cox => "Cox",
    };
    format!("{prefix} {m} model")
}

impl Interpreter {
    /// Return the active `LassoState` only when `e(cmd)` matches it (prevents stale state leakage).
    pub(super) fn active_lasso(&self) -> Option<&LassoState> {
        let ls = self.last_lasso.as_ref()?;
        let Some(Cell::String(ecmd)) = self.e_results.get("cmd") else {
            return None;
        };
        if ecmd.eq_ignore_ascii_case(ls.cmd.as_str()) {
            Some(ls)
        } else {
            None
        }
    }

    fn require_active_lasso(&self) -> Result<LassoState, String> {
        if let Some(ls) = self.active_lasso() {
            return Ok(ls.clone());
        }
        if matches!(self.e_results.get("cmd"), Some(Cell::String(_))) {
            Err(rc_err(
                321,
                "requested action not valid after most recent estimation command",
            ))
        } else {
            Err(rc_err(301, "last estimates not found"))
        }
    }

    pub(super) fn build_lasso_inference_regression(
        &self,
        state: &LassoState,
    ) -> Option<FittedRegression> {
        let meta = state.inference.as_ref()?;
        let k = meta.voi_names.len();
        let mkind = match state.cmd.model() {
            LassoModel::Logit => ModelKind::Logit,
            LassoModel::Poisson => ModelKind::Poisson,
            _ => ModelKind::Ols,
        };
        let terms_for_reg: Vec<DesignTerm> = if let Some(ds) = self.dataset.as_ref() {
            meta.voi_specs
                .iter()
                .map(|sp| spec_to_design_term(ds, sp))
                .collect()
        } else {
            Vec::new()
        };
        let dep_col_idx = self
            .dataset
            .as_ref()
            .and_then(|ds| ds.variable_index(&state.depvar))
            .unwrap_or(0);
        let sample_mask = self.e_sample.clone().unwrap_or_else(|| {
            self.dataset
                .as_ref()
                .map(|ds| vec![true; ds.row_count()])
                .unwrap_or_else(|| vec![true; meta.n_obs])
        });
        let vce_enum = match meta.vce_type.as_str() {
            "ols" => crate::regression::VceMode::Ols,
            "oim" => crate::regression::VceMode::Oim,
            "hc2" => crate::regression::VceMode::Hc2,
            "hc3" => crate::regression::VceMode::Hc3,
            "cluster" => {
                crate::regression::VceMode::Cluster(meta.clustvar.clone().unwrap_or_default())
            }
            _ => crate::regression::VceMode::Robust,
        };
        let off_col = self.dataset.as_ref().and_then(|ds| {
            meta.offset_var
                .as_deref()
                .or(meta.exposure_var.as_deref())
                .and_then(|nm| ds.variable_index(nm))
        });
        let ses: Vec<f64> = (0..k).map(|i| meta.e_v[i][i].max(0.0).sqrt()).collect();
        Some(FittedRegression {
            kind: mkind,
            depvar_col: dep_col_idx,
            depvar_name: state.depvar.clone(),
            term_names: meta.voi_names.clone(),
            terms: terms_for_reg,
            coefs: meta.e_b.clone(),
            ses,
            vcov: meta.e_v.clone(),
            noconstant: true,
            sample_mask,
            n_obs: meta.n_obs,
            df_m: meta.wald_df,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: f64::NAN,
            r2_a: f64::NAN,
            rmse: f64::NAN,
            f_stat: Some(meta.wald_chi2),
            ll: None,
            ll_0: None,
            chi2: Some(meta.wald_chi2),
            r2_p: None,
            rank: k,
            vce: vce_enum,
            n_clust: meta.n_clust,
            offset_col: off_col,
            offset_is_log: meta.exposure_var.is_some(),
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        })
    }

    fn store_sub_lasso_eclass(&mut self, state: &LassoState, quiet: bool) {
        let sub = state.main.as_ref().unwrap();
        let (b_mat, v_mat, b_map, se_map) = build_e_b_v_from_sub(sub);
        let sel = sub.selected_entry();
        let title = model_title(state.cmd, sub.model);
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String(state.cmd.as_str().to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(state.cmdline.clone()));
        self.e_results.insert("depvar".to_string(), Cell::String(sub.depvar.clone()));
        self.e_results.insert("model".to_string(), Cell::String(sub.model.as_str().to_string()));
        self.e_results.insert("title".to_string(), Cell::String(title.clone()));
        self.e_results.insert("lasso_selection".to_string(), Cell::String(sub.selection.as_str().to_string()));
        self.e_results.insert("sel_criterion".to_string(), Cell::String(sub.selection_criterion.clone()));
        self.e_results.insert("properties".to_string(), Cell::String("b".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("lasso_p".to_string()));
        self.e_results.insert("marginsnotok".to_string(), Cell::String("_ALL".to_string()));
        if sub.is_elasticnet {
            self.e_results.insert("crossgrid".to_string(), Cell::String(sub.crossgrid.clone()));
        }
        if let Some(pt) = sub.plugin_type {
            self.e_results.insert("plugin_type".to_string(), Cell::String(pt.as_str().to_string()));
        }
        if let Some(ref ov) = sub.offset_var {
            self.e_results.insert("offset".to_string(), Cell::String(ov.clone()));
        } else if let Some(ref ev) = sub.exposure_var {
            self.e_results.insert("offset".to_string(), Cell::String(format!("ln({ev})")));
        }
        if let Some(ref cv) = sub.cluster_var {
            self.e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        self.e_results.insert("N".to_string(), Cell::Number(sub.n_obs as f64));
        if let Some(nc) = sub.n_clust {
            self.e_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        self.e_results.insert("k_allvars".to_string(), Cell::Number((sub.term_names.len() + sub.omitted_names.len()) as f64));
        self.e_results.insert("k_alwaysvars".to_string(), Cell::Number(sub.n_alwaysvars as f64));
        self.e_results.insert("k_nonzero_sel".to_string(), Cell::Number(sel.map(|g| g.n_nonzero).unwrap_or(0) as f64));
        self.e_results.insert("k_nonzero_min".to_string(), Cell::Number(sub.grid.iter().map(|g| g.n_nonzero).min().unwrap_or(0) as f64));
        self.e_results.insert("k_nonzero_max".to_string(), Cell::Number(sub.grid.iter().map(|g| g.n_nonzero).max().unwrap_or(0) as f64));
        self.e_results.insert("n_lambda".to_string(), Cell::Number(sub.grid.len() as f64));
        self.e_results.insert("stop".to_string(), Cell::Number(sub.stop));
        if !sub.grid.is_empty() {
            let dr_min = sub.grid.iter().map(|g| g.dev_ratio).fold(f64::INFINITY, f64::min);
            let dr_max = sub.grid.iter().map(|g| g.dev_ratio).fold(f64::NEG_INFINITY, f64::max);
            let l1_min = sub.grid.iter().map(|g| g.l1_norm_raw).fold(f64::INFINITY, f64::min);
            let l1_max = sub.grid.iter().map(|g| g.l1_norm_raw).fold(f64::NEG_INFINITY, f64::max);
            let l2_min = sub.grid.iter().map(|g| g.l2_norm).fold(f64::INFINITY, f64::min);
            let l2_max = sub.grid.iter().map(|g| g.l2_norm).fold(f64::NEG_INFINITY, f64::max);
            self.e_results.insert("devratio_min".to_string(), Cell::Number(dr_min));
            self.e_results.insert("devratio_max".to_string(), Cell::Number(dr_max));
            self.e_results.insert("L1_min".to_string(), Cell::Number(l1_min));
            self.e_results.insert("L1_max".to_string(), Cell::Number(l1_max));
            self.e_results.insert("L2_min".to_string(), Cell::Number(l2_min));
            self.e_results.insert("L2_max".to_string(), Cell::Number(l2_max));
        }
        self.e_results.insert("alpha_sel".to_string(), Cell::Number(sub.alpha_sel));
        if let Some(ac) = sub.alpha_cv {
            self.e_results.insert("alpha_cv".to_string(), Cell::Number(ac));
        }
        self.e_results.insert("lambda_sel".to_string(), Cell::Number(sel.map(|g| g.display_lambda).unwrap_or(0.0)));
        self.e_results.insert("lambda_gmax".to_string(), Cell::Number(sub.lambda_gmax));
        self.e_results.insert("lambda_gmin".to_string(), Cell::Number(sub.lambda_gmin));
        self.e_results.insert("lambda_last".to_string(), Cell::Number(sub.lambda_last));
        self.e_results.insert("ID_sel".to_string(), Cell::Number(sub.id_sel as f64));
        if let Some(ic) = sub.id_cv {
            self.e_results.insert("ID_cv".to_string(), Cell::Number(ic as f64));
            if let Some(g) = sub.grid.iter().find(|x| x.id == ic) {
                self.e_results.insert("lambda_cv".to_string(), Cell::Number(g.display_lambda));
                self.e_results.insert("k_nonzero_cv".to_string(), Cell::Number(g.n_nonzero as f64));
                if let Some(cvm) = g.cvm {
                    self.e_results.insert("cvm_min".to_string(), Cell::Number(cvm));
                }
            }
        }
        if let Some(is) = sub.id_serule {
            self.e_results.insert("ID_serule".to_string(), Cell::Number(is as f64));
            if let Some(g) = sub.grid.iter().find(|x| x.id == is) {
                self.e_results.insert("lambda_serule".to_string(), Cell::Number(g.display_lambda));
                self.e_results.insert("k_nonzero_serule".to_string(), Cell::Number(g.n_nonzero as f64));
                if let Some(cvm) = g.cvm {
                    self.e_results.insert("cvm_serule".to_string(), Cell::Number(cvm));
                }
            }
        }
        if let Some(ib) = sub.id_bic {
            self.e_results.insert("ID_bic".to_string(), Cell::Number(ib as f64));
            if let Some(g) = sub.grid.iter().find(|x| x.id == ib) {
                self.e_results.insert("lambda_bic".to_string(), Cell::Number(g.display_lambda));
                self.e_results.insert("k_nonzero_bic".to_string(), Cell::Number(g.n_nonzero as f64));
            }
        }
        if sub.n_folds > 0 {
            self.e_results.insert("n_fold".to_string(), Cell::Number(sub.n_folds as f64));
        }
        if sub.selection == SelectionMethod::Adaptive {
            self.e_results.insert("n_steps".to_string(), Cell::Number(sub.n_steps as f64));
        }
        let sel_names = sub.selected_var_names();
        let all_vars_sel = sel_names.join(" ");
        let othervars_sel: Vec<String> = sel_names
            .iter()
            .filter(|nm| !sub.always_names.iter().any(|a| a.eq_ignore_ascii_case(nm)))
            .cloned()
            .collect();
        self.e_results.insert("alwaysvars".to_string(), Cell::String(sub.always_names.join(" ")));
        self.e_results.insert("othervars_sel".to_string(), Cell::String(othervars_sel.join(" ")));
        self.e_results.insert("allvars_sel".to_string(), Cell::String(all_vars_sel.clone()));
        self.e_results.insert("post_sel_vars".to_string(), Cell::String(all_vars_sel));
        self.e_results.insert("allvars".to_string(), Cell::String(sub.term_names.join(" ")));
        if let Some(ds) = self.dataset.as_ref() {
            let mut mask = vec![false; ds.row_count()];
            for &r in &sub.est_rows {
                if r < mask.len() {
                    mask[r] = true;
                }
            }
            self.e_sample = Some(mask);
        }
        if let Some(g) = sel {
            if !sub.term_names.is_empty() {
                let p = sub.term_names.len();
                let b_std = StataMatrix {
                    rows: 1,
                    cols: p,
                    data: g.beta_std.clone(),
                    row_names: vec!["y1".to_string()],
                    col_names: sub.term_names.clone(),
                    row_eqs: vec![String::new()],
                    col_eqs: vec![String::new(); p],
                };
                self.e_matrices.insert("b_standardized".to_string(), b_std);
            }
            if let (Some(ref pb), Some(pi), Some(ref act)) = (
                &g.post_beta_raw,
                g.post_intercept,
                &g.post_active_indices,
            ) {
                let k = b_mat.cols;
                let mut post_data = vec![0.0; k];
                for (pos, &idx) in act.iter().enumerate() {
                    if idx < sub.term_names.len() && idx < k {
                        post_data[idx] = pb[pos];
                    }
                }
                if !sub.noconstant && sub.model != LassoModel::Cox && k > 0 {
                    post_data[k - 1] = pi;
                }
                let b_post = StataMatrix {
                    rows: 1,
                    cols: k,
                    data: post_data,
                    row_names: vec!["y1".to_string()],
                    col_names: b_mat.col_names.clone(),
                    row_eqs: vec![String::new()],
                    col_eqs: vec![String::new(); k],
                };
                self.e_matrices.insert("b_postselection".to_string(), b_post);
            }
        }
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.last_regression = None;
        self.last_capm = None;
        self.last_arima = None;
        self.last_arch = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_choice_model = None;
        self.last_dsge = None;
        self.last_erm = None;
        self.last_lasso = Some(state.clone());

        if !quiet && !self.options.quiet {
            print_sub_lasso_summary(sub, &title);
        }
    }

    fn store_inference_eclass(&mut self, state: &LassoState, eform_override: Option<Option<String>>, quiet: bool) {
        let meta = state.inference.as_ref().unwrap();
        let k = meta.voi_names.len();
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (i, nm) in meta.voi_names.iter().enumerate() {
            let b = meta.e_b[i];
            let se = meta.e_v[i][i].max(0.0).sqrt();
            b_map.insert(nm.clone(), b);
            se_map.insert(nm.clone(), se);
        }
        // Include base level entries as 0.0 in b_map/se_map so display & contrast see them cleanly
        for (i, dnm) in meta.voi_display_names.iter().enumerate() {
            if meta.voi_is_base[i] {
                b_map.insert(dnm.clone(), 0.0);
                se_map.insert(dnm.clone(), 0.0);
            }
        }
        let b_mat = StataMatrix {
            rows: 1,
            cols: k,
            data: meta.e_b.clone(),
            row_names: vec![state.depvar.clone()],
            col_names: meta.voi_names.clone(),
            row_eqs: vec![String::new()],
            col_eqs: vec![String::new(); k],
        };
        let v_mat = StataMatrix {
            rows: k,
            cols: k,
            data: meta.e_v.iter().flatten().copied().collect(),
            row_names: meta.voi_names.clone(),
            col_names: meta.voi_names.clone(),
            row_eqs: vec![String::new(); k],
            col_eqs: vec![String::new(); k],
        };

        // Build r(table) including omitted base levels so column indices match Stata 19
        let eff_eform = eform_override.unwrap_or_else(|| meta.default_eform_label.clone());
        let is_eform = eff_eform.is_some();
        let zcrit = normal_inv_cdf(0.5 + self.level / 200.0);
        let k_disp = meta.voi_display_names.len();
        let mut r_table = StataMatrix::filled(9, k_disp, f64::NAN);
        r_table.row_names = vec![
            "b".into(), "se".into(), "z".into(), "pvalue".into(),
            "ll".into(), "ul".into(), "df".into(), "crit".into(), "eform".into(),
        ];
        r_table.col_names = meta.voi_display_names.clone();
        let mut active_idx = 0usize;
        for di in 0..k_disp {
            if meta.voi_is_base[di] {
                r_table.data[di] = if is_eform { 1.0 } else { 0.0 };
                r_table.data[8 * k_disp + di] = if is_eform { 1.0 } else { 0.0 };
            } else {
                let b = meta.e_b[active_idx];
                let se = meta.e_v[active_idx][active_idx].max(0.0).sqrt();
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                let lo = b - zcrit * se;
                let hi = b + zcrit * se;
                if is_eform {
                    let eb = b.exp();
                    r_table.data[di] = eb;
                    r_table.data[k_disp + di] = eb * se;
                    r_table.data[4 * k_disp + di] = lo.exp();
                    r_table.data[5 * k_disp + di] = hi.exp();
                    r_table.data[8 * k_disp + di] = 1.0;
                } else {
                    r_table.data[di] = b;
                    r_table.data[k_disp + di] = se;
                    r_table.data[4 * k_disp + di] = lo;
                    r_table.data[5 * k_disp + di] = hi;
                    r_table.data[8 * k_disp + di] = 0.0;
                }
                r_table.data[2 * k_disp + di] = z;
                r_table.data[3 * k_disp + di] = p;
                r_table.data[7 * k_disp + di] = zcrit;
                active_idx += 1;
            }
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("table".to_string(), r_table);

        self.e_results.clear();
        self.e_matrices.clear();
        let header = match state.cmd {
            LassoCmdKind::Dsregress => ("Double-selection", "linear model"),
            LassoCmdKind::Dslogit => ("Double-selection", "logit model"),
            LassoCmdKind::Dspoisson => ("Double-selection", "Poisson model"),
            LassoCmdKind::Poregress => ("Partialing-out", "linear model"),
            LassoCmdKind::Pologit => ("Partialing-out", "logit model"),
            LassoCmdKind::Popoisson => ("Partialing-out", "Poisson model"),
            LassoCmdKind::Poivregress => ("Partialing-out IV", "linear model"),
            LassoCmdKind::Xporegress => ("Cross-fit partialing-out", "linear model"),
            LassoCmdKind::Xpologit => ("Cross-fit partialing-out", "logit model"),
            LassoCmdKind::Xpopoisson => ("Cross-fit partialing-out", "Poisson model"),
            LassoCmdKind::Xpoivregress => ("Cross-fit partialing-out IV", "linear model"),
            _ => ("Lasso", "model"),
        };
        self.e_results.insert("cmd".to_string(), Cell::String(state.cmd.as_str().to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(state.cmdline.clone()));
        self.e_results.insert("depvar".to_string(), Cell::String(state.depvar.clone()));
        self.e_results.insert("model".to_string(), Cell::String(state.cmd.model().as_str().to_string()));
        self.e_results.insert("title".to_string(), Cell::String(format!("{} {}", header.0, header.1)));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("lasso_p".to_string()));
        self.e_results.insert("select_cmd".to_string(), Cell::String("lassoselect".to_string()));
        self.e_results.insert("marginsnotok".to_string(), Cell::String("_ALL".to_string()));
        self.e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        self.e_results.insert("vce".to_string(), Cell::String(meta.vce_type.clone()));
        self.e_results.insert("vcetype".to_string(), Cell::String(meta.vcetype_label.clone()));
        self.e_results.insert("controls".to_string(), Cell::String(meta.controls_names.join(" ")));
        self.e_results.insert("controls_sel".to_string(), Cell::String(meta.controls_sel_names.join(" ")));
        self.e_results.insert("varsofinterest".to_string(), Cell::String(meta.varsofinterest.join(" ")));
        if state.cmd.is_iv() {
            self.e_results.insert("exog".to_string(), Cell::String(meta.exog_vars.join(" ")));
        }
        if !meta.endog_vars.is_empty() {
            self.e_results.insert("endog".to_string(), Cell::String(meta.endog_vars.join(" ")));
            self.e_results.insert("inst".to_string(), Cell::String(meta.inst_names.join(" ")));
            self.e_results.insert("inst_sel".to_string(), Cell::String(meta.inst_sel_names.join(" ")));
            self.e_results.insert("k_inst".to_string(), Cell::Number(meta.k_inst as f64));
            self.e_results.insert("k_inst_sel".to_string(), Cell::Number(meta.k_inst_sel as f64));
        }
        if let Some(ref ov) = meta.offset_var {
            self.e_results.insert("offset".to_string(), Cell::String(ov.clone()));
        } else if let Some(ref ev) = meta.exposure_var {
            self.e_results.insert("offset".to_string(), Cell::String(format!("ln({ev})")));
        }
        if let Some(ref cv) = meta.clustvar {
            self.e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        let mut lasso_depvars: Vec<String> = Vec::new();
        for s in &state.sub_lassos {
            if !lasso_depvars.contains(&s.label) {
                lasso_depvars.push(s.label.clone());
            }
        }
        self.e_results.insert("lasso_depvars".to_string(), Cell::String(lasso_depvars.join(" ")));
        self.e_results.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        if let Some(nc) = meta.n_clust {
            self.e_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        self.e_results.insert("k_varsofinterest".to_string(), Cell::Number(k as f64));
        self.e_results.insert("k_controls".to_string(), Cell::Number(meta.k_controls as f64));
        self.e_results.insert("k_controls_sel".to_string(), Cell::Number(meta.k_controls_sel as f64));
        if state.cmd.is_xpo() {
            self.e_results.insert("n_xfolds".to_string(), Cell::Number(meta.k_folds as f64));
            self.e_results.insert("n_resample".to_string(), Cell::Number(meta.k_resample as f64));
            self.e_results.insert("technique".to_string(), Cell::String(meta.technique.clone()));
        }
        self.e_results.insert("df".to_string(), Cell::Number(meta.wald_df as f64));
        self.e_results.insert("rank".to_string(), Cell::Number(k as f64));
        self.e_results.insert("chi2".to_string(), Cell::Number(meta.wald_chi2));
        self.e_results.insert("p".to_string(), Cell::Number(meta.wald_p));

        if let Some(ds) = self.dataset.as_ref() {
            let mut mask = vec![false; ds.row_count()];
            for &r in &meta.est_rows {
                if r < mask.len() {
                    mask[r] = true;
                }
            }
            self.e_sample = Some(mask);
        }
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        self.last_regression = self.build_lasso_inference_regression(state);
        self.last_capm = None;
        self.last_arima = None;
        self.last_arch = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_choice_model = None;
        self.last_dsge = None;
        self.last_erm = None;
        self.last_lasso = Some(state.clone());

        if !quiet && !self.options.quiet {
            println!(
                "{:<44} Number of obs                = {:>8}",
                header.0,
                format_int(meta.n_obs)
            );
            println!(
                "{:<44} Number of controls           = {:>8}",
                header.1,
                format_int(meta.k_controls)
            );
            if cmd_is_iv(state.cmd) {
                println!(
                    "{:<44} Number of instruments        = {:>8}",
                    "",
                    format_int(meta.k_inst)
                );
            }
            println!(
                "{:<44} Number of selected controls  = {:>8}",
                "",
                format_int(meta.k_controls_sel)
            );
            if cmd_is_iv(state.cmd) {
                println!(
                    "{:<44} Number of selected inst.     = {:>8}",
                    "",
                    format_int(meta.k_inst_sel)
                );
            }
            if state.cmd.is_xpo() {
                println!(
                    "{:<44} Number of folds in cross-fit = {:>8}",
                    "", meta.k_folds
                );
                println!(
                    "{:<44} Number of resamples          = {:>8}",
                    "", meta.k_resample
                );
            }
            println!(
                "{:<44} Wald chi2({})                 = {:>8.2}",
                "", meta.wald_df, meta.wald_chi2
            );
            println!(
                "{:<44} Prob > chi2                  = {:>8.4}",
                "", meta.wald_p
            );
            println!();
            let eff_hdr = eff_eform.as_deref().unwrap_or("Coefficient");
            println!("------------------------------------------------------------------------------");
            println!("{:>13} {:>12} {:>11} {:>8} {:>7}   [{}% conf. interval]", "", meta.vcetype_label, "", "", "", coef_table::fmt_level(self.level));
            println!(
                "{:>13} | {:>11} {:>11} {:>7} {:>6} {:>11} {:>11}",
                abbreviate(&state.depvar, 12),
                eff_hdr,
                "std. err.",
                "z",
                "P>|z|",
                "",
                ""
            );
            println!("--------------+---------------------------------------------------------------");
            let mut active_idx = 0usize;
            for (di, dnm) in meta.voi_display_names.iter().enumerate() {
                if meta.voi_is_base[di] {
                    let base_val = if is_eform { "1" } else { "0" };
                    println!(
                        "{:>13} | {:>11}  (base)",
                        abbreviate(dnm, 12),
                        base_val
                    );
                } else {
                    let b = meta.e_b[active_idx];
                    let se = meta.e_v[active_idx][active_idx].max(0.0).sqrt();
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    let lo = b - zcrit * se;
                    let hi = b + zcrit * se;
                    let (bd, sed, lod, hid) = if is_eform {
                        let eb = b.exp();
                        (eb, eb * se, lo.exp(), hi.exp())
                    } else {
                        (b, se, lo, hi)
                    };
                    println!(
                        "{:>13} | {:>11} {:>11} {:>7.2} {:>6.3} {:>11} {:>11}",
                        abbreviate(dnm, 12),
                        coef_table::fmt_g(bd, 8),
                        coef_table::fmt_g(sed, 8),
                        z,
                        p,
                        coef_table::fmt_g(lod, 8),
                        coef_table::fmt_g(hid, 8)
                    );
                    active_idx += 1;
                }
            }
            println!("------------------------------------------------------------------------------");
            if !meta.endog_vars.is_empty() {
                println!("Endogenous: {}", meta.endog_vars.join(" "));
            }
            println!("Note: Chi-squared test is a Wald test of the coefficients of the variables");
            println!("      of interest jointly equal to zero. Lassos select controls for model");
            println!("      estimation. Type lassoinfo to see number of selected variables in each");
            println!("      lasso.");
        }
    }

    /// Execute `lasso`, `elasticnet`, or `sqrtlasso` (including bare replay).
    pub(super) fn exec_lasso_cmd(
        &mut self,
        cmd: LassoCmdKind,
        raw_cmdline: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() || trimmed.starts_with(',') {
            let state = self.require_active_lasso()?;
            if state.cmd != cmd {
                return Err(rc_err(
                    321,
                    "requested action not valid after most recent estimation command",
                ));
            }
            if !quiet && !self.options.quiet {
                if let Some(ref sub) = state.main {
                    print_sub_lasso_summary(sub, &model_title(state.cmd, sub.model));
                }
            }
            return Ok(());
        }

        let (main_part, opts_part) = split_comma(trimmed);
        let (spec_str, qualifiers) = split_qualifiers(main_part)?;
        let raw_tokens = split_top_level_tokens(&spec_str);
        let (tokens, weight_spec) = parse_lasso_weight(&raw_tokens)?;
        if tokens.is_empty() {
            return Err(rc_err(198, format!("{} requires a model specification", cmd.as_str())));
        }

        let (model, depvar, rhs_tokens) = match cmd {
            LassoCmdKind::Sqrtlasso => {
                if tokens.len() < 2 {
                    return Err(rc_err(198, "sqrtlasso requires depvar and covariates"));
                }
                (LassoModel::Linear, tokens[0].clone(), tokens[1..].to_vec())
            }
            LassoCmdKind::Lasso | LassoCmdKind::Elasticnet => {
                let m = match tokens[0].to_ascii_lowercase().as_str() {
                    "linear" | "lin" => LassoModel::Linear,
                    "logit" | "log" => LassoModel::Logit,
                    "probit" | "prob" => LassoModel::Probit,
                    "poisson" | "pois" => LassoModel::Poisson,
                    "cox" => LassoModel::Cox,
                    other => {
                        return Err(rc_err(
                            198,
                            format!("{} model '{other}' not supported", cmd.as_str()),
                        ))
                    }
                };
                if m == LassoModel::Cox {
                    if tokens.len() < 2 {
                        return Err(rc_err(198, "lasso cox requires covariates"));
                    }
                    (m, "_t".to_string(), tokens[1..].to_vec())
                } else {
                    if tokens.len() < 3 {
                        return Err(rc_err(198, format!("{} {other_m} requires depvar and covariates", cmd.as_str(), other_m = m.as_str())));
                    }
                    (m, tokens[1].clone(), tokens[2..].to_vec())
                }
            }
            _ => unreachable!(),
        };

        let mut cfg = LassoFitConfig::default_for(
            model,
            cmd == LassoCmdKind::Sqrtlasso,
            cmd == LassoCmdKind::Elasticnet,
        );
        let mut penaltywt_name: Option<String> = None;
        for opt in split_option_tokens(opts_part) {
            if let Some(v) = parse_paren_option(&opt, &["penaltywt", "penwt"]) {
                penaltywt_name = Some(v.trim().to_string());
            } else if !parse_lasso_common_opt(&opt, &mut cfg)? {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if cfg.offset_var.is_some() && cfg.exposure_var.is_some() {
            return Err(rc_err(198, "offset() and exposure() may not be combined"));
        }
        if model == LassoModel::Cox {
            if weight_spec.is_some() {
                return Err(rc_err(101, "weights not allowed with lasso cox"));
            }
            if cfg.noconstant {
                return Err(rc_err(198, "option noconstant not allowed with lasso cox"));
            }
            if cfg.cluster_var.is_some() {
                return Err(rc_err(198, "option cluster() not allowed with lasso cox"));
            }
            if cfg.selection == SelectionMethod::Plugin {
                return Err(rc_err(198, "selection(plugin) not allowed with lasso cox"));
            }
        }
        if model == LassoModel::Probit && cfg.selection == SelectionMethod::Plugin {
            return Err(rc_err(198, "selection(plugin) not allowed with lasso probit"));
        }
        if cmd == LassoCmdKind::Elasticnet
            && matches!(cfg.selection, SelectionMethod::Plugin | SelectionMethod::Adaptive)
        {
            return Err(rc_err(
                198,
                format!("selection({}) not allowed with elasticnet", cfg.selection.as_str()),
            ));
        }
        if cmd == LassoCmdKind::Sqrtlasso && cfg.selection == SelectionMethod::Adaptive {
            return Err(rc_err(
                198,
                "selection(adaptive) not allowed with sqrtlasso",
            ));
        }
        if let Some((ref wt, _)) = weight_spec {
            if wt == "fweight"
                && matches!(cfg.selection, SelectionMethod::Cv | SelectionMethod::Adaptive)
            {
                return Err(rc_err(
                    101,
                    "fweight not allowed with cv or adaptive selection",
                ));
            }
        }
        let penaltywt_mat = if let Some(ref mname) = penaltywt_name {
            Some(
                self.matrices
                    .get(mname)
                    .cloned()
                    .ok_or_else(|| rc_err(111, format!("matrix {mname} not found")))?,
            )
        } else {
            None
        };

        let (always_tokens, other_tokens) = split_always_and_other(&rhs_tokens)?;

        let seed = cfg.rseed.unwrap_or_else(|| self.rng_state.borrow_mut().next_u64());
        let mut rng = Mt64::new(seed);

        let sub = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut candidate_rows: Vec<usize> = (0..ds.row_count()).filter(|&r| mask[r]).collect();

            // Verify Cox stset columns exist
            let (t_col, t0_col, d_col) = if model == LassoModel::Cox {
                let tc = ds.variable_index("_t").ok_or_else(|| rc_err(119, "data not st; run stset first"))?;
                let dc = ds.variable_index("_d").ok_or_else(|| rc_err(119, "data not st; run stset first"))?;
                let t0c = ds.variable_index("_t0");
                (Some(tc), t0c, Some(dc))
            } else {
                (None, None, None)
            };
            let dep_col = if model == LassoModel::Cox {
                None
            } else {
                Some(ds.column_index(&depvar)?)
            };
            let off_col = cfg.offset_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
            let exp_col = cfg.exposure_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
            let w_col = weight_spec.as_ref().map(|(_, v)| ds.column_index(v)).transpose()?;
            let cl_col = cfg.cluster_var.as_deref().map(|v| ds.column_index(v)).transpose()?;

            let (always_names, always_terms) =
                expand_rhs_design_all_levels(ds, &always_tokens, &candidate_rows)?;
            let (other_names, other_terms) =
                expand_rhs_design_all_levels(ds, &other_tokens, &candidate_rows)?;
            let always_specs: Vec<LassoTermSpec> = always_terms
                .iter()
                .map(|t| LassoTermSpec::from_design_term(ds, t))
                .collect();
            let other_specs: Vec<LassoTermSpec> = other_terms
                .iter()
                .map(|t| LassoTermSpec::from_design_term(ds, t))
                .collect();

            // Listwise deletion across depvar, alwaysvars, othervars, offset/exposure, weights, cluster, cox vars
            candidate_rows.retain(|&r| {
                if let Some(dc) = dep_col {
                    if ds.rows[r][dc].as_number().is_none() {
                        return false;
                    }
                }
                if let Some(tc) = t_col {
                    if ds.rows[r][tc].as_number().is_none() {
                        return false;
                    }
                }
                if let Some(dc) = d_col {
                    if ds.rows[r][dc].as_number().is_none() {
                        return false;
                    }
                }
                if let Some(oc) = off_col {
                    if ds.rows[r][oc].as_number().is_none() {
                        return false;
                    }
                }
                if let Some(ec) = exp_col {
                    match ds.rows[r][ec].as_number() {
                        Some(v) if v > 0.0 => {}
                        _ => return false,
                    }
                }
                if let Some(wc) = w_col {
                    match ds.rows[r][wc].as_number() {
                        Some(v) if v > 0.0 => {}
                        _ => return false,
                    }
                }
                if let Some(cc) = cl_col {
                    if ds.rows[r][cc].is_missing() {
                        return false;
                    }
                }
                for t in &always_specs {
                    if t.eval_on_dataset(ds, r).is_none() {
                        return false;
                    }
                }
                for t in &other_specs {
                    if t.eval_on_dataset(ds, r).is_none() {
                        return false;
                    }
                }
                true
            });

            if candidate_rows.len() < 2 {
                return Err(rc_err(2000, "no observations"));
            }

            let y: Vec<f64> = if model == LassoModel::Cox {
                vec![0.0; candidate_rows.len()]
            } else {
                let dc = dep_col.unwrap();
                candidate_rows.iter().map(|&r| ds.rows[r][dc].as_number().unwrap()).collect()
            };
            let offset: Vec<f64> = if let Some(oc) = off_col {
                candidate_rows.iter().map(|&r| ds.rows[r][oc].as_number().unwrap()).collect()
            } else if let Some(ec) = exp_col {
                candidate_rows.iter().map(|&r| ds.rows[r][ec].as_number().unwrap().ln()).collect()
            } else {
                vec![0.0; candidate_rows.len()]
            };
            let raw_w: Option<Vec<f64>> = w_col.map(|wc| {
                candidate_rows.iter().map(|&r| ds.rows[r][wc].as_number().unwrap()).collect()
            });
            if weight_spec.as_ref().is_some_and(|(wt, _)| wt == "fweight") {
                if let Some(ref rw) = raw_w {
                    if rw
                        .iter()
                        .any(|&v| !v.is_finite() || v < 1.0 || (v - v.round()).abs() > 1e-8)
                    {
                        return Err(rc_err(401, "frequency weights must be positive integers"));
                    }
                }
            }
            if let Some(ref pmat) = penaltywt_mat {
                if pmat.rows != 1 && pmat.cols != 1 {
                    return Err(rc_err(503, "penaltywt() must be a vector"));
                }
                if pmat.data.len() != other_names.len() {
                    return Err(rc_err(503, "conformability error"));
                }
                if pmat.data.iter().any(|&v| !v.is_finite() || v < 0.0) {
                    return Err(rc_err(198, "penaltywt() values must be nonnegative"));
                }
                cfg.penalty_wt = Some(pmat.data.clone());
            }
            let (cluster_ids, n_clust) = if let Some(ref cv) = cfg.cluster_var {
                let (cids, nc) = parse_cluster_ids(ds, &candidate_rows, cv)?;
                (Some(cids), Some(nc))
            } else {
                (None, None)
            };
            let cox_vecs = if model == LassoModel::Cox {
                let tc = t_col.unwrap();
                let dc = d_col.unwrap();
                let t: Vec<f64> = candidate_rows.iter().map(|&r| ds.rows[r][tc].as_number().unwrap()).collect();
                let d: Vec<f64> = candidate_rows.iter().map(|&r| ds.rows[r][dc].as_number().unwrap()).collect();
                let t0: Vec<f64> = match t0_col {
                    Some(c) => candidate_rows.iter().map(|&r| ds.rows[r][c].as_number().unwrap_or(0.0)).collect(),
                    None => vec![0.0; candidate_rows.len()],
                };
                Some((t, t0, d))
            } else {
                None
            };
            let always_cols: Vec<Vec<f64>> = always_specs
                .iter()
                .map(|sp| candidate_rows.iter().map(|&r| sp.eval_on_dataset(ds, r).unwrap()).collect())
                .collect();
            let other_cols: Vec<Vec<f64>> = other_specs
                .iter()
                .map(|sp| candidate_rows.iter().map(|&r| sp.eval_on_dataset(ds, r).unwrap()).collect())
                .collect();
            let fit_n_rows = ds.row_count();
            let fit_depvar_checksum = dataset_depvar_checksum(ds, &depvar, &candidate_rows);

            fit_sub_lasso(
                depvar.clone(),
                depvar.clone(),
                always_names,
                always_specs,
                always_cols,
                other_names,
                other_specs,
                other_cols,
                &y,
                &offset,
                raw_w.as_deref(),
                weight_spec.as_ref().map(|(_, v)| v.clone()),
                weight_spec.as_ref().map(|(t, _)| t.clone()),
                cluster_ids.as_deref(),
                n_clust,
                cox_vecs.as_ref().map(|(t, t0, d)| (t.as_slice(), t0.as_slice(), d.as_slice())),
                candidate_rows,
                &cfg,
                &mut rng,
                None,
                None,
                !quiet && !self.options.quiet && !cfg.nolog,
                fit_n_rows,
                fit_depvar_checksum,
            )?
        };

        let state = LassoState {
            cmd,
            cmdline: raw_cmdline.to_string(),
            depvar,
            main: Some(sub),
            sub_lassos: Vec::new(),
            inference: None,
        };
        self.store_sub_lasso_eclass(&state, quiet);
        Ok(())
    }

    /// Execute any of the 11 inferential commands (`ds*`, `po*`, `xpo*`), replay, or `reestimate`.
    pub(super) fn exec_lasso_inference(
        &mut self,
        cmd: LassoCmdKind,
        raw_cmdline: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let trimmed = rest.trim();
        let (main_part, opts_part) = split_comma(trimmed);

        // Handle bare replay (`dslogit, coef`) and `, reestimate`
        if main_part.trim().is_empty() {
            let mut reestimate = false;
            let mut eform_override: Option<Option<String>> = None;
            for opt in split_option_tokens(opts_part) {
                let low = opt.to_ascii_lowercase();
                if low == "reestimate" || low == "reest" {
                    reestimate = true;
                } else if low == "coef" {
                    eform_override = Some(None);
                } else if low == "or" {
                    eform_override = Some(Some("Odds ratio".to_string()));
                } else if low == "irr" {
                    eform_override = Some(Some("IRR".to_string()));
                } else if low == "baselevels" || low == "base" || low == "nolog" || low == "log" {
                } else {
                    return Err(rc_err(198, format!("option {opt} not allowed on replay")));
                }
            }
            let mut state = self.require_active_lasso()?;
            if state.cmd != cmd {
                return Err(rc_err(
                    321,
                    "requested action not valid after most recent estimation command",
                ));
            }
            if reestimate {
                let mut meta = state
                    .inference
                    .clone()
                    .ok_or_else(|| rc_err(301, "no inferential lasso estimates active"))?;
                let existing = state.sub_lassos.clone();
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let cid_rows = if meta.lasso_rows.is_empty() {
                    &meta.est_rows
                } else {
                    &meta.lasso_rows
                };
                if cid_rows.iter().any(|&r| r >= ds.row_count())
                    || meta.base_rows.iter().any(|&r| r >= ds.row_count())
                    || (meta.fit_n_rows > 0
                        && (ds.row_count() != meta.fit_n_rows
                            || dataset_depvar_checksum(ds, &state.depvar, cid_rows)
                                != meta.fit_depvar_checksum))
                {
                    return Err(rc_err(
                        498,
                        "cannot reestimate because estimation dataset has changed",
                    ));
                }
                let cids = if let Some(ref cv) = meta.clustvar {
                    Some(parse_cluster_ids(ds, cid_rows, cv)?.0)
                } else {
                    None
                };
                let mut rng = Mt64::new(meta.rseed.unwrap_or(12345));
                state = run_inference(
                    state.cmd,
                    state.cmdline.clone(),
                    state.depvar.clone(),
                    ds,
                    &mut meta,
                    cids.as_deref(),
                    &mut rng,
                    Some(existing),
                )?;
            }
            self.store_inference_eclass(&state, eform_override, quiet);
            return Ok(());
        }

        let (spec_str, qualifiers) = split_qualifiers(main_part)?;
        let raw_tokens = split_top_level_tokens(&spec_str);
        if raw_tokens.len() < 2 {
            return Err(rc_err(198, format!("{} requires depvar and varsofinterest", cmd.as_str())));
        }
        let depvar = raw_tokens[0].clone();
        let model = cmd.model();

        // Split exovars and `(endovars = instruments)` for poivregress/xpoivregress
        let mut exog_tokens = Vec::new();
        let mut endog_tokens = Vec::new();
        let mut inst_tokens = Vec::new();
        if cmd.is_iv() {
            for tok in &raw_tokens[1..] {
                if tok.starts_with('(') && tok.ends_with(')') {
                    let inner = &tok[1..tok.len() - 1];
                    let (lhs, rhs) = inner
                        .split_once('=')
                        .ok_or_else(|| rc_err(198, "invalid endogenous syntax; expected (endog = instruments)"))?;
                    endog_tokens.extend(split_top_level_tokens(lhs));
                    inst_tokens.extend(split_top_level_tokens(rhs));
                } else {
                    exog_tokens.push(tok.clone());
                }
            }
            if endog_tokens.is_empty() || inst_tokens.is_empty() {
                return Err(rc_err(198, format!("{} requires (endog = instruments)", cmd.as_str())));
            }
        } else {
            exog_tokens = raw_tokens[1..].to_vec();
        }

        let mut global_cfg = LassoFitConfig::default_inference_for(model);
        global_cfg.nolog = false;
        let mut per_var_cfgs: Vec<(String, LassoFitConfig)> = Vec::new();
        let mut controls_raw_str = String::new();
        let mut has_controls_opt = false;
        let mut vce_type = "robust".to_string();
        let mut vcetype_label = "Robust".to_string();
        let mut clustvar: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut exposure_var: Option<String> = None;
        let mut semi = false;
        let mut missingok = false;
        let mut technique = "dml2".to_string();
        let mut k_folds = 10usize;
        let mut k_resample = 1usize;
        let mut rseed: Option<u64> = None;
        let mut eform_override: Option<Option<String>> = None;
        let mut global_sqrt = false;

        for opt in split_option_tokens(opts_part) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "semi" => semi = true,
                "missingok" => missingok = true,
                "sqrtlasso" => global_sqrt = true,
                "coef" => eform_override = Some(None),
                "or" => eform_override = Some(Some("Odds ratio".to_string())),
                "irr" => eform_override = Some(Some("IRR".to_string())),
                "baselevels" | "base" | "nolog" | "log" | "reestimate" => {
                    if low == "nolog" {
                        global_cfg.nolog = true;
                    }
                }
                _ => {
                    if let Some(inner) = parse_paren_option(&opt, &["controls", "control", "ctrl"]) {
                        controls_raw_str = inner;
                        has_controls_opt = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["selection", "sel"]) {
                        parse_selection_spec(&inner, &mut global_cfg)?;
                    } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                        let toks = split_names(&inner);
                        let kind = toks.first().map(|s| s.to_ascii_lowercase()).unwrap_or_default();
                        match kind.as_str() {
                            "robust" | "rob" => {
                                vce_type = "robust".to_string();
                                vcetype_label = "Robust".to_string();
                            }
                            "ols" | "unadjusted" => {
                                vce_type = "ols".to_string();
                                vcetype_label = "".to_string();
                            }
                            "oim" => {
                                vce_type = "oim".to_string();
                                vcetype_label = "OIM".to_string();
                            }
                            "hc2" => {
                                vce_type = "hc2".to_string();
                                vcetype_label = "HC2".to_string();
                            }
                            "hc3" => {
                                vce_type = "hc3".to_string();
                                vcetype_label = "HC3".to_string();
                            }
                            "cluster" | "clust" | "cl" => {
                                let cv = toks
                                    .get(1)
                                    .ok_or_else(|| rc_err(198, "vce(cluster) requires a variable name"))?;
                                vce_type = "cluster".to_string();
                                vcetype_label = "Robust".to_string();
                                clustvar = Some(cv.clone());
                            }
                            other => return Err(rc_err(198, format!("invalid vce({other})"))),
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["xfolds", "xfold"]) {
                        let kf: usize = inner
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid xfolds({inner})")))?;
                        if kf < 2 {
                            return Err(rc_err(198, "xfolds() must be >= 2"));
                        }
                        k_folds = kf;
                    } else if let Some(inner) = parse_paren_option(&opt, &["resample", "res"]) {
                        let nr: usize = inner
                            .trim()
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid resample({inner})")))?;
                        if nr < 1 {
                            return Err(rc_err(198, "resample() must be >= 1"));
                        }
                        k_resample = nr;
                    } else if low == "resample" {
                        k_resample = 10;
                    } else if let Some(inner) = parse_paren_option(&opt, &["technique", "tech"]) {
                        let tl = inner.trim().to_ascii_lowercase();
                        if tl != "dml1" && tl != "dml2" {
                            return Err(rc_err(198, format!("invalid technique({inner})")));
                        }
                        technique = tl;
                    } else if let Some(inner) = parse_paren_option(&opt, &["rseed"]) {
                        rseed = Some(
                            inner
                                .trim()
                                .parse()
                                .map_err(|_| rc_err(198, format!("invalid rseed({inner})")))?,
                        );
                    } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                        offset_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                        exposure_var = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["lasso", "sqrtlasso"]) {
                        let is_sq = low.starts_with("sqrtlasso");
                        let (vars_s, sub_opts) = split_comma(&inner);
                        let varlist = split_names(vars_s);
                        let mut pcfg = global_cfg.clone();
                        pcfg.is_sqrtlasso = is_sq;
                        pcfg.nolog = true;
                        for so in split_option_tokens(sub_opts) {
                            if !parse_lasso_common_opt(&so, &mut pcfg)? {
                                return Err(rc_err(198, format!("invalid lasso() option: {so}")));
                            }
                        }
                        for v in varlist {
                            if is_sq
                                && matches!(model, LassoModel::Logit | LassoModel::Poisson)
                                && (v.eq_ignore_ascii_case(&depvar) || v == "*" || v.eq_ignore_ascii_case("all"))
                            {
                                return Err(rc_err(
                                    198,
                                    "sqrtlasso() cannot be specified for depvar in logit/poisson models",
                                ));
                            }
                            per_var_cfgs.push((v, pcfg.clone()));
                        }
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
            }
        }

        if !has_controls_opt || controls_raw_str.trim().is_empty() {
            return Err(rc_err(198, "option controls() required"));
        }
        if offset_var.is_some() && exposure_var.is_some() {
            return Err(rc_err(198, "offset() and exposure() may not be combined"));
        }
        if global_sqrt && !matches!(model, LassoModel::Logit | LassoModel::Poisson) {
            global_cfg.is_sqrtlasso = true;
        }
        for (_, pcfg) in &per_var_cfgs {
            if pcfg.is_sqrtlasso && pcfg.selection == SelectionMethod::Adaptive {
                return Err(rc_err(
                    198,
                    "selection(adaptive) not allowed with sqrtlasso",
                ));
            }
        }
        if global_cfg.is_sqrtlasso && global_cfg.selection == SelectionMethod::Adaptive {
            return Err(rc_err(
                198,
                "selection(adaptive) not allowed with sqrtlasso",
            ));
        }

        let controls_raw_tokens = split_top_level_tokens(&controls_raw_str);
        let (ctrl_always_tok, ctrl_other_tok) = split_always_and_other(&controls_raw_tokens)?;
        let default_eform = match cmd {
            LassoCmdKind::Dslogit | LassoCmdKind::Pologit | LassoCmdKind::Xpologit => {
                Some("Odds ratio".to_string())
            }
            LassoCmdKind::Dspoisson | LassoCmdKind::Popoisson | LassoCmdKind::Xpopoisson => {
                Some("IRR".to_string())
            }
            _ => None,
        };

        let (mut meta, cluster_ids) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let rows: Vec<usize> = (0..ds.row_count()).filter(|&r| mask[r]).collect();

            let (ctrl_a_names, ctrl_a_terms) = expand_rhs_design_all_levels(ds, &ctrl_always_tok, &rows)?;
            let (ctrl_o_names, ctrl_o_terms) =
                expand_rhs_design_all_levels(ds, &ctrl_other_tok, &rows)?;
            let (inst_names, inst_terms) = expand_rhs_design_all_levels(ds, &inst_tokens, &rows)?;

            let (exog_names, exog_terms) = expand_rhs_design(ds, &exog_tokens, &rows)?;
            let (endog_names, endog_terms) = expand_rhs_design(ds, &endog_tokens, &rows)?;

            // Apply global `sqrtlasso` on logit/poisson to expanded VOI labels, and validate `lasso()`/`sqrtlasso()` targets.
            if global_sqrt && matches!(model, LassoModel::Logit | LassoModel::Poisson) {
                for nm in exog_names.iter().chain(endog_names.iter()) {
                    let mut pcfg = global_cfg.clone();
                    pcfg.is_sqrtlasso = true;
                    per_var_cfgs.push((voi_sublasso_label(nm), pcfg));
                }
            }
            let mut valid_targets: Vec<(String, String)> = vec![(depvar.clone(), depvar.clone())];
            for nm in &exog_names {
                let lbl = voi_sublasso_label(nm);
                if cmd.is_iv() {
                    valid_targets.push((format!("pred({lbl})"), nm.clone()));
                } else {
                    valid_targets.push((lbl, nm.clone()));
                }
            }
            for nm in &endog_names {
                let lbl = voi_sublasso_label(nm);
                valid_targets.push((lbl.clone(), nm.clone()));
                valid_targets.push((format!("pred({lbl})"), format!("pred({lbl})")));
            }
            for (pat, _) in &per_var_cfgs {
                if !valid_targets
                    .iter()
                    .any(|(lbl, raw)| pattern_specificity(pat, lbl, raw).is_some())
                {
                    return Err(rc_err(111, format!("variable {pat} not found in model")));
                }
            }

            let mut voi_names = Vec::new();
            let mut voi_terms = Vec::new();
            for (nm, tm) in exog_names.iter().zip(exog_terms.iter()) {
                voi_names.push(nm.clone());
                voi_terms.push(tm.clone());
            }
            for (nm, tm) in endog_names.iter().zip(endog_terms.iter()) {
                voi_names.push(nm.clone());
                voi_terms.push(tm.clone());
            }
            let (voi_display_names, voi_is_base) =
                build_voi_display_entries(ds, &voi_names, &exog_tokens, &endog_tokens, &rows)?;

            let mut controls_names = ctrl_a_names;
            let controls_always_count = controls_names.len();
            controls_names.extend(ctrl_o_names);
            let mut controls_terms = ctrl_a_terms;
            controls_terms.extend(ctrl_o_terms);

            let controls_specs: Vec<LassoTermSpec> = controls_terms
                .iter()
                .map(|t| LassoTermSpec::from_design_term(ds, t))
                .collect();
            let inst_specs: Vec<LassoTermSpec> = inst_terms
                .iter()
                .map(|t| LassoTermSpec::from_design_term(ds, t))
                .collect();
            let voi_specs: Vec<LassoTermSpec> = voi_terms
                .iter()
                .map(|t| LassoTermSpec::from_design_term(ds, t))
                .collect();

            let dep_col = ds.column_index(&depvar)?;
            let off_col = offset_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
            let exp_col = exposure_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
            let cl_col = clustvar.as_deref().map(|v| ds.column_index(v)).transpose()?;

            let mut base_rows = rows;
            base_rows.retain(|&r| {
                if ds.rows[r][dep_col].as_number().is_none() {
                    return false;
                }
                if let Some(oc) = off_col {
                    if ds.rows[r][oc].as_number().is_none() {
                        return false;
                    }
                }
                if let Some(ec) = exp_col {
                    match ds.rows[r][ec].as_number() {
                        Some(v) if v > 0.0 => {}
                        _ => return false,
                    }
                }
                if let Some(cc) = cl_col {
                    if ds.rows[r][cc].is_missing() {
                        return false;
                    }
                }
                for sp in &voi_specs {
                    if sp.eval_on_dataset(ds, r).is_none() {
                        return false;
                    }
                }
                for sp in &controls_specs[..controls_always_count] {
                    if sp.eval_on_dataset(ds, r).is_none() {
                        return false;
                    }
                }
                true
            });
            let mut lasso_rows = base_rows.clone();
            lasso_rows.retain(|&r| {
                for sp in &controls_specs[controls_always_count..] {
                    if sp.eval_on_dataset(ds, r).is_none() {
                        return false;
                    }
                }
                for sp in &inst_specs {
                    if sp.eval_on_dataset(ds, r).is_none() {
                        return false;
                    }
                }
                true
            });

            let (cids, n_clust) = if let Some(ref cv) = clustvar {
                let (c, nc) = parse_cluster_ids(ds, &lasso_rows, cv)?;
                (Some(c), Some(nc))
            } else {
                (None, None)
            };

            let fit_n_rows = ds.row_count();
            let fit_depvar_checksum = dataset_depvar_checksum(ds, &depvar, &lasso_rows);
            let meta = InferenceMeta {
                varsofinterest: voi_names.clone(),
                endog_vars: endog_names,
                exog_vars: exog_names,
                k_controls: controls_names.len(),
                k_inst: inst_names.len(),
                controls_names,
                controls_specs,
                controls_always_count,
                inst_names,
                inst_specs,
                voi_names,
                voi_specs,
                voi_display_names,
                voi_is_base,
                controls_sel_names: Vec::new(),
                inst_sel_names: Vec::new(),
                k_controls_sel: 0,
                k_inst_sel: 0,
                vce_type,
                vcetype_label,
                clustvar,
                offset_var,
                exposure_var,
                semi,
                technique,
                k_folds,
                k_resample,
                missingok,
                n_obs: lasso_rows.len(),
                n_clust,
                e_b: Vec::new(),
                e_v: Vec::new(),
                wald_chi2: f64::NAN,
                wald_df: 0,
                wald_p: f64::NAN,
                default_eform_label: default_eform,
                est_rows: lasso_rows.clone(),
                lasso_rows,
                base_rows,
                xpo_folds: Vec::new(),
                fit_n_rows,
                fit_depvar_checksum,
                rseed,
                global_cfg,
                per_var_cfgs,
                controls_raw_tokens,
                inst_raw_tokens: inst_tokens,
                voi_raw_tokens: exog_tokens,
            };
            (meta, cids)
        };

        let seed = rseed.unwrap_or_else(|| self.rng_state.borrow_mut().next_u64());
        let mut rng = Mt64::new(seed);
        let state = run_inference(
            cmd,
            raw_cmdline.to_string(),
            depvar,
            self.dataset.as_ref().unwrap(),
            &mut meta,
            cluster_ids.as_deref(),
            &mut rng,
            None,
        )?;
        self.store_inference_eclass(&state, eform_override, quiet);
        Ok(())
    }

    /// Resolve active or stored `LassoState` by name (`.` or empty = active).
    fn resolve_lasso_state(&self, name: &str) -> Result<LassoState, String> {
        let nm = name.trim();
        if nm.is_empty() || nm == "." {
            return self.require_active_lasso();
        }
        if let Some(snap) = self.stored_eclass.get(nm) {
            if let Some(ref ls) = snap.lasso {
                return Ok(ls.clone());
            }
        }
        Err(rc_err(111, format!("lasso estimation result '{nm}' not found")))
    }

    fn all_stored_lasso_names(&self) -> Vec<String> {
        let mut names: Vec<String> = self
            .stored_eclass
            .iter()
            .filter(|(_, s)| s.lasso.is_some())
            .map(|(k, _)| k.clone())
            .collect();
        names.sort();
        names
    }

    /// `[LASSO] lassoknots`
    pub(super) fn exec_lassoknots(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut for_var: Option<String> = None;
        let mut xfold: Option<usize> = None;
        let mut resample: Option<usize> = None;
        let mut alpha_opt: Option<f64> = None;
        let mut display_cols: Vec<String> = Vec::new();
        let mut show_steps = false;
        let mut show_all_lambdas = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "steps" {
                show_steps = true;
            } else if low == "alllambdas" || low == "alllambda" || low == "all" {
                show_all_lambdas = true;
            } else if low == "nolstretch" {
            } else if let Some(v) = parse_paren_option(&opt, &["for"]) {
                for_var = Some(v.trim().to_string());
            } else if let Some(v) = parse_paren_option(&opt, &["alpha"]) {
                alpha_opt = Some(
                    v.trim()
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid alpha({v})")))?,
                );
            } else if let Some(v) = parse_paren_option(&opt, &["xfold", "xf"]) {
                xfold = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid xfold({v})")))?);
            } else if let Some(v) = parse_paren_option(&opt, &["resample", "res"]) {
                resample = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid resample({v})")))?);
            } else if let Some(v) = parse_paren_option(&opt, &["display", "di"]) {
                display_cols = split_names(&v).into_iter().map(|s| s.to_ascii_lowercase()).collect();
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let state = self.require_active_lasso()?;
        let sub = state.find_sub(for_var.as_deref(), xfold, resample)?;
        let filtered: Vec<&super::super::lasso::GridEntry> = sub
            .grid
            .iter()
            .filter(|g| {
                (show_steps || sub.selection != SelectionMethod::Adaptive || g.step == sub.n_steps)
                    && alpha_opt.is_none_or(|a| (g.alpha - a).abs() < 1e-4)
            })
            .collect();
        if let Some(a) = alpha_opt {
            if filtered.is_empty() {
                return Err(rc_err(198, format!("alpha {a} not found")));
            }
        }
        let is_lin = sub.model == LassoModel::Linear;
        let default_cols: Vec<String> = if sub.selection == SelectionMethod::Plugin {
            vec!["nonzero".into(), "r2".into(), "bic".into()]
        } else if matches!(sub.selection, SelectionMethod::Cv | SelectionMethod::Adaptive) {
            vec!["nonzero".into(), "cvmpe".into(), "osr2".into(), "var".into()]
        } else {
            vec!["nonzero".into(), "r2".into(), "bic".into(), "var".into()]
        };
        let cols = if display_cols.is_empty() {
            default_cols
        } else {
            display_cols
        };
        let mut shown: Vec<(&super::super::lasso::GridEntry, Vec<String>)> = Vec::new();
        let mut prev_set: Vec<usize> = Vec::new();
        let mut prev_alpha: Option<f64> = None;
        let mut prev_step: Option<usize> = None;
        for (idx, &g) in filtered.iter().enumerate() {
            let block_start = prev_alpha.is_none_or(|pa| (pa - g.alpha).abs() >= 1e-6)
                || prev_step != Some(g.step);
            if block_start {
                prev_set.clear();
            }
            let block_end = filtered
                .get(idx + 1)
                .is_none_or(|ng| (ng.alpha - g.alpha).abs() >= 1e-6 || ng.step != g.step);
            let added: Vec<String> = g
                .active_indices
                .iter()
                .filter(|idx| !prev_set.contains(idx))
                .map(|&idx| format!("A {}", sub.term_names[idx]))
                .collect();
            let removed: Vec<String> = prev_set
                .iter()
                .filter(|idx| !g.active_indices.contains(idx))
                .map(|&idx| format!("R {}", sub.term_names[idx]))
                .collect();
            let mut changes = added;
            changes.extend(removed);
            let is_boundary = block_start || block_end || g.id == sub.id_sel;
            if show_all_lambdas || !changes.is_empty() || is_boundary || filtered.len() <= 5 {
                shown.push((g, changes));
            }
            prev_set = g.active_indices.clone();
            prev_alpha = Some(g.alpha);
            prev_step = Some(g.step);
        }
        let n_rows = shown.len();
        let mut r_table = StataMatrix::filled(n_rows, 5, f64::NAN);
        r_table.col_names = vec!["lambda".into(), "k_nonzero".into(), "cvm".into(), "osr2".into(), "bic".into()];
        r_table.row_names = shown.iter().map(|(g, _)| g.id.to_string()).collect();
        for (i, (g, _)) in shown.iter().enumerate() {
            r_table.data[i * 5] = g.display_lambda;
            r_table.data[i * 5 + 1] = g.n_nonzero as f64;
            r_table.data[i * 5 + 2] = g.cvm.unwrap_or(f64::NAN);
            r_table.data[i * 5 + 3] = g.r2_os.unwrap_or(g.r2_in);
            r_table.data[i * 5 + 4] = g.bic.unwrap_or(f64::NAN);
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("table".to_string(), r_table);

        if !quiet && !self.options.quiet {
            let show_nz = cols.iter().any(|c| c == "nonzero" || c == "nz");
            let show_r2 = cols.iter().any(|c| c == "r2" || c == "devratio");
            let show_osr2 = cols.iter().any(|c| c == "osr2" || c == "osdevratio");
            let show_cvm = cols.iter().any(|c| c == "cvmpe" || c == "cv" || c == "cvm");
            let show_bic = cols.iter().any(|c| c == "bic");
            let show_l1 = cols.iter().any(|c| c == "l1");
            let show_var = cols.iter().any(|c| c == "var" || c == "vars");
            println!("-------------------------------------------------------------------------------");
            let mut hdr = format!("  {:>4} {:>11}", "ID", "lambda");
            if show_nz { hdr.push_str(&format!(" {:>7}", "Nonzero")); }
            if show_r2 { hdr.push_str(&format!(" {:>9}", if is_lin { "R-squared" } else { "Dev.rat" })); }
            if show_osr2 { hdr.push_str(&format!(" {:>9}", if is_lin { "OS R-sq" } else { "OS dev.r" })); }
            if show_cvm { hdr.push_str(&format!(" {:>11}", if is_lin { "CV MPE" } else { "CV dev." })); }
            if show_bic { hdr.push_str(&format!(" {:>11}", "BIC")); }
            if show_l1 { hdr.push_str(&format!(" {:>10}", "L1")); }
            if show_var { hdr.push_str("  Variables added or removed"); }
            println!("{hdr}");
            println!("-------------------------------------------------------------------------------");
            let mut last_hdr_alpha: Option<f64> = None;
            for (g, changes) in &shown {
                if sub.is_elasticnet && last_hdr_alpha.is_none_or(|pa| (pa - g.alpha).abs() >= 1e-6) {
                    println!("alpha = {:.3}", g.alpha);
                    last_hdr_alpha = Some(g.alpha);
                }
                let star = if g.id == sub.id_sel { "*" } else { " " };
                let mut line = format!("{star} {:>4} {:>11}", g.id, coef_table::fmt_g(g.display_lambda, 9));
                if show_nz { line.push_str(&format!(" {:>7}", g.n_nonzero)); }
                if show_r2 { line.push_str(&format!(" {:>9.4}", g.r2_in)); }
                if show_osr2 { line.push_str(&format!(" {:>9.4}", g.r2_os.unwrap_or(g.r2_in))); }
                if show_cvm { line.push_str(&format!(" {:>11}", coef_table::fmt_g(g.cvm.unwrap_or(f64::NAN), 9))); }
                if show_bic { line.push_str(&format!(" {:>11}", coef_table::fmt_g(g.bic.unwrap_or(f64::NAN), 9))); }
                if show_l1 { line.push_str(&format!(" {:>10.4}", g.l1_norm)); }
                if show_var && !changes.is_empty() {
                    let preview = if changes.len() > 3 {
                        format!("{}, ... ({})", changes[..3].join(", "), changes.len())
                    } else {
                        changes.join(", ")
                    };
                    line.push_str(&format!("  {preview}"));
                }
                println!("{line}");
            }
            println!("-------------------------------------------------------------------------------");
            println!("* lambda selected by {}.", sub.selection_criterion);
        }
        Ok(())
    }

    /// `[LASSO] lassoinfo`
    pub(super) fn exec_lassoinfo(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let each = split_option_tokens(options)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("each"));
        let names = if main.trim().is_empty() {
            vec![".".to_string()]
        } else if main.trim() == "*" || main.trim().eq_ignore_ascii_case("all") {
            self.all_stored_lasso_names()
        } else {
            split_names(main.trim())
        };
        let mut out_names = Vec::new();
        let mut table_rows: Vec<(f64, f64)> = Vec::new();
        for nm in &names {
            let state = self.resolve_lasso_state(nm)?;
            let disp_nm = if nm == "." { "active" } else { nm.as_str() };
            out_names.push(disp_nm.to_string());
            if !quiet && !self.options.quiet {
                println!("    Estimate: {disp_nm}");
                println!("     Command: {}", state.cmd.as_str());
                println!();
            }
            if let Some(ref sub) = state.main {
                let lam = sub.selected_entry().map(|g| g.display_lambda).unwrap_or(0.0);
                let nz = sub.selected_entry().map(|g| g.n_nonzero).unwrap_or(0);
                table_rows.push((lam, nz as f64));
                if !quiet && !self.options.quiet {
                    println!(
                        "{:>14} {:>10} {:>10} {:>12} {:>11} {:>10}",
                        "Dependent var", "Model", "Selection", "Criterion", "lambda", "Selected"
                    );
                    println!("-------------------------------------------------------------------------------");
                    println!(
                        "{:>14} {:>10} {:>10} {:>12} {:>11} {:>10}",
                        abbreviate(&sub.depvar, 13),
                        sub.model.as_str(),
                        sub.selection.as_str(),
                        sub.selection_criterion,
                        coef_table::fmt_g(lam, 7),
                        nz
                    );
                    println!();
                }
            } else if state.cmd.is_xpo() && !each {
                // Summary per variable label: min, median, max
                let mut order = Vec::new();
                let mut groups: HashMap<String, Vec<&SubLasso>> = HashMap::new();
                for s in &state.sub_lassos {
                    if !groups.contains_key(&s.label) {
                        order.push(s.label.clone());
                    }
                    groups.entry(s.label.clone()).or_default().push(s);
                }
                if !quiet && !self.options.quiet {
                    println!(
                        "{:>14} {:>10} {:>10} {:>8} {:>8} {:>8}",
                        "Variable", "Model", "Selection", "min", "median", "max"
                    );
                    println!("-------------------------------------------------------------------------------");
                }
                for lbl in order {
                    let grp = &groups[&lbl];
                    let mut nzs: Vec<usize> = grp
                        .iter()
                        .map(|s| {
                            s.selected_entry().map(|g| g.n_nonzero).unwrap_or(0)
                                + s.omitted_names.len()
                        })
                        .collect();
                    nzs.sort();
                    let min_n = nzs[0];
                    let max_n = *nzs.last().unwrap();
                    let med_n = nzs[nzs.len() / 2];
                    table_rows.push((min_n as f64, med_n as f64));
                    if !quiet && !self.options.quiet {
                        println!(
                            "{:>14} {:>10} {:>10} {:>8} {:>8} {:>8}",
                            abbreviate(&lbl, 13),
                            grp[0].model.as_str(),
                            grp[0].selection.as_str(),
                            min_n,
                            med_n,
                            max_n
                        );
                    }
                }
                if !quiet && !self.options.quiet {
                    println!();
                }
            } else {
                if !quiet && !self.options.quiet {
                    if state.cmd.is_xpo() {
                        println!(
                            "{:>14} {:>8} {:>8} {:>4} {:>4} {:>11} {:>11} {:>6}",
                            "Variable", "Model", "Select", "Res", "Fold", "Criterion", "lambda", "Sel."
                        );
                    } else {
                        println!(
                            "{:>14} {:>10} {:>10} {:>12} {:>11} {:>10}",
                            "Variable", "Model", "Selection", "Criterion", "lambda", "Selected"
                        );
                    }
                    println!("-------------------------------------------------------------------------------");
                }
                for s in &state.sub_lassos {
                    let lam = s.selected_entry().map(|g| g.display_lambda).unwrap_or(0.0);
                    let nz = s.selected_entry().map(|g| g.n_nonzero).unwrap_or(0)
                        + s.omitted_names.len();
                    table_rows.push((lam, nz as f64));
                    if !quiet && !self.options.quiet {
                        if state.cmd.is_xpo() {
                            println!(
                                "{:>14} {:>8} {:>8} {:>4} {:>4} {:>11} {:>11} {:>6}",
                                abbreviate(&s.label, 13),
                                s.model.as_str(),
                                s.selection.as_str(),
                                s.resample.unwrap_or(1),
                                s.xfold.unwrap_or(1),
                                s.selection_criterion,
                                coef_table::fmt_g(lam, 7),
                                nz
                            );
                        } else {
                            println!(
                                "{:>14} {:>10} {:>10} {:>12} {:>11} {:>10}",
                                abbreviate(&s.label, 13),
                                s.model.as_str(),
                                s.selection.as_str(),
                                s.selection_criterion,
                                coef_table::fmt_g(lam, 7),
                                nz
                            );
                        }
                    }
                }
                if !quiet && !self.options.quiet {
                    println!();
                }
            }
        }
        let mut r_table = StataMatrix::filled(table_rows.len(), 2, f64::NAN);
        r_table.col_names = vec!["lambda".into(), "k_sel".into()];
        for (i, (a, b)) in table_rows.iter().enumerate() {
            r_table.data[i * 2] = *a;
            r_table.data[i * 2 + 1] = *b;
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
        self.r_matrices.insert("table".to_string(), r_table);
        Ok(())
    }

    /// `[LASSO] lassocoef`
    pub(super) fn exec_lassocoef(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut disp_mode = "x"; // x | u | coef
        let mut coef_type = "standardized"; // standardized | penalized | postselection
        let mut eform = false;
        let mut coef_fmt: Option<String> = None;
        let mut sort_mode = "none"; // none | names | coef
        let mut sort_coef_type = "standardized";
        let mut nolegend = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "nolegend" || low == "noleg" {
                nolegend = true;
            } else if low == "eform" {
                eform = true;
            } else if low == "nofvlabel" || low == "nolstretch" || low == "fvlabel" {
            } else if let Some(inner) = parse_paren_option(&opt, &["display", "di"]) {
                let (d_main, d_opts) = split_comma(&inner);
                let dm = d_main.trim().to_ascii_lowercase();
                if dm == "x" {
                    disp_mode = "x";
                } else if dm == "u" {
                    disp_mode = "u";
                } else if dm == "coef" {
                    disp_mode = "coef";
                }
                for dopt in split_option_tokens(d_opts) {
                    if let Some(fmt_v) = parse_paren_option(&dopt, &["format", "fmt"]) {
                        coef_fmt = Some(fmt_v.trim().to_string());
                    } else {
                        match dopt.to_ascii_lowercase().as_str() {
                            "standardized" | "std" => coef_type = "standardized",
                            "penalized" | "pen" => coef_type = "penalized",
                            "postselection" | "post" => coef_type = "postselection",
                            "eform" => eform = true,
                            _ => {}
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sort"]) {
                let (s_main, s_opts) = split_comma(&inner);
                let sm = s_main.trim().to_ascii_lowercase();
                if sm == "names" || sm == "name" {
                    sort_mode = "names";
                } else if sm == "coef" {
                    sort_mode = "coef";
                } else {
                    sort_mode = "none";
                }
                for sopt in split_option_tokens(s_opts) {
                    match sopt.to_ascii_lowercase().as_str() {
                        "standardized" | "std" => sort_coef_type = "standardized",
                        "penalized" | "pen" => sort_coef_type = "penalized",
                        "postselection" | "post" => sort_coef_type = "postselection",
                        _ => {}
                    }
                }
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Parse estspecs: either names (`lassocv lassoadaptive`) or `(name, for(...) xfold(#) resample(#))`
        let spec_tokens = split_top_level_tokens(main.trim());
        let mut columns: Vec<(String, String, SubLasso)> = Vec::new();
        if spec_tokens.is_empty() {
            let st = self.resolve_lasso_state(".")?;
            let sub = st
                .main
                .ok_or_else(|| rc_err(198, "for() required after inferential lasso command"))?;
            columns.push(("active".to_string(), sub.label.clone(), sub));
        } else {
            for tok in spec_tokens {
                if tok == "*" || tok.eq_ignore_ascii_case("all") {
                    for nm in self.all_stored_lasso_names() {
                        let st = self.resolve_lasso_state(&nm)?;
                        if let Some(sub) = st.main {
                            columns.push((nm, sub.label.clone(), sub));
                        }
                    }
                } else if tok.starts_with('(') && tok.ends_with(')') {
                    let inner = &tok[1..tok.len() - 1];
                    let (ename, eopts) = split_comma(inner);
                    let mut fv = None;
                    let mut xf = None;
                    let mut res = None;
                    for eo in split_option_tokens(eopts) {
                        if let Some(v) = parse_paren_option(&eo, &["for"]) {
                            fv = Some(v.trim().to_string());
                        } else if let Some(v) = parse_paren_option(&eo, &["xfold", "xf"]) {
                            xf = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid xfold({v})")))?);
                        } else if let Some(v) = parse_paren_option(&eo, &["resample", "res"]) {
                            res = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid resample({v})")))?);
                        }
                    }
                    let st = self.resolve_lasso_state(ename.trim())?;
                    let sub = st.find_sub(fv.as_deref(), xf, res)?.clone();
                    let hdr = if ename.trim() == "." { "active" } else { ename.trim() };
                    columns.push((hdr.to_string(), sub.label.clone(), sub));
                } else {
                    let st = self.resolve_lasso_state(&tok)?;
                    let sub = st
                        .main
                        .ok_or_else(|| rc_err(198, format!("for() required for inferential estimate '{tok}'")))?;
                    let hdr = if tok == "." { "active" } else { tok.as_str() };
                    columns.push((hdr.to_string(), sub.label.clone(), sub));
                }
            }
        }

        if coef_type == "postselection" || sort_coef_type == "postselection" {
            if let Some(ds) = self.dataset.as_ref() {
                for (_, _, sub) in &mut columns {
                    if let Some(pos) = sub.grid.iter().position(|g| g.id == sub.id_sel) {
                        if sub.grid[pos].post_beta_raw.is_none() {
                            ensure_postselection_for_entry(sub, ds, pos)?;
                        }
                    }
                }
            }
        }

        // Gather union of variable names in first-seen order
        let mut rows: Vec<String> = Vec::new();
        for (_, _, sub) in &columns {
            let sel = sub.selected_entry();
            if let Some(g) = sel {
                for &idx in &g.active_indices {
                    let nm = &sub.term_names[idx];
                    if !rows.contains(nm) {
                        rows.push(nm.clone());
                    }
                }
            }
        }
        let has_cons = columns.iter().any(|(_, _, s)| !s.noconstant && s.model != LassoModel::Cox);
        if has_cons {
            rows.push("_cons".to_string());
        }

        let get_val = |sub: &SubLasso, vname: &str, ctype: &str| -> (Option<f64>, bool) {
            let available = vname == "_cons" || sub.term_names.iter().any(|n| n == vname);
            let Some(g) = sub.selected_entry() else {
                return (None, available);
            };
            if vname == "_cons" {
                let v = match ctype {
                    "postselection" => return (g.post_intercept, available),
                    "penalized" => g.intercept_raw,
                    _ => 0.0,
                };
                return (Some(v), available);
            }
            let Some(idx) = sub.term_names.iter().position(|n| n == vname) else {
                return (None, false);
            };
            if !g.active_indices.contains(&idx) {
                return (None, true);
            }
            let val = match ctype {
                "postselection" => {
                    if let (Some(ref pb), Some(ref act)) = (&g.post_beta_raw, &g.post_active_indices) {
                        act.iter().position(|&a| a == idx).map(|p| pb[p]).unwrap_or(0.0)
                    } else {
                        return (None, true);
                    }
                }
                "penalized" => g.beta_raw[idx],
                _ => g.beta_std[idx],
            };
            (Some(val), true)
        };

        if sort_mode == "names" {
            rows.sort_by(|a, b| {
                let ac = a == "_cons";
                let bc = b == "_cons";
                ac.cmp(&bc).then_with(|| a.cmp(b))
            });
        } else if sort_mode == "coef" {
            rows.sort_by(|a, b| {
                let ac = a == "_cons";
                let bc = b == "_cons";
                if ac != bc {
                    return ac.cmp(&bc);
                }
                // Sort by first column containing the variable, descending |coef|
                let rank = |vn: &str| -> (usize, f64) {
                    for (ci, (_, _, sub)) in columns.iter().enumerate() {
                        if let (Some(v), _) = get_val(sub, vn, sort_coef_type) {
                            return (ci, -v.abs());
                        }
                    }
                    (columns.len(), 0.0)
                };
                let ra = rank(a);
                let rb = rank(b);
                ra.0.cmp(&rb.0).then_with(|| ra.1.total_cmp(&rb.1))
            });
        }

        let n_r = rows.len();
        let n_c = columns.len();
        let mut r_coef = StataMatrix::filled(n_r, n_c, 0.0);
        r_coef.row_names = rows.clone();
        r_coef.col_names = columns.iter().map(|(h, _, _)| h.clone()).collect();
        for (ri, vname) in rows.iter().enumerate() {
            for (ci, (_, _, sub)) in columns.iter().enumerate() {
                if let (Some(v), _) = get_val(sub, vname, coef_type) {
                    r_coef.data[ri * n_c + ci] = if eform { v.exp() } else { v };
                }
            }
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert(
            "names".to_string(),
            Cell::String(
                columns
                    .iter()
                    .map(|(h, _, _)| h.as_str())
                    .collect::<Vec<_>>()
                    .join(" "),
            ),
        );
        self.r_matrices.insert("coef".to_string(), r_coef);

        if !quiet && !self.options.quiet {
            let mut hdr = format!("{:>20}", "");
            for (h, _, _) in &columns {
                hdr.push_str(&format!(" {:>13}", abbreviate(h, 13)));
            }
            println!("{hdr}");
            if columns.iter().any(|(_, l, _)| l != &columns[0].1) {
                let mut subhdr = format!("{:>20}", "");
                for (_, l, _) in &columns {
                    subhdr.push_str(&format!(" {:>13}", abbreviate(l, 13)));
                }
                println!("{subhdr}");
            }
            println!("{}", "-".repeat(20 + n_c * 14));
            for vname in &rows {
                let mut line = format!("{:>20}", abbreviate(vname, 20));
                for (_, _, sub) in &columns {
                    let (v_opt, avail) = get_val(sub, vname, coef_type);
                    let cell = match (disp_mode, v_opt, avail) {
                        ("coef", Some(v), _) => {
                            let dv = if eform { v.exp() } else { v };
                            if let Some(ref fmt) = coef_fmt {
                                super::parser::format_cell_with_stata_fmt(&Cell::Number(dv), fmt)
                            } else {
                                coef_table::fmt_g(dv, 7)
                            }
                        }
                        ("coef", None, _) => String::new(),
                        ("u", Some(_), _) => "x".to_string(),
                        ("u", None, false) => "u".to_string(),
                        ("u", None, true) => String::new(),
                        (_, Some(_), _) => "x".to_string(),
                        (_, None, _) => String::new(),
                    };
                    line.push_str(&format!(" {:>13}", cell));
                }
                println!("{line}");
            }
            println!("{}", "-".repeat(20 + n_c * 14));
            if !nolegend && disp_mode != "coef" {
                println!("Legend:");
                println!("  b - base level");
                println!("  e - empty cell");
                println!("  o - omitted");
                println!("  x - estimated");
                if disp_mode == "u" {
                    println!("  u - not selected for estimation");
                }
            }
        }
        Ok(())
    }

    /// `[LASSO] lassogof`
    pub(super) fn exec_lassogof(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (names_str, qualifiers) = split_qualifiers(main)?;
        let mut postselection = false;
        let mut noweights = false;
        let mut over_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "postselection" || low == "post" {
                postselection = true;
            } else if low == "penalized" || low == "pen" {
                postselection = false;
            } else if low == "noweights" {
                noweights = true;
            } else if let Some(v) = parse_paren_option(&opt, &["over"]) {
                over_var = Some(v.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let est_names = if names_str.trim().is_empty() {
            vec![".".to_string()]
        } else if names_str.trim() == "*" || names_str.trim().eq_ignore_ascii_case("all") {
            self.all_stored_lasso_names()
        } else {
            split_names(names_str.trim())
        };

        // Ensure postselection coefficients exist if requested
        let mut states: Vec<(String, SubLasso)> = Vec::new();
        for nm in &est_names {
            let mut st = self.resolve_lasso_state(nm)?;
            let mut sub = st
                .main
                .clone()
                .ok_or_else(|| rc_err(198, "lassogof requires lasso, sqrtlasso, or elasticnet results"))?;
            if postselection {
                if let Some(pos) = sub.grid.iter().position(|g| g.id == sub.id_sel) {
                    if let Some(ds) = self.dataset.as_ref() {
                        ensure_postselection_for_entry(&mut sub, ds, pos)?;
                    }
                }
            }
            if nm == "." {
                st.main = Some(sub.clone());
                self.last_lasso = Some(st);
            }
            let disp = if nm == "." { "active" } else { nm.as_str() };
            states.push((disp.to_string(), sub));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let over_col = over_var.as_deref().map(|v| ds.column_index(v)).transpose()?;
        let over_levels: Vec<(f64, String)> = if let Some(oc) = over_col {
            let mut lvls = Vec::new();
            for (r, &in_sample) in mask.iter().enumerate() {
                if !in_sample {
                    continue;
                }
                if let Some(v) = ds.rows[r][oc].as_number() {
                    if !lvls.iter().any(|(x, _): &(f64, String)| (*x - v).abs() == 0.0) {
                        let lbl = lookup_value_label(ds, oc, v)
                            .unwrap_or_else(|| coef_table::fmt_g(v, 7));
                        lvls.push((v, lbl));
                    }
                }
            }
            lvls.sort_by(|a, b| a.0.total_cmp(&b.0));
            lvls
        } else {
            vec![(f64::NAN, String::new())]
        };

        let mut rows_out: Vec<(String, String, f64, f64, usize)> = Vec::new();
        for (nm, sub) in &states {
            let is_cox = sub.model == LassoModel::Cox;
            let dep_col = if is_cox {
                None
            } else {
                Some(ds.column_index(&sub.depvar)?)
            };
            let t_col = if is_cox { ds.variable_index("_t") } else { None };
            let d_col = if is_cox { ds.variable_index("_d") } else { None };
            let t0_col = if is_cox { ds.variable_index("_t0") } else { None };
            let w_col = if !noweights {
                sub.weight_var
                    .as_deref()
                    .map(|v| ds.column_index(v))
                    .transpose()?
            } else {
                None
            };
            let off_col = sub
                .offset_var
                .as_deref()
                .map(|v| ds.column_index(v))
                .transpose()?;
            let exp_col = sub
                .exposure_var
                .as_deref()
                .map(|v| ds.column_index(v))
                .transpose()?;
            let cl_col = if !noweights {
                sub.cluster_var.as_deref().and_then(|v| ds.variable_index(v))
            } else {
                None
            };

            for (ov_val, ov_lbl) in &over_levels {
                let mut y_v = Vec::new();
                let mut eta_v = Vec::new();
                let mut off_v = Vec::new();
                let mut w_raw_v = Vec::new();
                let mut cl_rows = Vec::new();
                let mut t_v = Vec::new();
                let mut t0_v = Vec::new();
                let mut d_v = Vec::new();
                for (r, &in_sample) in mask.iter().enumerate() {
                    if !in_sample {
                        continue;
                    }
                    if let Some(oc) = over_col {
                        match ds.rows[r][oc].as_number() {
                            Some(v) if (v - *ov_val).abs() == 0.0 => {}
                            _ => continue,
                        }
                    }
                    let w_val = if let Some(wc) = w_col {
                        match ds.rows[r][wc].as_number() {
                            Some(v) if v > 0.0 && v.is_finite() => Some(v),
                            _ => continue,
                        }
                    } else {
                        None
                    };
                    let off_val = if let Some(oc) = off_col {
                        let Some(v) = ds.rows[r][oc].as_number() else {
                            continue;
                        };
                        v
                    } else if let Some(ec) = exp_col {
                        match ds.rows[r][ec].as_number() {
                            Some(v) if v > 0.0 => v.ln(),
                            _ => continue,
                        }
                    } else {
                        0.0
                    };
                    let Some(xb) = sub.predict_xb(ds, r, postselection, false) else {
                        continue;
                    };
                    if is_cox {
                        let (Some(tc), Some(dc)) = (t_col, d_col) else {
                            continue;
                        };
                        let (Some(tv), Some(dv)) = (ds.rows[r][tc].as_number(), ds.rows[r][dc].as_number()) else {
                            continue;
                        };
                        let t0v = t0_col
                            .and_then(|c| ds.rows[r][c].as_number())
                            .unwrap_or(0.0);
                        t_v.push(tv);
                        t0_v.push(t0v);
                        d_v.push(dv);
                        eta_v.push(xb);
                        off_v.push(off_val);
                        y_v.push(0.0);
                        if let Some(wv) = w_val {
                            w_raw_v.push(wv);
                        }
                        if cl_col.is_some() {
                            cl_rows.push(r);
                        }
                    } else if let Some(yc) = dep_col {
                        if let Some(yv) = ds.rows[r][yc].as_number() {
                            y_v.push(yv);
                            eta_v.push(xb);
                            off_v.push(off_val);
                            if let Some(wv) = w_val {
                                w_raw_v.push(wv);
                            }
                            if cl_col.is_some() {
                                cl_rows.push(r);
                            }
                        }
                    }
                }
                let m = y_v.len();
                let obs_count = if !noweights && sub.weight_type.as_deref() == Some("fweight") && !w_raw_v.is_empty() {
                    w_raw_v.iter().map(|&v| v.round().max(0.0) as usize).sum()
                } else {
                    m
                };
                let (stat1, stat2) = if m == 0 {
                    (f64::NAN, f64::NAN)
                } else {
                    let cids_opt = if let Some(ref cv) = sub.cluster_var {
                        if !noweights && cl_rows.len() == m {
                            parse_cluster_ids(ds, &cl_rows, cv).ok().map(|(c, _)| c)
                        } else {
                            None
                        }
                    } else {
                        None
                    };
                    let w_raw_opt = if !noweights && w_raw_v.len() == m {
                        Some(w_raw_v.as_slice())
                    } else {
                        None
                    };
                    let w = normalize_weights(w_raw_opt, cids_opt.as_deref(), m);
                    let cox = if is_cox {
                        Some(CoxData::build(&t_v, &t0_v, &d_v, &w))
                    } else {
                        None
                    };
                    let dev = compute_deviance(sub.model, &y_v, &eta_v, &w, cox.as_ref());
                    let dnull = compute_null_deviance(
                        sub.model,
                        &y_v,
                        &off_v,
                        &w,
                        sub.noconstant,
                        cox.as_ref(),
                    );
                    let dr = if dnull > 1e-14 { 1.0 - dev / dnull } else { f64::NAN };
                    (dev, dr)
                };
                rows_out.push((nm.clone(), ov_lbl.clone(), stat1, stat2, obs_count));
            }
        }

        let nr = rows_out.len();
        let mut r_table = StataMatrix::filled(nr, 3, f64::NAN);
        let is_lin = states.first().is_some_and(|(_, s)| s.model == LassoModel::Linear);
        r_table.col_names = vec![
            if is_lin { "mse".into() } else { "deviance".into() },
            if is_lin { "r2".into() } else { "devratio".into() },
            "obs".into(),
        ];
        for (i, (_, _, s1, s2, m)) in rows_out.iter().enumerate() {
            r_table.data[i * 3] = *s1;
            r_table.data[i * 3 + 1] = *s2;
            r_table.data[i * 3 + 2] = *m as f64;
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert(
            "names".to_string(),
            Cell::String(states.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join(" ")),
        );
        if let Some(ref ov) = over_var {
            self.r_results.insert("over_var".to_string(), Cell::String(ov.clone()));
            self.r_results.insert(
                "over_levels".to_string(),
                Cell::String(over_levels.iter().map(|(v, _)| format!("{v}")).collect::<Vec<_>>().join(" ")),
            );
        }
        self.r_matrices.insert("table".to_string(), r_table);

        if !quiet && !self.options.quiet {
            println!(
                "{} coefficients",
                if postselection { "Postselection" } else { "Penalized" }
            );
            println!();
            let s1_lbl = if is_lin { "MSE" } else { "Deviance" };
            let s2_lbl = if is_lin { "R-squared" } else { "Deviance ratio" };
            println!(
                "{:<16} {:>12} {:>12} {:>14} {:>8}",
                "Name",
                over_var.as_deref().unwrap_or(""),
                s1_lbl,
                s2_lbl,
                "Obs"
            );
            println!("-------------------------------------------------------------------------------");
            for (nm, ov, s1, s2, m) in &rows_out {
                println!(
                    "{:<16} {:>12} {:>12} {:>14.4} {:>8}",
                    abbreviate(nm, 16),
                    abbreviate(ov, 12),
                    coef_table::fmt_g(*s1, 7),
                    s2,
                    m
                );
            }
            println!("-------------------------------------------------------------------------------");
        }
        Ok(())
    }

    /// `[LASSO] lassoselect`
    pub(super) fn exec_lassoselect(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut for_var: Option<String> = None;
        let mut xfold: Option<usize> = None;
        let mut resample: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(v) = parse_paren_option(&opt, &["for"]) {
                for_var = Some(v.trim().to_string());
            } else if let Some(v) = parse_paren_option(&opt, &["xfold", "xf"]) {
                xfold = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid xfold({v})")))?);
            } else if let Some(v) = parse_paren_option(&opt, &["resample", "res"]) {
                resample = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid resample({v})")))?);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let spec_str = main.trim().to_string();
        let mut target_id: Option<usize> = None;
        let mut target_lam: Option<f64> = None;
        let mut target_alpha: Option<f64> = None;

        // Parse `id = #`, `lambda = #`, `alpha = #` from main (before comma per [LASSO] lassoselect)
        let normalized = spec_str.replace('=', " = ");
        let toks: Vec<&str> = normalized.split_whitespace().collect();
        let mut i = 0;
        while i < toks.len() {
            let tl = toks[i].to_ascii_lowercase();
            let val_opt = if toks.get(i + 1) == Some(&"=") {
                i += 2;
                toks.get(i).copied()
            } else {
                i += 1;
                toks.get(i).copied()
            };
            let Some(vs) = val_opt else {
                return Err(rc_err(198, "invalid lassoselect syntax"));
            };
            match tl.as_str() {
                "id" => target_id = Some(vs.parse().map_err(|_| rc_err(198, format!("invalid id '{vs}'")))?),
                "lambda" | "lam" => target_lam = Some(vs.parse().map_err(|_| rc_err(198, format!("invalid lambda '{vs}'")))?),
                "alpha" => target_alpha = Some(vs.parse().map_err(|_| rc_err(198, format!("invalid alpha '{vs}'")))?),
                other => return Err(rc_err(198, format!("invalid lassoselect token '{other}'"))),
            }
            i += 1;
        }

        let mut state = self.require_active_lasso()?;
        let is_main = state.main.is_some();
        let ds_opt = self.dataset.clone();
        {
            let sub = state.find_sub_mut(for_var.as_deref(), xfold, resample)?;
            let pos = if let Some(id) = target_id {
                sub.grid
                    .iter()
                    .position(|g| g.id == id && target_alpha.is_none_or(|a| (g.alpha - a).abs() < 1e-4))
                    .or_else(|| {
                        // When alpha & id given together, allow id to be either global id OR within-alpha index!
                        if let Some(a) = target_alpha {
                            sub.grid
                                .iter()
                                .enumerate()
                                .filter(|(_, g)| (g.alpha - a).abs() < 1e-4)
                                .nth(id.saturating_sub(1))
                                .map(|(p, _)| p)
                        } else {
                            None
                        }
                    })
                    .ok_or_else(|| rc_err(198, format!("id {id} not found")))?
            } else if let Some(lam) = target_lam {
                sub.grid
                    .iter()
                    .enumerate()
                    .filter(|(_, g)| target_alpha.is_none_or(|a| (g.alpha - a).abs() < 1e-4))
                    .min_by(|(_, a), (_, b)| {
                        (a.display_lambda - lam)
                            .abs()
                            .total_cmp(&(b.display_lambda - lam).abs())
                    })
                    .map(|(p, _)| p)
                    .ok_or_else(|| rc_err(198, "no matching lambda found"))?
            } else if let Some(a) = target_alpha {
                sub.grid
                    .iter()
                    .enumerate()
                    .filter(|(_, g)| (g.alpha - a).abs() < 1e-4)
                    .min_by(|(_, x), (_, y)| {
                        x.cvm
                            .unwrap_or(x.bic.unwrap_or(x.dev))
                            .total_cmp(&y.cvm.unwrap_or(y.bic.unwrap_or(y.dev)))
                    })
                    .map(|(p, _)| p)
                    .ok_or_else(|| rc_err(198, format!("alpha {a} not found")))?
            } else {
                return Err(rc_err(198, "lassoselect requires id = #, lambda = #, or alpha = #"));
            };

            let picked_id = sub.grid[pos].id;
            let picked_alpha = sub.grid[pos].alpha;
            sub.id_sel = picked_id;
            sub.alpha_sel = picked_alpha;
            sub.selection_criterion = "selected".to_string();
            if let Some(ref ds) = ds_opt {
                let _ = ensure_postselection_for_entry(sub, ds, pos);
                if sub.model == LassoModel::Cox && recompute_cox_baseline(sub, ds).is_err() {
                    sub.cox_base_times.clear();
                    sub.cox_base_h0.clear();
                    sub.cox_base_cum_h0.clear();
                    sub.cox_base_s0.clear();
                    sub.cox_post_h0.clear();
                    sub.cox_post_cum_h0.clear();
                    sub.cox_post_s0.clear();
                }
            }
            let sel_vars = sub.selected_var_names();
            self.r_results.clear();
            self.r_matrices.clear();
            self.r_results.insert("varlist".to_string(), Cell::String(sel_vars.join(" ")));
            self.r_results.insert("lambda".to_string(), Cell::Number(sub.grid[pos].display_lambda));
            self.r_results.insert("ID".to_string(), Cell::Number(picked_id as f64));
            if !quiet && !self.options.quiet {
                println!(
                    "ID = {}  lambda = {}  selected",
                    picked_id,
                    coef_table::fmt_g(sub.grid[pos].display_lambda, 7)
                );
            }
        }
        if is_main {
            self.store_sub_lasso_eclass(&state, true);
        } else {
            self.last_lasso = Some(state);
        }
        Ok(())
    }

    /// `[LASSO] coefpath`, `cvplot`, `bicplot`
    pub(super) fn exec_lasso_plot(
        &mut self,
        plot_kind: &str,
        rest: &str,
        _quiet: bool,
    ) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let default_xu = if plot_kind == "coefpath" {
            XUnits::L1Norm
        } else {
            XUnits::RLnLambda
        };
        let mut xunits = default_xu;
        let mut alpha_opt: Option<f64> = None;
        let mut for_var: Option<String> = None;
        let mut xfold: Option<usize> = None;
        let mut resample: Option<usize> = None;
        let mut rawcoefs = false;
        let mut legend_on = false;
        let mut mono = false;
        let mut norefline = false;
        let mut no_ls_line = false;
        let mut show_se = false;
        let mut show_seline = false;
        let mut hrefline = false;
        let mut minmax = false;
        let mut xline_lambda: Option<f64> = None;
        let mut saving_path: Option<(String, bool)> = None;
        let mut data_out: Option<(String, bool)> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "rawcoefs" => rawcoefs = true,
                "mono" => mono = true,
                "norefline" | "nocvline" | "nobicline" => norefline = true,
                "nolsline" => no_ls_line = true,
                "se" => show_se = true,
                "seline" => show_seline = true,
                "noseline" => show_seline = false,
                "hrefline" => hrefline = true,
                "minmax" => minmax = true,
                _ => {
                    if let Some(v) = parse_paren_option(&opt, &["xunits", "xu"]) {
                        xunits = XUnits::parse(&v, default_xu)?;
                    } else if let Some(v) = parse_paren_option(&opt, &["alpha"]) {
                        alpha_opt = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid alpha({v})")))?);
                    } else if let Some(v) = parse_paren_option(&opt, &["for"]) {
                        for_var = Some(v.trim().to_string());
                    } else if let Some(v) = parse_paren_option(&opt, &["xfold", "xf"]) {
                        xfold = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid xfold({v})")))?);
                    } else if let Some(v) = parse_paren_option(&opt, &["resample", "res"]) {
                        resample = Some(v.trim().parse().map_err(|_| rc_err(198, format!("invalid resample({v})")))?);
                    } else if let Some(v) = parse_paren_option(&opt, &["legend"]) {
                        legend_on = !v.trim().eq_ignore_ascii_case("off");
                    } else if let Some(v) = parse_paren_option(&opt, &["xline"]) {
                        xline_lambda = v.trim().parse().ok();
                    } else if let Some(v) = parse_paren_option(&opt, &["saving"]) {
                        let (fp, fopts) = split_comma(&v);
                        let rep = split_option_tokens(fopts)
                            .iter()
                            .any(|o| o.eq_ignore_ascii_case("replace"));
                        saving_path = Some((strip_quotes(fp.trim()).to_string(), rep));
                    } else if let Some(v) = parse_paren_option(&opt, &["data"]) {
                        let (fp, fopts) = split_comma(&v);
                        let rep = split_option_tokens(fopts)
                            .iter()
                            .any(|o| o.eq_ignore_ascii_case("replace"));
                        let mut fname = strip_quotes(fp.trim()).to_string();
                        if Path::new(&fname).extension().is_none() {
                            fname.push_str(".dta");
                        }
                        data_out = Some((fname, rep));
                    }
                    // Ignore visual twoway styling options (`lineopts`, `cvlineopts`, `title`, etc.)
                }
            }
        }

        let state = self.require_active_lasso()?;
        let sub = state.find_sub(for_var.as_deref(), xfold, resample)?;
        let data_resolved = if let Some((ref fname, rep)) = data_out {
            Some((self.resolve_path(fname)?, rep))
        } else {
            None
        };
        let data_ref = data_resolved.as_ref().map(|(p, r)| (p.as_path(), *r));

        let svg = match plot_kind {
            "coefpath" => render_coefpath_svg(
                sub,
                xunits,
                alpha_opt,
                rawcoefs,
                legend_on,
                mono,
                norefline,
                xline_lambda,
                minmax,
                data_ref,
            )?,
            "cvplot" => render_cv_or_bic_svg(
                sub,
                false,
                xunits,
                alpha_opt,
                show_se,
                norefline,
                no_ls_line,
                show_seline,
                hrefline,
                minmax,
                data_ref,
            )?,
            "bicplot" => render_cv_or_bic_svg(
                sub,
                true,
                xunits,
                alpha_opt,
                false,
                norefline,
                no_ls_line,
                false,
                hrefline,
                minmax,
                data_ref,
            )?,
            _ => unreachable!(),
        };

        self.last_graph_svg = Some(svg.clone());
        if let Some((ref fname, rep)) = saving_path {
            let p = self.resolve_path(fname)?;
            if p.exists() && !rep {
                return Err(rc_err(602, format!("file {} already exists", p.display())));
            }
            fs::write(&p, svg.as_bytes()).map_err(|e| format!("{}: {e}", p.display()))?;
        }
        Ok(())
    }

    /// `predict` handler after any lasso prediction or inferential command.
    pub(super) fn exec_predict_lasso(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let (first, after_first) = split_word(spec_str.trim());
        let (storage_type, newvars) = if is_type_name(first) {
            (storage_type_from_name(Some(first))?, split_names(after_first.trim()))
        } else {
            (VariableType::Float, split_names(spec_str.trim()))
        };
        let Some(newvar) = newvars.into_iter().next() else {
            return Err(rc_err(198, "predict requires a new variable name"));
        };

        let mut stat: Option<&str> = None;
        let mut postselection = false;
        let mut nooffset = false;
        for opt in split_option_tokens(options) {
            match opt.to_ascii_lowercase().as_str() {
                "xb" => stat = Some("xb"),
                "pr" | "p" => stat = Some("pr"),
                "n" => stat = Some("n"),
                "ir" => stat = Some("ir"),
                "hr" => stat = Some("hr"),
                "basesurv" => stat = Some("basesurv"),
                "basechazard" => stat = Some("basechazard"),
                "basehc" => stat = Some("basehc"),
                "penalized" | "pen" => postselection = false,
                "postselection" | "post" => postselection = true,
                "nooffset" => nooffset = true,
                _ => return Err(rc_err(198, format!("option {opt} not allowed"))),
            }
        }

        let mut state = self.require_active_lasso()?;
        if postselection {
            if let Some(ref mut sub) = state.main {
                if let Some(pos) = sub.grid.iter().position(|g| g.id == sub.id_sel) {
                    if let Some(ds) = self.dataset.as_ref() {
                        ensure_postselection_for_entry(sub, ds, pos)?;
                    }
                }
            }
            self.last_lasso = Some(state.clone());
        }

        let vals: Vec<Cell> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            if let Some(ref sub) = state.main {
                let eff_stat = stat.unwrap_or(match sub.model {
                    LassoModel::Linear => "xb",
                    LassoModel::Logit | LassoModel::Probit => "pr",
                    LassoModel::Poisson => "n",
                    LassoModel::Cox => "hr",
                });
                let t_col = if sub.model == LassoModel::Cox {
                    ds.variable_index("_t")
                } else {
                    None
                };
                if matches!(eff_stat, "basesurv" | "basechazard" | "basehc")
                    && (sub.cox_base_times.is_empty()
                        || (postselection && sub.cox_post_s0.is_empty()))
                {
                    return Err(rc_err(
                        498,
                        "Cox baseline hazard unavailable because estimation dataset has changed",
                    ));
                }
                (0..ds.row_count())
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        if matches!(eff_stat, "basesurv" | "basechazard" | "basehc") {
                            let Some(tc) = t_col else { return Cell::Missing };
                            let Some(tv) = ds.rows[r][tc].as_number() else { return Cell::Missing };
                            let use_post_base = postselection && !sub.cox_post_s0.is_empty();
                            let s0_vec = if use_post_base {
                                &sub.cox_post_s0
                            } else {
                                &sub.cox_base_s0
                            };
                            let cum_vec = if use_post_base {
                                &sub.cox_post_cum_h0
                            } else {
                                &sub.cox_base_cum_h0
                            };
                            let h0_vec = if use_post_base {
                                &sub.cox_post_h0
                            } else {
                                &sub.cox_base_h0
                            };
                            let pos = sub
                                .cox_base_times
                                .iter()
                                .rposition(|&ft| ft <= tv + 1e-12);
                            let val = match (eff_stat, pos) {
                                ("basesurv", Some(i)) => s0_vec[i],
                                ("basesurv", None) => 1.0,
                                ("basechazard", Some(i)) => cum_vec[i],
                                ("basechazard", None) => 0.0,
                                ("basehc", Some(i)) => {
                                    if (sub.cox_base_times[i] - tv).abs() < 1e-12 {
                                        h0_vec[i]
                                    } else {
                                        0.0
                                    }
                                }
                                ("basehc", None) => 0.0,
                                _ => f64::NAN,
                            };
                            return if val.is_finite() { Cell::Number(val) } else { Cell::Missing };
                        }
                        let Some(xb) = sub.predict_xb(ds, r, postselection, nooffset || eff_stat == "ir") else {
                            return Cell::Missing;
                        };
                        let y = match eff_stat {
                            "xb" => xb,
                            "pr" => match sub.model {
                                LassoModel::Probit => normal_cdf(xb),
                                _ => 1.0 / (1.0 + (-xb).exp()),
                            },
                            "n" | "ir" | "hr" => xb.clamp(-50.0, 50.0).exp(),
                            _ => xb,
                        };
                        if y.is_finite() { Cell::Number(y) } else { Cell::Missing }
                    })
                    .collect()
            } else {
                // Inferential lasso: predict defaults to xb of variables of interest (no constant!)
                let meta = state.inference.as_ref().unwrap();
                (0..ds.row_count())
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        let mut xb = 0.0;
                        for (j, sp) in meta.voi_specs.iter().enumerate() {
                            let Some(xv) = sp.eval_on_dataset(ds, r) else {
                                return Cell::Missing;
                            };
                            xb += meta.e_b[j] * xv;
                        }
                        Cell::Number(xb)
                    })
                    .collect()
            }
        };
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        ds_mut.add_variable(newvar, storage_type, vals)?;
        Ok(())
    }
}

fn cmd_is_iv(cmd: LassoCmdKind) -> bool {
    cmd.is_iv()
}

fn abbreviate(s: &str, max_len: usize) -> String {
    if s.chars().count() <= max_len {
        s.to_string()
    } else {
        s.chars().take(max_len).collect()
    }
}

fn lookup_value_label(ds: &Dataset, col: usize, val: f64) -> Option<String> {
    let vlbl_name = &ds.variables[col].value_label;
    if vlbl_name.is_empty() || val.fract() != 0.0 {
        return None;
    }
    let iv = val as i32;
    let set = ds.value_labels.iter().find(|s| s.name() == vlbl_name)?;
    set.entries()
        .iter()
        .find(|e| e.value() == iv)
        .map(|e| e.label().to_string())
}

fn spec_to_design_term(ds: &Dataset, spec: &LassoTermSpec) -> DesignTerm {
    match spec {
        LassoTermSpec::Continuous(nm) => {
            DesignTerm::Continuous(ds.variable_index(nm).unwrap_or(0))
        }
        LassoTermSpec::Indicator { var, level } => DesignTerm::Indicator {
            col: ds.variable_index(var).unwrap_or(0),
            level: *level,
        },
        LassoTermSpec::Product(parts) => DesignTerm::Product(
            parts.iter().map(|p| spec_to_design_term(ds, p)).collect(),
        ),
    }
}
