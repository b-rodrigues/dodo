//! Interpreter handlers for Stata 19 Financial Statistics commands (`[FIN]`):
//! `finreturns`, `finportfolio`, `finsummarize`, `finregress capm`,
//! `finregress fmb`, `finvalrisk`, `estat grstest`, and CAPM `predict`.

use std::collections::HashMap;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::expression::format_with_stata_fmt_in_dir;
use crate::fin::{
    compute_capm, compute_finsummarize, compute_fmb, compute_grstest, compute_portfolio,
    compute_return_value, default_annual_freq, normal_var_quantile, stata_pctile, std_ged_quantile,
    std_t_quantile, CapmResult, FinVceSpec, FinWeightKind, HacKernel, PortfolioMethod, ReturnKind,
};
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::output::println;
use crate::regression::{expand_rhs_design_with_cons, normal_cdf, normal_inv_cdf, t_inv_cdf, t_two_sided_p, DesignTerm};
use crate::ts_models::{diff_grid, fit_arch, fit_arima, fit_ewma, integrate_grid, var_normal_z, ArchDist};

use super::coef_table::fmt_g;
use super::options::ParsedOptions;
use super::parser::{split_qualifiers, split_word, strip_quotes};
use super::{expand_varlist_columns, split_names, Interpreter};

#[derive(Debug, Clone)]
pub(crate) struct LastCapmState {
    pub(super) result: CapmResult,
    pub(super) depvars: Vec<String>,
    pub(super) indepvars_all: Vec<String>,   // raw names in design order (no _cons)
    pub(super) indep_design_terms: Option<Vec<DesignTerm>>,
    pub(super) indepvars_adj: Vec<String>,
    #[allow(dead_code)]
    pub(super) indepvars_unadj: Vec<String>,
    pub(super) rfrate: Option<String>,
    #[allow(dead_code)]
    pub(super) tmins: String,
    #[allow(dead_code)]
    pub(super) tmaxs: String,
    pub(super) tvar: String,
    pub(super) delta: f64,
}

// ---------------------------------------------------------------------------
// Parsing helpers
// ---------------------------------------------------------------------------

pub(super) fn split_top_comma(s: &str) -> (&str, &str) {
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

pub(super) fn split_top_options(opts_raw: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    let mut in_quote = false;
    for ch in opts_raw.chars() {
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
                let t = cur.trim();
                if !t.is_empty() {
                    out.push(t.to_string());
                }
                cur.clear();
            }
            _ => cur.push(ch),
        }
    }
    let t = cur.trim();
    if !t.is_empty() {
        out.push(t.to_string());
    }
    out
}

pub(super) fn opt_name_and_arg(tok: &str) -> (String, Option<String>) {
    let t = tok.trim();
    if let Some(pos) = t.find('(') {
        if t.ends_with(')') {
            let name = t[..pos].trim().to_ascii_lowercase();
            let inner = t[pos + 1..t.len() - 1].trim().to_string();
            return (name, Some(inner));
        }
    }
    (t.to_ascii_lowercase(), None)
}

fn parse_fin_vce(raw: &str) -> Result<FinVceSpec, String> {
    let toks = split_top_options(raw.trim());
    if toks.is_empty() {
        return Err(rc_err(198, "vce() requires a variance type"));
    }
    let first = toks[0].to_ascii_lowercase();
    match first.as_str() {
        "robust" | "r" | "rob" | "robu" | "robus" => Ok(FinVceSpec::Robust),
        "unadjusted" | "unadj" | "unad" | "un" => Ok(FinVceSpec::Unadjusted),
        "cluster" | "cl" | "clu" | "clus" | "clust" | "cluste" => {
            let cv = toks.get(1).ok_or_else(|| rc_err(198, "vce(cluster) requires a variable name"))?;
            Ok(FinVceSpec::Cluster(cv.clone()))
        }
        "hac" => {
            let k_raw = toks.get(1).ok_or_else(|| rc_err(198, "vce(hac) requires a kernel name"))?;
            let kernel = HacKernel::parse(k_raw).map_err(|e| rc_err(198, e))?;
            if let Some(third) = toks.get(2) {
                if third.eq_ignore_ascii_case("opt") {
                    let tune = toks.get(3).map(|s| s.parse::<f64>()).transpose().map_err(|_| rc_err(198, "invalid HAC opt tuning parameter"))?;
                    Ok(FinVceSpec::Hac { kernel, lag: None, opt_nw: true, opt_tune: tune })
                } else {
                    let lag = third.parse::<usize>().map_err(|_| rc_err(198, format!("invalid HAC lag '{third}'")))?;
                    Ok(FinVceSpec::Hac { kernel, lag: Some(lag), opt_nw: false, opt_tune: None })
                }
            } else {
                Ok(FinVceSpec::Hac { kernel, lag: None, opt_nw: false, opt_tune: None })
            }
        }
        other => Err(rc_err(198, format!("vce({other}) is not supported"))),
    }
}

fn strip_weight_clause(main: &str) -> Result<(String, Option<(String, String)>), String> {
    if let (Some(lb), Some(rb)) = (main.find('['), main.rfind(']')) {
        if rb > lb {
            let before = main[..lb].trim();
            let after = main[rb + 1..].trim();
            let inside = main[lb + 1..rb].trim();
            if let Some((wt, wexp)) = inside.split_once('=') {
                let wt_low = wt.trim().to_ascii_lowercase();
                let canon = match wt_low.as_str() {
                    "aweight" | "aw" | "aweights" => "aweight",
                    "fweight" | "fw" | "fweights" => "fweight",
                    "pweight" | "pw" | "pweights" => "pweight",
                    "iweight" | "iw" | "iweights" => "iweight",
                    _ => return Err(rc_err(198, format!("invalid weight type '{wt}'"))),
                };
                let rest = if after.is_empty() {
                    before.to_string()
                } else {
                    format!("{before} {after}")
                };
                return Ok((rest, Some((canon.to_string(), wexp.trim().to_string()))));
            }
        }
    }
    Ok((main.to_string(), None))
}

fn format_time_val(val: f64, tvar_fmt: &str, cwd: &std::path::Path) -> String {
    if !tvar_fmt.is_empty() && tvar_fmt.starts_with('%') && (tvar_fmt.contains('t') || tvar_fmt.ends_with('d')) {
        format_with_stata_fmt_in_dir(val, tvar_fmt, Some(cwd))
    } else {
        fmt_g(val, 10)
    }
}

pub(super) fn make_b_v_matrices(
    b: &[f64],
    v: &[Vec<f64>],
    labels: &[(String, String)],
) -> (StataMatrix, StataMatrix) {
    let p = b.len();
    let mut b_mat = StataMatrix::new(1, p, b.to_vec());
    b_mat.row_names = vec!["y1".to_string()];
    b_mat.col_eqs = labels.iter().map(|(e, _)| e.clone()).collect();
    b_mat.col_names = labels.iter().map(|(_, c)| c.clone()).collect();

    let mut v_flat = Vec::with_capacity(p * p);
    for row in v {
        v_flat.extend_from_slice(row);
    }
    let mut v_mat = StataMatrix::new(p, p, v_flat);
    v_mat.row_eqs = b_mat.col_eqs.clone();
    v_mat.row_names = b_mat.col_names.clone();
    v_mat.col_eqs = b_mat.col_eqs.clone();
    v_mat.col_names = b_mat.col_names.clone();
    (b_mat, v_mat)
}

pub(super) fn make_r_table(
    b: &[f64],
    v: &[Vec<f64>],
    labels: &[(String, String)],
    level: f64,
    df_t: Option<f64>,
) -> StataMatrix {
    let p = b.len();
    let alpha = 1.0 - level / 100.0;
    let crit = match df_t {
        Some(df) => t_inv_cdf(1.0 - 0.5 * alpha, df),
        None => normal_inv_cdf(1.0 - 0.5 * alpha),
    };
    let rnames = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"];
    let mut data = vec![0.0; 9 * p];
    for j in 0..p {
        let bj = b[j];
        let sej = v[j][j].max(0.0).sqrt();
        let zj = if sej > 0.0 { bj / sej } else { f64::NAN };
        let is_sigma = (labels[j].0 == "/" && labels[j].1 == "sigma") || labels[j].1 == "/sigma";
        let pj = if zj.is_finite() {
            if is_sigma {
                1.0 - normal_cdf(zj.abs())
            } else {
                match df_t {
                    Some(df) => t_two_sided_p(zj.abs(), df),
                    None => 2.0 * (1.0 - normal_cdf(zj.abs())),
                }
            }
        } else {
            f64::NAN
        };
        let ll = if is_sigma {
            (bj - crit * sej).max(0.0)
        } else {
            bj - crit * sej
        };
        let ul = bj + crit * sej;
        data[j] = bj;
        data[p + j] = sej;
        data[2 * p + j] = zj;
        data[3 * p + j] = pj;
        data[4 * p + j] = ll;
        data[5 * p + j] = ul;
        data[6 * p + j] = df_t.unwrap_or(f64::NAN);
        data[7 * p + j] = crit;
        data[8 * p + j] = 0.0;
    }
    let mut m = StataMatrix::new(9, p, data);
    m.row_names = rnames.iter().map(|s| s.to_string()).collect();
    m.col_eqs = labels.iter().map(|(e, _)| e.clone()).collect();
    m.col_names = labels.iter().map(|(_, c)| c.clone()).collect();
    m
}

fn fmt_coef_cell(val: f64, digits: usize) -> String {
    if !val.is_finite() {
        return ".".to_string();
    }
    if val == 0.0 {
        return "0".to_string();
    }
    let a = val.abs();
    if a >= 1e7 || a < 1e-4 {
        format!("{val:.4e}")
    } else {
        let s = format!("{val:.digits$}");
        let s = if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        };
        // Match Stata style: strip leading zero before decimal point for |x| < 1
        if let Some(rest) = s.strip_prefix("0.") {
            format!(".{rest}")
        } else if let Some(rest) = s.strip_prefix("-0.") {
            format!("-.{rest}")
        } else {
            s
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn print_multi_eq_table(
    b: &[f64],
    v: &[Vec<f64>],
    labels: &[(String, String)],
    level: f64,
    vce_label: &str,
    stat_col: &str, // "z" or "t"
    df_t: Option<f64>,
    coeflegend: bool,
    lhs_header: &str,
) {
    let alpha = 1.0 - level / 100.0;
    let crit = match df_t {
        Some(df) => t_inv_cdf(1.0 - 0.5 * alpha, df),
        None => normal_inv_cdf(1.0 - 0.5 * alpha),
    };
    let lvl_s = if (level - level.round()).abs() < 1e-9 {
        format!("{:.0}", level)
    } else {
        format!("{}", level)
    };
    println!();
    if coeflegend {
        println!("{:>14} | Coefficient  Legend", lhs_header);
        println!("---------------+----------------------------------------------------------------");
    } else {
        if !vce_label.is_empty() {
            println!("{:>14} | {:>31}", "", vce_label);
        }
        println!(
            "{:>14} | Coefficient  std. err.      {}    P>|{}|     [{lvl_s}% conf. interval]",
            lhs_header, stat_col, stat_col
        );
        println!("---------------+----------------------------------------------------------------");
    }
    let mut prev_eq: Option<&str> = None;
    for (j, (eq, col)) in labels.iter().enumerate() {
        if prev_eq != Some(eq.as_str()) {
            if prev_eq.is_some() {
                println!("---------------+----------------------------------------------------------------");
            }
            if !eq.is_empty() {
                println!("{:<14} |", eq);
            }
            prev_eq = Some(eq.as_str());
        }
        let bj = b[j];
        let sej = v[j][j].max(0.0).sqrt();
        if coeflegend {
            let leg = if eq.is_empty() {
                format!("_b[{col}]")
            } else {
                format!("_b[{eq}:{col}]")
            };
            println!("{:>14} | {:>10}  {leg}", col, fmt_coef_cell(bj, 7));
        } else {
            let is_sigma = (eq == "/" && col == "sigma") || col == "/sigma";
            let zj = if sej > 0.0 { bj / sej } else { f64::NAN };
            let pj = if zj.is_finite() {
                if is_sigma {
                    1.0 - normal_cdf(zj.abs())
                } else {
                    match df_t {
                        Some(df) => t_two_sided_p(zj.abs(), df),
                        None => 2.0 * (1.0 - normal_cdf(zj.abs())),
                    }
                }
            } else {
                f64::NAN
            };
            let ll = if is_sigma {
                (bj - crit * sej).max(0.0)
            } else {
                bj - crit * sej
            };
            let ul = bj + crit * sej;
            println!(
                "{:>14} | {:>10}  {:>9}  {:>6.2}   {:>6.3}    {:>10}  {:>10}",
                col,
                fmt_coef_cell(bj, 7),
                fmt_coef_cell(sej, 7),
                zj,
                pj,
                fmt_coef_cell(ll, 7),
                fmt_coef_cell(ul, 7)
            );
        }
    }
    println!("--------------------------------------------------------------------------------");
}

pub(super) fn get_ts_delta(interp: &Interpreter) -> f64 {
    if let Some(ds) = interp.dataset.as_ref() {
        if let Some(d) = ds
            .characteristics
            .iter()
            .find(|c| {
                matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && c.name() == "_TSdelta"
            })
            .and_then(|c| c.value().trim().parse::<f64>().ok())
            .filter(|&d| d > 0.0 && d.is_finite())
        {
            return d;
        }
    }
    match interp.r_results.get("tdelta") {
        Some(Cell::Number(d)) if *d > 0.0 && d.is_finite() => *d,
        _ => 1.0,
    }
}

fn format_sample_and_delta(interp: &Interpreter) -> Result<(String, String, f64), String> {
    let tvar = interp
        .time_var
        .clone()
        .ok_or_else(|| rc_err(459, "time variable not set; use tsset"))?;
    if interp.panel_var.is_some() {
        return Err(rc_err(451, "command not allowed with panel data"));
    }
    let ds = interp
        .dataset
        .as_ref()
        .ok_or_else(|| rc_err(3, "no data in memory"))?;
    let tcol = ds.column_index(&tvar)?;
    let tfmt = ds.variables[tcol].format.clone();
    let delta = get_ts_delta(interp);
    Ok((tvar, tfmt, delta))
}

/// Evaluate a list of variable/TS-operator tokens row-by-row on the dataset.
pub(super) fn eval_var_or_ts_col(
    ds: &Dataset,
    tvar: &str,
    panel_var: Option<&str>,
    delta: f64,
    token: &str,
) -> Result<(String, String, Vec<Option<f64>>), String> {
    let t = token.trim();
    if let Some((op, order, base)) = crate::dataset::parse_ts_op(t) {
        let base_idx = ds.column_index(base)?;
        let t_idx = ds.column_index(tvar)?;
        let p_idx = match panel_var {
            Some(pv) => Some(ds.column_index(pv)?),
            None => None,
        };
        let eff_delta = if delta > 0.0 && delta.is_finite() { delta } else { 1.0 };
        let int_delta = (eff_delta - eff_delta.round()).abs() < 1e-9;
        let delta_i = eff_delta.round().max(1.0) as i64;
        let time_key = |tv: f64| -> i64 {
            if int_delta {
                tv.round() as i64
            } else {
                (tv / eff_delta).round() as i64
            }
        };
        let step_mul = if int_delta { delta_i } else { 1 };
        let n = ds.row_count();
        let mut pmap: HashMap<(String, i64), usize> = if p_idx.is_some() {
            HashMap::with_capacity(n)
        } else {
            HashMap::new()
        };
        let mut tmap: HashMap<i64, usize> = if p_idx.is_none() {
            HashMap::with_capacity(n)
        } else {
            HashMap::new()
        };
        for (r, row) in ds.rows.iter().enumerate() {
            if let Some(tv) = row[t_idx].as_number() {
                let tk = time_key(tv);
                if let Some(pi) = p_idx {
                    let pk = super::format_cell_for_display(&row[pi]);
                    pmap.insert((pk, tk), r);
                } else {
                    tmap.insert(tk, r);
                }
            }
        }
        let mut vals = Vec::with_capacity(n);
        for r in 0..n {
            let Some(tv) = ds.rows[r][t_idx].as_number() else {
                vals.push(None);
                continue;
            };
            let ti = time_key(tv);
            let pk_opt = p_idx.map(|pi| super::format_cell_for_display(&ds.rows[r][pi]));
            let get_at = |offset: i64| -> Option<f64> {
                let target_t = ti + offset * step_mul;
                let ri = if let Some(ref pk) = pk_opt {
                    pmap.get(&(pk.clone(), target_t))
                } else {
                    tmap.get(&target_t)
                };
                ri.and_then(|&idx| ds.rows[idx][base_idx].as_number())
            };
            let v = match op {
                'L' => get_at(-(order as i64)),
                'F' => get_at(order as i64),
                'D' => {
                    let mut acc = 0.0;
                    let mut ok = true;
                    for j in 0..=order {
                        if let Some(vj) = get_at(-(j as i64)) {
                            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                            let mut binom = 1.0;
                            for k in 0..j {
                                binom *= (order - k) as f64 / (k + 1) as f64;
                            }
                            acc += sign * binom * vj;
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    ok.then_some(acc)
                }
                'S' => match (get_at(0), get_at(-(order as i64))) {
                    (Some(a), Some(b)) => Some(a - b),
                    _ => None,
                },
                _ => None,
            };
            vals.push(v);
        }
        let vname = ds.variables[base_idx].name.clone();
        let lbl = if ds.variables[base_idx].label.is_empty() {
            t.to_string()
        } else {
            ds.variables[base_idx].label.clone()
        };
        Ok((format!("{op}{}.{vname}", if order == 1 { String::new() } else { order.to_string() }), lbl, vals))
    } else {
        let idx = ds.column_index(t)?;
        let vals: Vec<Option<f64>> = ds.rows.iter().map(|r| r[idx].as_number()).collect();
        Ok((ds.variables[idx].name.clone(), ds.variables[idx].label.clone(), vals))
    }
}

type TsVarCol = (String, String, Vec<Option<f64>>);

fn expand_ts_or_varlist(
    ds: &Dataset,
    tvar: &str,
    panel_var: Option<&str>,
    delta: f64,
    raw: &str,
) -> Result<Vec<TsVarCol>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        if crate::dataset::parse_ts_op(tok).is_some() {
            out.push(eval_var_or_ts_col(ds, tvar, panel_var, delta, tok)?);
        } else {
            let cols = expand_varlist_columns(ds, tok)?;
            for c in cols {
                let vals = ds.rows.iter().map(|r| r[c].as_number()).collect();
                out.push((ds.variables[c].name.clone(), ds.variables[c].label.clone(), vals));
            }
        }
    }
    Ok(out)
}

fn parse_adj_spec(raw: &str) -> Result<(Option<f64>, Option<String>), String> {
    let t = strip_quotes(raw.trim());
    if let Ok(v) = t.parse::<f64>() {
        if !v.is_finite() {
            return Err(rc_err(198, format!("invalid adjustment value '{t}'")));
        }
        Ok((Some(v), None))
    } else if !t.is_empty() {
        Ok((None, Some(t.to_string())))
    } else {
        Err(rc_err(198, "adjustment option requires a number or variable name"))
    }
}

fn extract_dep_indep_eq(main: &str) -> Result<(String, String), String> {
    let (lhs, rhs) = main
        .split_once('=')
        .ok_or_else(|| rc_err(198, "syntax requires depvars = indepvars"))?;
    Ok((lhs.trim().to_string(), rhs.trim().to_string()))
}

fn extract_dep_indep_eq_opt(main: &str) -> (String, String) {
    match main.split_once('=') {
        Some((lhs, rhs)) => (lhs.trim().to_string(), rhs.trim().to_string()),
        None => (main.trim().to_string(), String::new()),
    }
}

fn join_comma_and(items: &[String]) -> String {
    match items.len() {
        0 => String::new(),
        1 => items[0].clone(),
        2 => format!("{} and {}", items[0], items[1]),
        _ => {
            let head = items[..items.len() - 1].join(", ");
            format!("{head}, and {}", items[items.len() - 1])
        }
    }
}

fn cap_first(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        None => String::new(),
        Some(f) => f.to_uppercase().collect::<String>() + c.as_str(),
    }
}

fn print_notes_wrapped(lines: &[String]) {
    for (i, ln) in lines.iter().enumerate() {
        if i == 0 {
            println!("Notes: {ln}");
        } else {
            println!("       {ln}");
        }
    }
}

fn parse_percentiles_or_levels(
    pct_raw: Option<String>,
    lvl_raw: Option<String>,
) -> Result<(Vec<f64>, bool), String> {
    if pct_raw.is_some() && lvl_raw.is_some() {
        return Err(rc_err(198, "percentiles() and levels() may not be combined"));
    }
    if let Some(lr) = lvl_raw {
        let nums = super::parse_numlist(&lr)?;
        let mut out = Vec::new();
        for s in nums {
            let v: f64 = s.parse().map_err(|_| rc_err(198, format!("invalid level '{s}'")))?;
            if !(0.0 < v && v < 100.0) {
                return Err(rc_err(198, format!("level {v} must be between 0 and 100")));
            }
            out.push(100.0 - v);
        }
        Ok((out, true))
    } else if let Some(pr) = pct_raw {
        let nums = super::parse_numlist(&pr)?;
        let mut out = Vec::new();
        for s in nums {
            let v: f64 = s.parse().map_err(|_| rc_err(198, format!("invalid percentile '{s}'")))?;
            if !(0.0 < v && v < 100.0) {
                return Err(rc_err(198, format!("percentile {v} must be between 0 and 100")));
            }
            out.push(v);
        }
        Ok((out, false))
    } else {
        Ok((vec![5.0], false))
    }
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // finreturns
    // -----------------------------------------------------------------------
    pub(super) fn exec_finreturns(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_top_comma(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let (tvar, tfmt, delta) = format_sample_and_delta(self)?;

        #[derive(Clone)]
        struct RetSpec {
            kind: ReturnKind,
            arg: Option<String>,
            mult: Option<String>,
            add: Option<String>,
            numbered: bool,
        }

        let mut specs: Vec<RetSpec> = Vec::new();
        let mut replace = false;
        let mut global_mult: Option<String> = None;
        let mut global_add: Option<String> = None;
        let mut annual_freq_opt: Option<f64> = None;
        let mut ceiling = false;
        let mut preview_spec: Option<String> = None;
        let mut nopreview = false;
        let mut global_numbered = false;
        let mut stlabel = false;
        let mut use_float = false;

        for tok in split_top_options(options_raw) {
            let (name, arg_opt) = opt_name_and_arg(&tok);
            let kind_opt = match name.as_str() {
                "simple" => Some(ReturnKind::Simple),
                "ratio" => Some(ReturnKind::Ratio),
                "fdiff" => Some(ReturnKind::Fdiff),
                "log" => Some(ReturnKind::Log),
                "annual" => Some(ReturnKind::Annual),
                "logannual" => Some(ReturnKind::LogAnnual),
                _ => None,
            };
            if let Some(kind) = kind_opt {
                let mut rs = RetSpec {
                    kind,
                    arg: None,
                    mult: None,
                    add: None,
                    numbered: false,
                };
                if let Some(inner) = arg_opt {
                    let (lhs, ropts) = split_top_comma(&inner);
                    if !lhs.trim().is_empty() {
                        rs.arg = Some(lhs.trim().to_string());
                    }
                    for ro in split_top_options(ropts) {
                        let (rn, ra) = opt_name_and_arg(&ro);
                        match rn.as_str() {
                            "multiply" => rs.mult = ra,
                            "add" => rs.add = ra,
                            "numbered" => rs.numbered = true,
                            other => return Err(rc_err(198, format!("unknown {name}() suboption '{other}'"))),
                        }
                    }
                }
                if rs.mult.is_some() && rs.add.is_some() {
                    return Err(rc_err(198, "multiply() and add() may not be combined"));
                }
                specs.push(rs);
                continue;
            }
            match name.as_str() {
                "replace" => replace = true,
                "multiply" => global_mult = Some(arg_opt.ok_or_else(|| rc_err(198, "multiply() requires an argument"))?),
                "add" => global_add = Some(arg_opt.ok_or_else(|| rc_err(198, "add() requires an argument"))?),
                "annualfreq" => {
                    let s = arg_opt.ok_or_else(|| rc_err(198, "annualfreq() requires an integer"))?;
                    let v: f64 = s.parse().map_err(|_| rc_err(198, format!("invalid annualfreq({s})")))?;
                    if v <= 0.0 || !v.is_finite() {
                        return Err(rc_err(198, "annualfreq() must be positive"));
                    }
                    annual_freq_opt = Some(v);
                }
                "ceiling" => ceiling = true,
                "preview" => preview_spec = arg_opt,
                "nopreview" => nopreview = true,
                "numbered" => global_numbered = true,
                "stlabel" => stlabel = true,
                "float" => use_float = true,
                other => return Err(rc_err(198, format!("option {other} not allowed in finreturns"))),
            }
        }

        if global_mult.is_some() && global_add.is_some() {
            return Err(rc_err(198, "options multiply() and add() may not be combined"));
        }
        if specs.is_empty() {
            specs.push(RetSpec {
                kind: ReturnKind::Simple,
                arg: None,
                mult: None,
                add: None,
                numbered: false,
            });
        }
        for rs in &specs {
            if (global_mult.is_some() || global_add.is_some()) && (rs.mult.is_some() || rs.add.is_some()) {
                return Err(rc_err(198, "cannot combine global and option-specific multiply()/add()"));
            }
        }

        let annual_freq = annual_freq_opt.unwrap_or_else(|| default_annual_freq(&tfmt, delta, ceiling));

        let (src_names, new_cols, all_newvars, per_type_vars, r_meta, preview_rows) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let src_cols = expand_varlist_columns(ds, &var_part)?;
            if src_cols.is_empty() {
                return Err(rc_err(198, "finreturns requires at least one variable"));
            }
            let src_names: Vec<String> = src_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            let n_src = src_cols.len();
            let n_rows = ds.row_count();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let t_idx = ds.column_index(&tvar)?;

            // Build time lookup map (keyed by rounded integer or step index when delta is fractional)
            let eff_delta = if delta > 0.0 && delta.is_finite() { delta } else { 1.0 };
            let int_delta = (eff_delta - eff_delta.round()).abs() < 1e-9;
            let delta_i = eff_delta.round().max(1.0) as i64;
            let time_key = |tv: f64| -> i64 {
                if int_delta {
                    tv.round() as i64
                } else {
                    (tv / eff_delta).round() as i64
                }
            };
            let step_back = if int_delta { delta_i } else { 1 };
            let mut tmap: HashMap<i64, usize> = HashMap::with_capacity(n_rows);
            for (r, row) in ds.rows.iter().enumerate() {
                if let Some(tv) = row[t_idx].as_number() {
                    tmap.insert(time_key(tv), r);
                }
            }

            let mut new_cols: Vec<(String, String, Vec<Cell>)> = Vec::new();
            let mut all_newvars = Vec::new();
            let mut seen_newvars: std::collections::HashSet<String> = std::collections::HashSet::new();
            let mut per_type_vars: Vec<(&'static str, Vec<String>)> = Vec::new();
            let mut per_var_generated: Vec<Vec<String>> = vec![Vec::new(); n_src];
            let mut r_meta: Vec<(String, String)> = Vec::new();

            for rs in &specs {
                let numbered = rs.numbered || global_numbered;
                let names: Vec<String> = match &rs.arg {
                    None => {
                        if numbered {
                            (1..=n_src).map(|i| format!("{}{i}", rs.kind.default_stub())).collect()
                        } else {
                            src_names.iter().map(|vn| format!("{}{vn}", rs.kind.default_stub())).collect()
                        }
                    }
                    Some(arg) => {
                        let toks: Vec<&str> = arg.split_whitespace().collect();
                        if toks.len() == n_src {
                            toks.into_iter().map(|s| s.to_string()).collect()
                        } else if toks.len() == 1 {
                            let stub = toks[0];
                            if n_src == 1 {
                                vec![stub.to_string()]
                            } else if numbered {
                                (1..=n_src).map(|i| format!("{stub}{i}")).collect()
                            } else {
                                src_names.iter().map(|vn| format!("{stub}{vn}")).collect()
                            }
                        } else {
                            return Err(rc_err(
                                198,
                                format!("{}() expects 1 stub or {n_src} variable names", rs.kind.key()),
                            ));
                        }
                    }
                };
                for nm in &names {
                    if !seen_newvars.insert(nm.to_ascii_lowercase()) {
                        return Err(rc_err(110, format!("variable {nm} specified more than once")));
                    }
                    if ds.variable_index(nm).is_some() && !replace {
                        return Err(rc_err(110, format!("variable {nm} already defined")));
                    }
                }
                let eff_mult = rs.mult.as_deref().or(global_mult.as_deref());
                let eff_add = rs.add.as_deref().or(global_add.as_deref());
                if let Some(m) = rs.mult.as_deref() {
                    r_meta.push((format!("{}_multiply", rs.kind.key()), m.to_string()));
                }
                if let Some(a) = rs.add.as_deref() {
                    r_meta.push((format!("{}_add", rs.kind.key()), a.to_string()));
                }
                let (m_scalar, m_col) = match eff_mult {
                    Some(s) => {
                        let (sc, vn) = parse_adj_spec(s)?;
                        let ci = match vn {
                            Some(name) => Some(ds.column_index(&name)?),
                            None => None,
                        };
                        (sc, ci)
                    }
                    None => (None, None),
                };
                let (a_scalar, a_col) = match eff_add {
                    Some(s) => {
                        let (sc, vn) = parse_adj_spec(s)?;
                        let ci = match vn {
                            Some(name) => Some(ds.column_index(&name)?),
                            None => None,
                        };
                        (sc, ci)
                    }
                    None => (None, None),
                };

                for (i, &sc) in src_cols.iter().enumerate() {
                    let mut cells = Vec::with_capacity(n_rows);
                    for (r, &sel) in mask.iter().enumerate().take(n_rows) {
                        if !sel {
                            cells.push(Cell::Missing);
                            continue;
                        }
                        let Some(tv) = ds.rows[r][t_idx].as_number() else {
                            cells.push(Cell::Missing);
                            continue;
                        };
                        let Some(&prev_r) = tmap.get(&(time_key(tv) - step_back)) else {
                            cells.push(Cell::Missing);
                            continue;
                        };
                        let (Some(prev), Some(curr)) = (ds.rows[prev_r][sc].as_number(), ds.rows[r][sc].as_number()) else {
                            cells.push(Cell::Missing);
                            continue;
                        };
                        let mv = if let Some(mc) = m_col {
                            match ds.rows[r][mc].as_number() {
                                Some(v) => Some(v),
                                None => { cells.push(Cell::Missing); continue; }
                            }
                        } else {
                            m_scalar
                        };
                        let av = if let Some(ac) = a_col {
                            match ds.rows[r][ac].as_number() {
                                Some(v) => Some(v),
                                None => { cells.push(Cell::Missing); continue; }
                            }
                        } else {
                            a_scalar
                        };
                        match compute_return_value(rs.kind, prev, curr, annual_freq, mv, av) {
                            Some(v) => cells.push(Cell::Number(v)),
                            None => cells.push(Cell::Missing),
                        }
                    }
                    let lbl = if stlabel {
                        rs.kind.stlabel(&src_names[i])
                    } else {
                        src_names[i].to_ascii_uppercase()
                    };
                    let new_name = names[i].clone();
                    per_var_generated[i].push(new_name.clone());
                    all_newvars.push(new_name.clone());
                    new_cols.push((new_name, lbl, cells));
                }
                per_type_vars.push((rs.kind.key(), names));
            }
            (src_names, new_cols, all_newvars, per_type_vars, r_meta, per_var_generated)
        };

        let store_type = if use_float { VariableType::Float } else { VariableType::Double };
        {
            let ds = self.dataset.as_mut().unwrap();
            for (name, lbl, cells) in new_cols {
                if replace && ds.variable_index(&name).is_some() {
                    let _ = ds.drop_variable(&name);
                }
                let final_cells = if use_float {
                    cells
                        .into_iter()
                        .map(|c| match c {
                            Cell::Number(v) => Cell::Number((v as f32) as f64),
                            other => other,
                        })
                        .collect()
                } else {
                    cells
                };
                ds.add_variable(name.clone(), store_type, final_cells)?;
                if let Some(v) = ds.variables.last_mut() {
                    v.label = lbl;
                    v.format = if use_float { "%9.0g".to_string() } else { "%10.0g".to_string() };
                }
            }
            self.data_changed = true;
        }

        // Stored results in r()
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("annualfreq".to_string(), Cell::Number(annual_freq));
        self.r_results.insert("ceiling".to_string(), Cell::Number(if ceiling { 1.0 } else { 0.0 }));
        self.r_results.insert("varlist".to_string(), Cell::String(src_names.join(" ")));
        self.r_results.insert("newvars".to_string(), Cell::String(all_newvars.join(" ")));
        for (k, vnames) in per_type_vars {
            self.r_results.insert(format!("{k}vars"), Cell::String(vnames.join(" ")));
        }
        if let Some(ref m) = global_mult {
            self.r_results.insert("multiply".to_string(), Cell::String(m.clone()));
        }
        if let Some(ref a) = global_add {
            self.r_results.insert("add".to_string(), Cell::String(a.clone()));
        }
        for (k, v) in r_meta {
            self.r_results.insert(k, Cell::String(v));
        }

        // Output
        if !quiet && !self.options.quiet {
            if let Some(ref m) = global_mult {
                println!("(all returns multiplied by {m})");
            } else if let Some(ref a) = global_add {
                println!("(all returns adjusted additively by {a})");
            }
            if specs.iter().any(|s| matches!(s.kind, ReturnKind::Annual | ReturnKind::LogAnnual)) {
                println!("(annualization frequency m = {})", fmt_g(annual_freq, 10));
            }
            let nouns: Vec<String> = specs.iter().map(|s| s.kind.title_noun().to_string()).collect();
            let noun_phrase = cap_first(&join_comma_and(&nouns));
            if nopreview {
                println!("{noun_phrase} returns generated for variables {}.", join_comma_and(&src_names));
            } else {
                for (i, sname) in src_names.iter().enumerate() {
                    if i > 0 {
                        println!();
                    }
                    println!("{noun_phrase} returns generated for variable {sname}:");
                    let list_cmd = if let Some(ref ps) = preview_spec {
                        let ps_t = ps.trim();
                        let ps_low = ps_t.to_ascii_lowercase();
                        let first_word = ps_low
                            .split(|c: char| c.is_whitespace() || c == '(' || c == ',')
                            .next()
                            .unwrap_or("");
                        let is_list_opt = matches!(
                            first_word,
                            "noobs"
                                | "clean"
                                | "table"
                                | "compress"
                                | "fast"
                                | "header"
                                | "noheader"
                                | "divider"
                                | "nodivider"
                                | "sep"
                                | "separator"
                                | "abbreviate"
                                | "abbrev"
                                | "abb"
                                | "string"
                                | "subvarname"
                                | "nolabel"
                                | "linesize"
                                | "sum"
                                | "mean"
                                | "n"
                        );
                        if ps_low.starts_with("in ") || ps_low.starts_with("if ") || ps_low.starts_with(',') {
                            format!("list {tvar} {sname} {} {ps_t}", preview_rows[i].join(" "))
                        } else if is_list_opt {
                            format!("list {tvar} {sname} {}, {ps_t}", preview_rows[i].join(" "))
                        } else {
                            format!("list {ps_t}")
                        }
                    } else {
                        let max_r = self.dataset.as_ref().map(|d| d.row_count().min(10)).unwrap_or(0);
                        format!("list {tvar} {sname} {} in 1/{}", preview_rows[i].join(" "), max_r.max(1))
                    };
                    self.exec_command_line(&list_cmd, false)?;
                }
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // finportfolio
    // -----------------------------------------------------------------------
    pub(super) fn exec_finportfolio(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_top_comma(rest.trim());
        let (method_raw, after_method) = split_word(main.trim());
        let method = match method_raw.to_ascii_lowercase().as_str() {
            "minvariance" | "minvar" => PortfolioMethod::MinVariance,
            "maxsharpe" => PortfolioMethod::MaxSharpe,
            "equal" => PortfolioMethod::Equal,
            "fixed" => PortfolioMethod::Fixed,
            other => return Err(rc_err(198, format!("unknown finportfolio method '{other}'"))),
        };
        let (var_part, qualifiers) = split_qualifiers(after_method)?;
        let (tvar, tfmt, delta) = format_sample_and_delta(self)?;

        let mut rfrate_var: Option<String> = None;
        let mut gen_var: Option<String> = None;
        let mut gen_label: Option<String> = None;
        let mut gen_replace = false;
        let mut novarlabel = false;
        let mut sort_mode: Option<String> = None;
        let mut target: Option<f64> = None;
        let mut noshort = false;
        let mut gamma_opt: Option<f64> = None;
        let mut at_raw: Option<String> = None;
        let mut nolog = false;
        let mut max_iter: usize = 500;
        let mut tol: f64 = 1e-10;

        for tok in split_top_options(options_raw) {
            let (name, arg_opt) = opt_name_and_arg(&tok);
            match name.as_str() {
                "rfrate" => rfrate_var = Some(arg_opt.ok_or_else(|| rc_err(198, "rfrate() requires a variable name"))?),
                "generate" | "gen" => {
                    let inner = arg_opt.ok_or_else(|| rc_err(198, "generate() requires a variable name"))?;
                    let (gn, gopts) = split_top_comma(&inner);
                    gen_var = Some(gn.trim().to_string());
                    for go in split_top_options(gopts) {
                        let (gnm, gar) = opt_name_and_arg(&go);
                        match gnm.as_str() {
                            "label" => gen_label = gar.map(|s| strip_quotes(&s).to_string()),
                            "replace" => gen_replace = true,
                            other => return Err(rc_err(198, format!("unknown generate() suboption '{other}'"))),
                        }
                    }
                }
                "novarlabel" => novarlabel = true,
                "sort" => {
                    let s = arg_opt
                        .ok_or_else(|| rc_err(198, "sort() requires ascending, descending, or alphabetical"))?
                        .trim()
                        .to_ascii_lowercase();
                    let canon = if s.len() >= 2 && "ascending".starts_with(&s) {
                        "ascending"
                    } else if !s.is_empty() && "descending".starts_with(&s) {
                        "descending"
                    } else if s.len() >= 2 && "alphabetical".starts_with(&s) {
                        "alphabetical"
                    } else {
                        return Err(rc_err(198, format!("invalid sort({s})")));
                    };
                    sort_mode = Some(canon.to_string());
                }
                "target" => {
                    let s = arg_opt.ok_or_else(|| rc_err(198, "target() requires a number"))?;
                    target = Some(s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid target({s})")))?);
                }
                "noshort" => noshort = true,
                "gamma" => {
                    let s = arg_opt.ok_or_else(|| rc_err(198, "gamma() requires a positive number"))?;
                    gamma_opt = Some(s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid gamma({s})")))?);
                }
                "at" => at_raw = Some(arg_opt.ok_or_else(|| rc_err(198, "at() requires weight specification"))?),
                "nolog" => nolog = true,
                "log" | "difficult" | "trace" | "gradient" | "showstep" | "hessian" | "nonrtolerance" => {}
                "iterate" => {
                    if let Some(s) = arg_opt {
                        max_iter = s.parse::<usize>().unwrap_or(300).max(1);
                    }
                }
                "tolerance" | "ltolerance" | "nrtolerance" => {
                    if let Some(s) = arg_opt {
                        if let Ok(v) = s.parse::<f64>() {
                            if v > 0.0 { tol = v; }
                        }
                    }
                }
                "technique" | "from" => {}
                other => return Err(rc_err(198, format!("option {other} not allowed in finportfolio"))),
            }
        }

        // Resolve varlist, sample, and data matrix
        let (var_names, var_labels, rows, rf_vals, rf_disp_mean, row_indices, tmin, tmax, fixed_w) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            if let Some(ref gv) = gen_var {
                if ds.variable_index(gv).is_some() && !gen_replace {
                    return Err(rc_err(110, format!("variable {gv} already defined")));
                }
            }
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.is_empty() {
                return Err(rc_err(198, "finportfolio requires at least one variable"));
            }
            let var_names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            let var_labels: Vec<String> = cols
                .iter()
                .map(|&c| {
                    if ds.variables[c].label.is_empty() {
                        ds.variables[c].name.clone()
                    } else {
                        ds.variables[c].label.clone()
                    }
                })
                .collect();
            let rf_col = match &rfrate_var {
                Some(rv) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, rv)?.2),
                None => None,
            };
            let t_col = ds.column_index(&tvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut rows = Vec::new();
            let mut rf_vals = Vec::new();
            let mut rf_all_sum = 0.0_f64;
            let mut rf_all_n = 0usize;
            let mut row_indices = Vec::new();
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Some(ref rfc) = rf_col {
                    if let Some(v) = rfc[r] {
                        rf_all_sum += v;
                        rf_all_n += 1;
                    }
                }
                let Some(tv) = ds.rows[r][t_col].as_number() else {
                    continue;
                };
                let mut rv = Vec::with_capacity(cols.len());
                let mut ok = true;
                for &c in &cols {
                    match ds.rows[r][c].as_number() {
                        Some(v) => rv.push(v),
                        None => { ok = false; break; }
                    }
                }
                if !ok {
                    continue;
                }
                if let Some(ref rfc) = rf_col {
                    match rfc[r] {
                        Some(v) => rf_vals.push(v),
                        None => continue,
                    }
                }
                if tv < tmin { tmin = tv; }
                if tv > tmax { tmax = tv; }
                rows.push(rv);
                row_indices.push(r);
            }
            if rows.len() < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }

            // Parse fixed weights if applicable
            let fixed_w = if method == PortfolioMethod::Fixed {
                let raw = at_raw.as_deref().ok_or_else(|| rc_err(198, "option at() required for finportfolio fixed"))?;
                let (at_main, at_opts) = split_top_comma(raw);
                let is_copy = at_opts.trim().eq_ignore_ascii_case("copy");
                let at_toks: Vec<&str> = at_main.split_whitespace().collect();
                let k = var_names.len();
                let mut fw = vec![0.0; k];
                if at_toks.is_empty() {
                    return Err(rc_err(198, "at() cannot be empty"));
                } else if at_toks.iter().all(|t| t.contains('=')) {
                    for pair in at_toks {
                        let (nm, val_s) = pair.split_once('=').unwrap();
                        let val: f64 = val_s.trim().parse().map_err(|_| rc_err(198, format!("invalid weight '{val_s}'")))?;
                        let pos = var_names
                            .iter()
                            .position(|v| v.eq_ignore_ascii_case(nm.trim()))
                            .ok_or_else(|| rc_err(111, format!("variable '{}' not in varlist", nm.trim())))?;
                        fw[pos] = val;
                    }
                } else if at_toks.len() == 1 && at_toks[0].parse::<f64>().is_err() {
                    let mat = resolve_matrix(at_toks[0], &self.matrices, &self.r_matrices, &self.e_matrices, self.last_regression.as_ref())
                        .ok_or_else(|| rc_err(111, format!("matrix '{}' not found", at_toks[0])))?;
                    if mat.rows != 1 && mat.cols != 1 {
                        return Err(rc_err(503, "conformability error: weight matrix must be a vector"));
                    }
                    let is_col_vec = mat.cols == 1 && mat.rows > 1;
                    let names = if is_col_vec { &mat.row_names } else { &mat.col_names };
                    let is_default_names = names.is_empty()
                        || names.iter().all(|c| {
                            (c.starts_with('c') || c.starts_with('r'))
                                && c.len() > 1
                                && c[1..].chars().all(|ch| ch.is_ascii_digit())
                        });
                    if is_copy || is_default_names {
                        if mat.data.len() != k {
                            return Err(rc_err(503, "conformability error: weight matrix length does not match varlist"));
                        }
                        fw[..k].copy_from_slice(&mat.data[..k]);
                    } else {
                        for (j, nm) in names.iter().enumerate() {
                            if let Some(pos) = var_names.iter().position(|v| v.eq_ignore_ascii_case(nm)) {
                                fw[pos] = mat.data[j];
                            } else if mat.data[j].abs() > 0.0 {
                                return Err(rc_err(
                                    111,
                                    format!("variable '{nm}' in at() not found in varlist"),
                                ));
                            }
                        }
                    }
                } else {
                    if at_toks.len() > k {
                        return Err(rc_err(
                            198,
                            format!("at() expects at most {k} weights, got {}", at_toks.len()),
                        ));
                    }
                    for (i, ts) in at_toks.iter().enumerate() {
                        fw[i] = ts.parse::<f64>().map_err(|_| rc_err(198, format!("invalid weight '{ts}'")))?;
                    }
                }
                Some(fw)
            } else {
                None
            };

            let rf_disp_mean = if rf_all_n > 0 {
                rf_all_sum / (rf_all_n as f64)
            } else {
                0.0
            };
            (var_names, var_labels, rows, rf_vals, rf_disp_mean, row_indices, tmin, tmax, fixed_w)
        };

        let rf_slice = if rfrate_var.is_some() { Some(rf_vals.as_slice()) } else { None };
        let res = compute_portfolio(
            method,
            &rows,
            rf_slice,
            target,
            noshort,
            gamma_opt,
            fixed_w.as_deref(),
            max_iter,
            tol,
        )
        .map_err(|e| rc_err(if noshort && target.is_some() { 498 } else { 198 }, e))?;

        if let Some(ref gv) = gen_var {
            let n_all = self.dataset.as_ref().unwrap().row_count();
            let mut cells = vec![Cell::Missing; n_all];
            for (idx, &r) in row_indices.iter().enumerate() {
                let pr: f64 = rows[idx].iter().zip(res.weights.iter()).map(|(x, w)| x * w).sum();
                cells[r] = Cell::Number(pr);
            }
            let ds = self.dataset.as_mut().unwrap();
            if gen_replace && ds.variable_index(gv).is_some() {
                let _ = ds.drop_variable(gv);
            }
            ds.add_variable(gv.clone(), VariableType::Double, cells)?;
            if let Some(v) = ds.variables.last_mut() {
                if let Some(ref lbl) = gen_label {
                    v.label = lbl.clone();
                }
                v.format = "%10.0g".to_string();
            }
            self.data_changed = true;
        }

        // Stored results in r()
        let mut b_mat = StataMatrix::new(1, var_names.len(), res.weights.clone());
        b_mat.row_names = vec!["weight".to_string()];
        b_mat.col_names = var_names.clone();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(rows.len() as f64));
        self.r_results.insert("rfrate".to_string(), Cell::Number(if rfrate_var.is_some() { rf_disp_mean } else { res.rf_mean }));
        if let Some(rt) = target {
            self.r_results.insert("target".to_string(), Cell::Number(rt));
        }
        self.r_results.insert("short".to_string(), Cell::Number(if noshort { 0.0 } else { 1.0 }));
        self.r_results.insert("tmin".to_string(), Cell::Number(tmin));
        self.r_results.insert("tmax".to_string(), Cell::Number(tmax));
        self.r_results.insert("return".to_string(), Cell::Number(res.portfolio_return));
        self.r_results.insert("var".to_string(), Cell::Number(res.portfolio_var));
        self.r_results.insert("sharpe".to_string(), Cell::Number(res.sharpe));
        if let Some(g) = res.gamma {
            self.r_results.insert("gamma".to_string(), Cell::Number(g));
        }
        self.r_results.insert("converged".to_string(), Cell::Number(if res.converged { 1.0 } else { 0.0 }));
        self.r_results.insert("method".to_string(), Cell::String(method.as_str().to_string()));
        if let Some(ref gv) = gen_var {
            self.r_results.insert("newvar".to_string(), Cell::String(gv.clone()));
        }
        self.r_matrices.insert("b".to_string(), b_mat);

        if !quiet && !self.options.quiet {
            if noshort && !nolog {
                for line in &res.iter_log {
                    println!("{line}");
                }
            }
            let title = match (method, target.is_some()) {
                (PortfolioMethod::MinVariance, false) => "Global minimum variance portfolio",
                (PortfolioMethod::MinVariance, true) => "Minimum variance portfolio with fixed return",
                (PortfolioMethod::MaxSharpe, _) => "Maximum Sharpe ratio portfolio",
                (PortfolioMethod::Equal, _) => "Equally weighted portfolio",
                (PortfolioMethod::Fixed, _) => "Fixed weights portfolio",
            };
            println!("{title}");
            if matches!(method, PortfolioMethod::MinVariance | PortfolioMethod::MaxSharpe) {
                println!(
                    "{}",
                    if noshort { "Short selling not allowed" } else { "Short selling allowed" }
                );
            }
            println!("Number of obs = {}", rows.len());
            println!(
                "Sample: {} thru {}",
                format_time_val(tmin, &tfmt, &self.cwd),
                format_time_val(tmax, &tfmt, &self.cwd)
            );
            println!();
            let mut order: Vec<usize> = (0..var_names.len()).collect();
            let disp_names: Vec<String> = if novarlabel { var_names.clone() } else { var_labels };
            match sort_mode.as_deref() {
                Some("ascending") => order.sort_by(|&a, &b| res.weights[a].total_cmp(&res.weights[b])),
                Some("descending") => order.sort_by(|&a, &b| res.weights[b].total_cmp(&res.weights[a])),
                Some("alphabetical") => order.sort_by(|&a, &b| disp_names[a].to_ascii_lowercase().cmp(&disp_names[b].to_ascii_lowercase())),
                _ => {}
            }
            let max_lbl = disp_names.iter().map(|s| s.len()).max().unwrap_or(8).max(12);
            println!("{:>max_lbl$} |     Weight", "");
            println!("{}+-----------", "-".repeat(max_lbl + 1));
            for i in order {
                println!("{:>max_lbl$} | {:>10}", disp_names[i], fmt_coef_cell(res.weights[i], 7));
            }
            println!();
            let fixed_note = if target.is_some() { " (fixed return)" } else { "" };
            let rf_note = match &rfrate_var {
                Some(rv) => format!(" ({rv})"),
                None => String::new(),
            };
            println!("Portfolio return    = {:.4}{fixed_note}", res.portfolio_return);
            println!("Portfolio std. dev. = {:.4}", res.portfolio_sd);
            println!("Risk-free rate      = {:.4}{rf_note}", if rfrate_var.is_some() { rf_disp_mean } else { res.rf_mean });
            println!("Sharpe ratio        = {:.4}", res.sharpe);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // finsummarize
    // -----------------------------------------------------------------------
    pub(super) fn exec_finsummarize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options_raw) = split_top_comma(rest.trim());
        let (main_nowt, weight_opt) = strip_weight_clause(main_raw)?;
        let (var_part, qualifiers) = split_qualifiers(&main_nowt)?;
        let (tvar, tfmt, delta) = format_sample_and_delta(self)?;
        let weight_kind = match weight_opt.as_ref().map(|(wt, _)| wt.as_str()) {
            None => FinWeightKind::None,
            Some("aweight") => FinWeightKind::Aweight,
            Some("fweight") => FinWeightKind::Fweight,
            Some(other) => {
                return Err(rc_err(101, format!("{other} not allowed in finsummarize")));
            }
        };

        let mut rfrate_var: Option<String> = None;
        let mut bench_var: Option<String> = None;
        let mut bench_adjust = false;
        let mut stats_opt: Option<Vec<String>> = None;
        let mut detail = false;
        let mut nodfk = false;
        let mut post = false;
        let mut vce_spec = FinVceSpec::Robust;
        let mut vce_given = false;
        let mut novarlabel = false;
        let mut coeflegend = false;

        for tok in split_top_options(options_raw) {
            let (name, arg_opt) = opt_name_and_arg(&tok);
            match name.as_str() {
                "rfrate" => rfrate_var = Some(arg_opt.ok_or_else(|| rc_err(198, "rfrate() requires a variable name"))?),
                "benchmark" => {
                    let inner = arg_opt.ok_or_else(|| rc_err(198, "benchmark() requires a variable name"))?;
                    let (bv, bo) = split_top_comma(&inner);
                    bench_var = Some(bv.trim().to_string());
                    let bo_t = bo.trim();
                    if bo_t.eq_ignore_ascii_case("adjust") {
                        bench_adjust = true;
                    } else if !bo_t.is_empty() {
                        return Err(rc_err(198, format!("invalid benchmark() suboption '{bo_t}'")));
                    }
                }
                "statistics" | "stat" | "stats" => {
                    let inner = arg_opt.ok_or_else(|| rc_err(198, "statistics() requires a list of statistics"))?;
                    let list: Vec<String> = inner.split_whitespace().map(|s| s.to_ascii_lowercase()).collect();
                    for s in &list {
                        if !matches!(s.as_str(), "sharpe" | "treynor" | "jensen" | "beta") {
                            return Err(rc_err(198, format!("unknown statistic '{s}' in statistics()")));
                        }
                    }
                    stats_opt = Some(list);
                }
                "detail" => detail = true,
                "nodfk" => nodfk = true,
                "post" => post = true,
                "vce" => {
                    let inner = arg_opt.ok_or_else(|| rc_err(198, "vce() requires a specification"))?;
                    let parsed = parse_fin_vce(&inner)?;
                    if matches!(parsed, FinVceSpec::Unadjusted) {
                        return Err(rc_err(198, "vce(unadjusted) not allowed in finsummarize"));
                    }
                    vce_spec = parsed;
                    vce_given = true;
                }
                "novarlabel" => novarlabel = true,
                "coeflegend" => coeflegend = true,
                other => return Err(rc_err(198, format!("option {other} not allowed in finsummarize"))),
            }
        }
        if !detail && (nodfk || post || vce_given || coeflegend) {
            return Err(rc_err(198, "options nodfk, post, vce(), and coeflegend require detail"));
        }
        if bench_adjust && rfrate_var.is_none() {
            return Err(rc_err(198, "benchmark(, adjust) requires rfrate()"));
        }
        if weight_kind == FinWeightKind::Fweight && matches!(vce_spec, FinVceSpec::Hac { .. }) {
            return Err(rc_err(101, "fweights not allowed with vce(hac)"));
        }

        let stat_flags: Vec<&str> = match &stats_opt {
            Some(list) => list.iter().map(|s| s.as_str()).collect(),
            None => {
                if bench_var.is_some() {
                    vec!["sharpe", "treynor", "jensen", "beta"]
                } else {
                    vec!["sharpe"]
                }
            }
        };

        let (var_names, var_labels, rows, rf_vals, bench_vals, wt_vals, cluster_ids, sample_mask, tmin, tmax) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let cols = expand_ts_or_varlist(ds, &tvar, None, delta, &var_part)?;
            if cols.is_empty() {
                return Err(rc_err(198, "finsummarize requires at least one variable"));
            }
            let rf_col = match &rfrate_var {
                Some(rv) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, rv)?.2),
                None => None,
            };
            let bm_col = match &bench_var {
                Some(bv) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, bv)?.2),
                None => None,
            };
            let wt_col = match &weight_opt {
                Some((_, wexp)) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, wexp)?.2),
                None => None,
            };
            let cl_idx = match &vce_spec {
                FinVceSpec::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let t_col = ds.column_index(&tvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut rows = Vec::new();
            let mut rf_vals = Vec::new();
            let mut bench_vals = Vec::new();
            let mut wt_vals = Vec::new();
            let mut cluster_ids = Vec::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                let mut rv = Vec::with_capacity(cols.len());
                let mut ok = true;
                for (_, _, vals) in &cols {
                    match vals[r] {
                        Some(v) => rv.push(v),
                        None => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                let rf_v = match &rf_col {
                    Some(rc) => match rc[r] { Some(v) => Some(v), None => continue },
                    None => None,
                };
                let bm_v = match &bm_col {
                    Some(bc) => match bc[r] { Some(v) => Some(v), None => continue },
                    None => None,
                };
                let wt_v = match &wt_col {
                    Some(wc) => match wc[r] {
                        Some(v) if v < 0.0 => return Err(rc_err(402, "negative weights encountered")),
                        Some(v) if weight_kind == FinWeightKind::Fweight && (v - v.round()).abs() > 1e-9 => {
                            return Err(rc_err(401, "may not use noninteger frequency weights"));
                        }
                        Some(0.0) => continue,
                        Some(v) => Some(v),
                        None => continue,
                    },
                    None => None,
                };
                if let Some(v) = rf_v { rf_vals.push(v); }
                if let Some(v) = bm_v { bench_vals.push(v); }
                if let Some(v) = wt_v { wt_vals.push(v); }
                if let Some(ci) = cl_idx {
                    cluster_ids.push(super::format_cell_for_display(&ds.rows[r][ci]));
                }
                sample_mask[r] = true;
                if tv < tmin { tmin = tv; }
                if tv > tmax { tmax = tv; }
                rows.push(rv);
            }
            if rows.len() < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            let vn: Vec<String> = cols.iter().map(|(n, _, _)| n.clone()).collect();
            let vl: Vec<String> = cols.iter().map(|(n, l, _)| if l.is_empty() { n.clone() } else { l.clone() }).collect();
            (vn, vl, rows, rf_vals, bench_vals, wt_vals, cluster_ids, sample_mask, tmin, tmax)
        };

        let res = compute_finsummarize(
            &var_names,
            &rows,
            rfrate_var.as_ref().map(|_| rf_vals.as_slice()),
            bench_var.as_ref().map(|_| bench_vals.as_slice()),
            bench_adjust,
            weight_opt.as_ref().map(|_| wt_vals.as_slice()),
            weight_kind,
            nodfk,
            &stat_flags,
            &vce_spec,
            if matches!(vce_spec, FinVceSpec::Cluster(_)) { Some(&cluster_ids) } else { None },
        )
        .map_err(|e| rc_err(498, e))?;

        let (vce_name, vce_title, clust_name, hac_kern) = match &vce_spec {
            FinVceSpec::Cluster(cv) => ("cluster", "Robust", Some(cv.clone()), None),
            FinVceSpec::Hac { kernel, .. } => ("hac", "HAC", None, Some(kernel.name().to_string())),
            _ => ("robust", "Robust", None, None),
        };

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("adjust".to_string(), Cell::Number(if bench_adjust { 1.0 } else { 0.0 }));
        if let Some(ref rv) = rfrate_var {
            self.r_results.insert("rfrate".to_string(), Cell::String(rv.clone()));
        }
        if let Some(ref bv) = bench_var {
            self.r_results.insert("benchmark".to_string(), Cell::String(bv.clone()));
        }
        if let Some((ref wt, ref wexp)) = weight_opt {
            self.r_results.insert("wtype".to_string(), Cell::String(wt.clone()));
            self.r_results.insert("wexp".to_string(), Cell::String(format!("= {wexp}")));
        }

        if detail {
            self.r_results.insert("vce".to_string(), Cell::String(vce_name.to_string()));
            self.r_results.insert("vcetype".to_string(), Cell::String(vce_title.to_string()));
            if let Some(nc) = res.n_clust {
                self.r_results.insert("N_clust".to_string(), Cell::Number(nc as f64));
            }
            if let Some(cv) = clust_name {
                self.r_results.insert("clustvar".to_string(), Cell::String(cv));
            }
            if let Some(hl) = res.hac_lag {
                self.r_results.insert("hac_lag".to_string(), Cell::Number(hl as f64));
            }
            if let Some(hk) = hac_kern {
                self.r_results.insert("hac_kernel".to_string(), Cell::String(hk));
            }
            if nodfk {
                self.r_results.insert("nodfk".to_string(), Cell::String("nodfk".to_string()));
            }
            let (b_mat, v_mat) = make_b_v_matrices(&res.b, &res.v, &res.labels);
            self.r_matrices.insert("b".to_string(), b_mat.clone());
            self.r_matrices.insert("V".to_string(), v_mat.clone());
            if post {
                self.e_results.clear();
                self.e_matrices.clear();
                self.e_results.insert("cmd".to_string(), Cell::String("finsummarize".to_string()));
                self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
                self.e_results.insert("N".to_string(), Cell::Number(res.n_obs));
                self.e_matrices.insert("b".to_string(), b_mat);
                self.e_matrices.insert("V".to_string(), v_mat);
                self.e_sample = Some(sample_mask);
                let mut bmap = HashMap::new();
                let mut semap = HashMap::new();
                for (j, (eq, col)) in res.labels.iter().enumerate() {
                    let key = format!("{eq}:{col}");
                    bmap.insert(key.clone(), res.b[j]);
                    semap.insert(key, res.v[j][j].max(0.0).sqrt());
                }
                self.b_coefs = Some(bmap);
                self.se_coefs = Some(semap);
                self.last_regression = None;
                self.last_capm = None;
                self.last_arima = None;
                self.last_arch = None;
                self.last_dsge = None;
                self.last_choice_model = None;
                self.last_irt = None;
                self.last_dif = None;
                self.last_fmm = None;
                self.last_erm = None;
            }
        } else {
            self.r_results.insert("N".to_string(), Cell::Number(res.n_obs));
            self.r_results.insert("stats".to_string(), Cell::String(stat_flags.join(" ")));
            let mut cols_names = vec!["mean".to_string(), "sd".to_string()];
            for s in &stat_flags {
                cols_names.push(s.to_string());
            }
            let ncols = cols_names.len();
            let mut tdata = Vec::with_capacity(var_names.len() * ncols);
            for st in &res.stats_per_asset {
                tdata.push(st.mean);
                tdata.push(st.sd);
                for s in &stat_flags {
                    match *s {
                        "sharpe" => tdata.push(st.sharpe),
                        "treynor" => tdata.push(st.treynor.unwrap_or(f64::NAN)),
                        "jensen" => tdata.push(st.alpha.unwrap_or(f64::NAN)),
                        "beta" => tdata.push(st.beta.unwrap_or(f64::NAN)),
                        _ => {}
                    }
                }
            }
            let mut tmat = StataMatrix::new(var_names.len(), ncols, tdata);
            tmat.row_names = var_names.clone();
            tmat.col_names = cols_names;
            self.r_matrices.insert("table".to_string(), tmat);
        }

        if !quiet && !self.options.quiet {
            println!("Financial summary statistics");
            if (res.n_obs - res.n_obs.round()).abs() < 1e-9 {
                println!("Number of obs = {}", res.n_obs.round() as i64);
            } else {
                println!("Number of obs = {}", fmt_g(res.n_obs, 10));
            }
            println!(
                "Sample: {} thru {}",
                format_time_val(tmin, &tfmt, &self.cwd),
                format_time_val(tmax, &tfmt, &self.cwd)
            );
            if detail {
                let vlbl = match &vce_spec {
                    FinVceSpec::Cluster(cv) => format!("Std. err. adjusted for clusters in {cv}"),
                    FinVceSpec::Hac { kernel, .. } => format!("HAC ({})", kernel.name()),
                    _ => "Robust".to_string(),
                };
                print_multi_eq_table(
                    &res.b,
                    &res.v,
                    &res.labels,
                    self.level,
                    &vlbl,
                    "z",
                    None,
                    coeflegend,
                    "",
                );
            } else {
                println!();
                let show_sharpe = stat_flags.contains(&"sharpe");
                let show_treynor = bench_var.is_some() && stat_flags.contains(&"treynor");
                let show_jensen = bench_var.is_some() && stat_flags.contains(&"jensen");
                let show_beta = bench_var.is_some() && stat_flags.contains(&"beta");
                let disp_names: Vec<String> = if novarlabel { var_names.clone() } else { var_labels };
                let max_lbl = disp_names.iter().map(|s| s.len()).max().unwrap_or(8).max(12);
                let mut h1 = format!("{:>max_lbl$} |        ", "");
                let mut h2 = format!("{:>max_lbl$} |       Mean   Std. dev.", "");
                h1.push_str("                 ");
                if show_sharpe {
                    h1.push_str("     Sharpe");
                    h2.push_str("      ratio");
                }
                if show_treynor {
                    h1.push_str("    Treynor");
                    h2.push_str("      index");
                }
                if show_jensen {
                    h1.push_str("   Jensen's");
                    h2.push_str("      alpha");
                }
                if show_beta {
                    h1.push_str("           ");
                    h2.push_str("       beta");
                }
                if show_sharpe || show_treynor || show_jensen || show_beta {
                    println!("{h1}");
                }
                println!("{h2}");
                println!("{}+{}", "-".repeat(max_lbl + 1), "-".repeat(h2.len().saturating_sub(max_lbl + 2)));
                for (i, st) in res.stats_per_asset.iter().enumerate() {
                    let mut ln = format!("{:>max_lbl$} | {:>10.4}  {:>9.4}", disp_names[i], st.mean, st.sd);
                    if show_sharpe {
                        ln.push_str(&format!(" {:>10.4}", st.sharpe));
                    }
                    if show_treynor {
                        ln.push_str(&format!(" {:>10.4}", st.treynor.unwrap_or(f64::NAN)));
                    }
                    if show_jensen {
                        ln.push_str(&format!(" {:>10.4}", st.alpha.unwrap_or(f64::NAN)));
                    }
                    if show_beta {
                        ln.push_str(&format!(" {:>10.4}", st.beta.unwrap_or(f64::NAN)));
                    }
                    println!("{ln}");
                }
            }
            let mut notes = Vec::new();
            if let Some(ref rv) = rfrate_var {
                notes.push(format!("Variables adjusted for risk-free rate {rv}."));
            }
            if let Some(ref bv) = bench_var {
                if bench_adjust {
                    let rv = rfrate_var.as_deref().unwrap_or("");
                    notes.push(format!("Variable {bv} used as benchmark asset and adjusted for risk-free rate {rv}."));
                } else {
                    notes.push(format!("Variable {bv} used as benchmark asset."));
                }
            }
            if !notes.is_empty() {
                println!();
                print_notes_wrapped(&notes);
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // finregress (capm | fmb | replay)
    // -----------------------------------------------------------------------
    pub(super) fn exec_finregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() || trimmed.starts_with(',') {
            return self.replay_finregress(trimmed, quiet);
        }
        let (sub, after) = split_word(trimmed);
        match sub.to_ascii_lowercase().as_str() {
            "capm" => self.exec_finregress_capm(after, quiet),
            "fmb" => self.exec_finregress_fmb(after, quiet),
            other => Err(rc_err(198, format!("unknown finregress subcommand '{other}'"))),
        }
    }

    fn replay_finregress(&mut self, opts_part: &str, quiet: bool) -> Result<(), String> {
        let (_m, opts_raw) = split_top_comma(opts_part);
        let mut level = self.level;
        let mut coeflegend = false;
        for tok in split_top_options(opts_raw) {
            let (nm, arg) = opt_name_and_arg(&tok);
            match nm.as_str() {
                "level" | "l" => {
                    if let Some(s) = arg {
                        level = s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({s})")))?;
                    }
                }
                "coeflegend" => coeflegend = true,
                _ => {}
            }
        }
        let cmd_ok = matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "finregress");
        if !cmd_ok {
            return Err(rc_err(301, "last estimates not found"));
        }
        let sub = match self.e_results.get("subcmd") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "last estimates not found")),
        };
        let b_mat = self.e_matrices.get("b").ok_or_else(|| rc_err(301, "e(b) missing"))?.clone();
        let v_mat = self.e_matrices.get("V").ok_or_else(|| rc_err(301, "e(V) missing"))?.clone();
        let p = b_mat.cols;
        let labels: Vec<(String, String)> = (0..p).map(|j| (b_mat.col_eqs[j].clone(), b_mat.col_names[j].clone())).collect();
        let v_rows: Vec<Vec<f64>> = (0..p).map(|i| v_mat.data[i * p..(i + 1) * p].to_vec()).collect();
        let df_t = if sub == "fmb" && matches!(self.e_results.get("small"), Some(Cell::String(s)) if s == "small") {
            match self.e_results.get("df_r") {
                Some(Cell::Number(d)) => Some(*d),
                _ => None,
            }
        } else {
            None
        };
        let r_tab = make_r_table(&b_mat.data, &v_rows, &labels, level, df_t);
        self.r_matrices.insert("table".to_string(), r_tab);
        if !quiet && !self.options.quiet {
            let vlbl = match self.e_results.get("vcetype") {
                Some(Cell::String(s)) if !s.eq_ignore_ascii_case("unadjusted") => s.as_str(),
                _ => "",
            };
            let stat_col = if df_t.is_some() { "t" } else { "z" };
            let lhs = if sub == "fmb" { "depvar_means" } else { "" };
            print_multi_eq_table(&b_mat.data, &v_rows, &labels, level, vlbl, stat_col, df_t, coeflegend, lhs);
        }
        Ok(())
    }

    fn exec_finregress_capm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmdline = format!("finregress capm {}", rest.trim());
        let (main_raw, options_raw) = split_top_comma(rest.trim());
        let (main_nowt, weight_opt) = strip_weight_clause(main_raw)?;
        let (eq_part, qualifiers) = split_qualifiers(&main_nowt)?;
        let (dep_raw, indep_raw) = extract_dep_indep_eq_opt(&eq_part);
        let (tvar, tfmt, delta) = format_sample_and_delta(self)?;
        let weight_kind = match weight_opt.as_ref().map(|(wt, _)| wt.as_str()) {
            None => FinWeightKind::None,
            Some("aweight") => FinWeightKind::Aweight,
            Some("fweight") => FinWeightKind::Fweight,
            Some(other) => {
                return Err(rc_err(101, format!("{other} not allowed in finregress capm")));
            }
        };

        let mut rfrate_var: Option<String> = None;
        let mut adjust_all = false;
        let mut adjust_raw_args: Vec<String> = Vec::new();
        let mut noconstant = false;
        let mut vce_spec = FinVceSpec::Robust;
        let mut level = self.level;
        let mut coeflegend = false;

        for tok in split_top_options(options_raw) {
            let (name, arg_opt) = opt_name_and_arg(&tok);
            match name.as_str() {
                "rfrate" => rfrate_var = Some(arg_opt.ok_or_else(|| rc_err(198, "rfrate() requires a variable name"))?),
                "adjust" => {
                    if let Some(inner) = arg_opt {
                        adjust_raw_args.push(inner);
                    } else {
                        adjust_all = true;
                    }
                }
                "noconstant" | "nocons" | "noconst" => noconstant = true,
                "vce" => {
                    let inner = arg_opt.ok_or_else(|| rc_err(198, "vce() requires a specification"))?;
                    vce_spec = parse_fin_vce(&inner)?;
                }
                "level" | "l" => {
                    if let Some(s) = arg_opt {
                        level = s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({s})")))?;
                    }
                }
                "coeflegend" => coeflegend = true,
                "noci" | "nopvalues" | "noomitted" | "vsquish" | "noemptycells" | "baselevels"
                | "allbaselevels" | "nofvlabel" | "fvwrap" | "fvwrapon" | "cformat" | "pformat"
                | "sformat" | "nolstretch" => {}
                other => return Err(rc_err(198, format!("option {other} not allowed in finregress capm"))),
            }
        }
        if (adjust_all || !adjust_raw_args.is_empty()) && rfrate_var.is_none() {
            return Err(rc_err(198, "option adjust requires rfrate()"));
        }
        if weight_kind == FinWeightKind::Fweight && matches!(vce_spec, FinVceSpec::Hac { .. }) {
            return Err(rc_err(101, "fweights not allowed with vce(hac)"));
        }

        let (depvars, indep_names, indep_design_terms, adj_names, unadj_names, y_mat, x_mat, factors, wt_vals, cluster_ids, sample_mask, tmin, tmax) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let dep_cols = expand_ts_or_varlist(ds, &tvar, None, delta, &dep_raw)?;
            if dep_cols.is_empty() {
                return Err(rc_err(198, "finregress capm requires at least one dependent variable"));
            }
            let depvars: Vec<String> = dep_cols.iter().map(|(n, _, _)| n.clone()).collect();
            let rf_col = match &rfrate_var {
                Some(rv) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, rv)?.2),
                None => None,
            };
            let wt_col = match &weight_opt {
                Some((_, wexp)) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, wexp)?.2),
                None => None,
            };
            let cl_idx = match &vce_spec {
                FinVceSpec::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let t_col = ds.column_index(&tvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let all_rows: Vec<usize> = (0..ds.row_count()).filter(|&r| mask[r]).collect();

            // Support empty RHS (intercept-only), factor variables, and TS operators in indepvars.
            let indep_toks = split_names(&indep_raw);
            let has_fv = indep_toks
                .iter()
                .any(|t| (t.contains('.') || t.contains('#')) && crate::dataset::parse_ts_op(t).is_none());
            type CapmDesign = (Vec<String>, Option<Vec<DesignTerm>>, Vec<Vec<Option<f64>>>);
            let (indep_names, indep_design_terms, x_full_all): CapmDesign = if indep_toks.is_empty() {
                if noconstant {
                    return Err(rc_err(198, "no independent variables or constant specified"));
                }
                (Vec::new(), None, vec![Vec::new(); ds.row_count()])
            } else if has_fv {
                let (tnames, terms) =
                    expand_rhs_design_with_cons(ds, &indep_toks, &all_rows, false)?;
                let mut rows_opt = vec![vec![None; tnames.len()]; ds.row_count()];
                for &r in &all_rows {
                    for (j, term) in terms.iter().enumerate() {
                        rows_opt[r][j] = term.eval(&ds.rows[r]);
                    }
                }
                (tnames, Some(terms), rows_opt)
            } else {
                let cols = expand_ts_or_varlist(ds, &tvar, None, delta, &indep_raw)?;
                let names: Vec<String> = cols.iter().map(|(n, _, _)| n.clone()).collect();
                let mut rows_opt = vec![vec![None; names.len()]; ds.row_count()];
                for r in 0..ds.row_count() {
                    for (j, (_, _, vals)) in cols.iter().enumerate() {
                        rows_opt[r][j] = vals[r];
                    }
                }
                (names, None, rows_opt)
            };

            let mut adjust_vars: Vec<String> = Vec::new();
            for raw in &adjust_raw_args {
                match expand_ts_or_varlist(ds, &tvar, None, delta, raw) {
                    Ok(cols) => {
                        for (nm, _, _) in cols {
                            adjust_vars.push(nm);
                        }
                    }
                    Err(e) => {
                        if has_fv {
                            for tok in split_names(raw) {
                                if indep_names.iter().any(|n| n.eq_ignore_ascii_case(&tok)) {
                                    adjust_vars.push(tok);
                                } else {
                                    return Err(rc_err(111, format!("variable {tok} not found in indepvars")));
                                }
                            }
                        } else {
                            return Err(e);
                        }
                    }
                }
            }
            for av in &adjust_vars {
                if !indep_names.iter().any(|nm| nm.eq_ignore_ascii_case(av)) {
                    return Err(rc_err(111, format!("variable {av} not found in indepvars")));
                }
            }

            let mut is_adj = vec![false; indep_names.len()];
            let mut adj_names = Vec::new();
            let mut unadj_names = Vec::new();
            for (j, nm) in indep_names.iter().enumerate() {
                let a = adjust_all || adjust_vars.iter().any(|av| av.eq_ignore_ascii_case(nm));
                is_adj[j] = a;
                if a { adj_names.push(nm.clone()); } else { unadj_names.push(nm.clone()); }
            }

            let mut sample_mask = vec![false; ds.row_count()];
            let mut y_mat = Vec::new();
            let mut x_mat = Vec::new();
            let mut factors = Vec::new();
            let mut wt_vals = Vec::new();
            let mut cluster_ids = Vec::new();
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;

            for r in all_rows {
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                let rf_v = match &rf_col {
                    Some(rc) => match rc[r] { Some(v) => v, None => continue },
                    None => 0.0,
                };
                let mut yrow = Vec::with_capacity(dep_cols.len());
                let mut ok = true;
                for (_, _, vals) in &dep_cols {
                    match vals[r] {
                        Some(v) => yrow.push(v - rf_v),
                        None => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                let mut frow = Vec::with_capacity(indep_names.len());
                for (j, &xv_opt) in x_full_all[r].iter().enumerate() {
                    match xv_opt {
                        Some(v) => frow.push(if is_adj[j] { v - rf_v } else { v }),
                        None => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                let wt_v = match &wt_col {
                    Some(wc) => match wc[r] {
                        Some(v) if v < 0.0 => return Err(rc_err(402, "negative weights encountered")),
                        Some(v) if weight_kind == FinWeightKind::Fweight && (v - v.round()).abs() > 1e-9 => {
                            return Err(rc_err(401, "may not use noninteger frequency weights"));
                        }
                        Some(0.0) => continue,
                        Some(v) => Some(v),
                        None => continue,
                    },
                    None => None,
                };
                if let Some(v) = wt_v {
                    wt_vals.push(v);
                }
                if let Some(ci) = cl_idx {
                    cluster_ids.push(super::format_cell_for_display(&ds.rows[r][ci]));
                }
                let mut xrow = frow.clone();
                if !noconstant {
                    xrow.push(1.0);
                }
                sample_mask[r] = true;
                if tv < tmin { tmin = tv; }
                if tv > tmax { tmax = tv; }
                y_mat.push(yrow);
                x_mat.push(xrow);
                factors.push(frow);
            }
            (depvars, indep_names, indep_design_terms, adj_names, unadj_names, y_mat, x_mat, factors, wt_vals, cluster_ids, sample_mask, tmin, tmax)
        };

        let res = compute_capm(
            &y_mat,
            &x_mat,
            &factors,
            weight_opt.as_ref().map(|_| wt_vals.as_slice()),
            weight_kind,
            !noconstant,
            &vce_spec,
            if matches!(vce_spec, FinVceSpec::Cluster(_)) { Some(&cluster_ids) } else { None },
        )
        .map_err(|e| rc_err(498, e))?;

        let mut labels = Vec::with_capacity(res.b.len());
        for dv in &depvars {
            for iv in &indep_names {
                labels.push((dv.clone(), iv.clone()));
            }
            if !noconstant {
                labels.push((dv.clone(), "_cons".to_string()));
            }
        }
        let (b_mat, v_mat) = make_b_v_matrices(&res.b, &res.v, &labels);
        let mut a_mat = StataMatrix::new(1, depvars.len(), res.alphas.clone());
        a_mat.row_names = vec!["alpha".to_string()];
        a_mat.col_names = depvars.clone();

        let (vce_str, vcetype_opt): (&str, Option<&str>) = match &vce_spec {
            FinVceSpec::Unadjusted => ("unadjusted", None),
            FinVceSpec::Cluster(_) => ("cluster", Some("Robust")),
            FinVceSpec::Hac { .. } => ("hac", Some("HAC")),
            FinVceSpec::Robust => ("robust", Some("Robust")),
        };
        let tmins = format_time_val(tmin, &tfmt, &self.cwd);
        let tmaxs = format_time_val(tmax, &tfmt, &self.cwd);

        let r_tab = make_r_table(&res.b, &res.v, &labels, level, None);

        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results.insert("k_dv".to_string(), Cell::Number(res.k_dv as f64));
        self.e_results.insert("k_indepvars".to_string(), Cell::Number(res.m_indep as f64));
        self.e_results.insert("tmin".to_string(), Cell::Number(tmin));
        self.e_results.insert("tmax".to_string(), Cell::Number(tmax));
        self.e_results.insert("cmd".to_string(), Cell::String("finregress".to_string()));
        self.e_results.insert("subcmd".to_string(), Cell::String("capm".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(cmdline));
        self.e_results.insert("depvar".to_string(), Cell::String(depvars.join(" ")));
        self.e_results.insert("indepvars_adj".to_string(), Cell::String(adj_names.join(" ")));
        self.e_results.insert("indepvars_unadj".to_string(), Cell::String(unadj_names.join(" ")));
        if let Some((ref wt, ref wexp)) = weight_opt {
            self.e_results.insert("wtype".to_string(), Cell::String(wt.clone()));
            self.e_results.insert("wexp".to_string(), Cell::String(format!("= {wexp}")));
        }
        self.e_results.insert("title".to_string(), Cell::String("Capital asset pricing model".to_string()));
        self.e_results.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        if let Some(vt) = vcetype_opt {
            self.e_results.insert("vcetype".to_string(), Cell::String(vt.to_string()));
        }
        if let Some(ref rv) = rfrate_var {
            self.e_results.insert("rfrate".to_string(), Cell::String(rv.clone()));
        }
        self.e_results.insert("tmins".to_string(), Cell::String(tmins.clone()));
        self.e_results.insert("tmaxs".to_string(), Cell::String(tmaxs.clone()));
        self.e_results.insert("tvar".to_string(), Cell::String(tvar.clone()));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("estat_cmd".to_string(), Cell::String("".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("".to_string()));
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("alpha".to_string(), a_mat);
        self.e_sample = Some(sample_mask);
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for (j, (eq, col)) in labels.iter().enumerate() {
            let key = format!("{eq}:{col}");
            bmap.insert(key.clone(), res.b[j]);
            semap.insert(key, res.v[j][j].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.last_regression = None;
        self.last_arima = None;
        self.last_arch = None;
        self.last_dsge = None;
        self.last_choice_model = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_erm = None;
        self.last_capm = Some(LastCapmState {
            result: res.clone(),
            depvars: depvars.clone(),
            indepvars_all: indep_names.clone(),
            indep_design_terms,
            indepvars_adj: adj_names.clone(),
            indepvars_unadj: unadj_names.clone(),
            rfrate: rfrate_var.clone(),
            tmins: tmins.clone(),
            tmaxs: tmaxs.clone(),
            tvar: tvar.clone(),
            delta,
        });
        self.r_matrices.insert("table".to_string(), r_tab);

        if !quiet && !self.options.quiet {
            println!("Capital asset pricing model");
            println!("Sample: {tmins} thru {tmaxs}{:>26}Number of obs = {}", "", res.n_obs);
            let vhdr = vcetype_opt.unwrap_or("");
            print_multi_eq_table(&res.b, &res.v, &labels, level, vhdr, "z", None, coeflegend, "");
            if let Some(ref rv) = rfrate_var {
                let mut notes = vec![format!("Dependent variables adjusted for risk-free rate {rv}.")];
                if !adj_names.is_empty() {
                    let word = if adj_names.len() == 1 { "Independent variable" } else { "Independent variables" };
                    notes.push(format!("{word} {} adjusted for risk-free rate {rv}.", join_comma_and(&adj_names)));
                }
                print_notes_wrapped(&notes);
            }
        }
        Ok(())
    }

    pub(super) fn exec_estat_grstest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let capm = self
            .last_capm
            .clone()
            .ok_or_else(|| rc_err(301, "estat grstest is only valid after finregress capm"))?;
        let (_, opts_raw) = split_top_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat grstest", opts_raw);
        let finite = opts.flag(&["finite"]);
        opts.finish()?;

        let grs = compute_grstest(&capm.result, finite).map_err(|e| rc_err(498, e))?;
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(grs.n_obs as f64));
        self.r_results.insert("k_dv".to_string(), Cell::Number(grs.k_dv as f64));
        self.r_results.insert("k_indepvars".to_string(), Cell::Number(grs.k_indep as f64));
        self.r_results.insert("p".to_string(), Cell::Number(grs.p));
        if finite {
            let df_den = grs.df_den.unwrap_or(0);
            self.r_results.insert("F".to_string(), Cell::Number(grs.stat));
            self.r_results.insert("df".to_string(), Cell::Number(df_den as f64));
            self.r_results.insert("df_r".to_string(), Cell::Number(grs.df_num as f64));
        } else {
            self.r_results.insert("chi2".to_string(), Cell::Number(grs.stat));
            self.r_results.insert("df".to_string(), Cell::Number(grs.df_num as f64));
        }

        if !quiet && !self.options.quiet {
            println!("Gibbons-Ross-Shanken test");
            println!("H0: All intercept terms are zero");
            println!("  No. of dependent vars. = {:>10}", grs.k_dv);
            println!("No. of independent vars. = {:>10}", grs.k_indep);
            println!("     No. of time periods = {:>10}", grs.n_obs);
            if finite {
                let df_den = grs.df_den.unwrap_or(0);
                println!("{:>24} = {:>10.3}", format!("F({}, {df_den})", grs.df_num), grs.stat);
                println!("                Prob > F = {:>10.4}", grs.p);
            } else {
                println!("{:>24} = {:>10.3}", format!("chi2({})", grs.df_num), grs.stat);
                println!("             Prob > chi2 = {:>10.4}", grs.p);
            }
        }
        Ok(())
    }

    pub(super) fn exec_predict_finregress_capm(&mut self, rest: &str) -> Result<(), String> {
        let capm = self
            .last_capm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_raw) = split_top_comma(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(&var_part);
        let (store_type, newvar) = if toks.len() >= 2 {
            let t = match toks[0].to_ascii_lowercase().as_str() {
                "double" => VariableType::Double,
                "float" => VariableType::Float,
                _ => VariableType::Double,
            };
            (t, toks[1].clone())
        } else if let Some(nv) = toks.first() {
            (self.default_type, nv.clone())
        } else {
            return Err(rc_err(198, "predict requires a new variable name"));
        };

        let mut want_resid = false;
        let mut eq_spec: Option<String> = None;
        for tok in split_top_options(opts_raw) {
            let (nm, arg) = opt_name_and_arg(&tok);
            match nm.as_str() {
                "xb" => want_resid = false,
                "residuals" | "residual" | "resid" | "res" => want_resid = true,
                "equation" | "eq" => eq_spec = arg,
                other => return Err(rc_err(198, format!("option {other} not allowed in predict after finregress capm"))),
            }
        }

        let eq_idx = match eq_spec.as_deref() {
            None => 0usize,
            Some(s) => {
                let st = s.trim();
                if let Some(num) = st.strip_prefix('#') {
                    let k: usize = num.parse().map_err(|_| rc_err(198, format!("invalid equation({st})")))?;
                    if k == 0 || k > capm.depvars.len() {
                        return Err(rc_err(303, format!("equation {st} not found")));
                    }
                    k - 1
                } else {
                    capm.depvars
                        .iter()
                        .position(|d| d.eq_ignore_ascii_case(st))
                        .ok_or_else(|| rc_err(303, format!("equation {st} not found")))?
                }
            }
        };

        let cells = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let dep_vals = eval_var_or_ts_col(ds, &capm.tvar, None, capm.delta, &capm.depvars[eq_idx])?.2;
            let rf_vals = match &capm.rfrate {
                Some(rv) => Some(eval_var_or_ts_col(ds, &capm.tvar, None, capm.delta, rv)?.2),
                None => None,
            };
            let mut x_cols = Vec::with_capacity(capm.indepvars_all.len());
            for (j, iv) in capm.indepvars_all.iter().enumerate() {
                let vals = if let Some(ref terms) = capm.indep_design_terms {
                    (0..ds.row_count()).map(|r| terms[j].eval(&ds.rows[r])).collect()
                } else {
                    eval_var_or_ts_col(ds, &capm.tvar, None, capm.delta, iv)?.2
                };
                let adj = capm.indepvars_adj.iter().any(|a| a.eq_ignore_ascii_case(iv));
                x_cols.push((vals, adj));
            }
            let beta = &capm.result.betas[eq_idx];
            let mut out = Vec::with_capacity(ds.row_count());
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    out.push(Cell::Missing);
                    continue;
                }
                let rf_v = match &rf_vals {
                    Some(rv) => match rv[r] { Some(v) => v, None => { out.push(Cell::Missing); continue; } },
                    None => 0.0,
                };
                // Predict in total-return units: rf + sum_j (x_adj_j * b_j) + alpha.
                let mut pred = rf_v;
                let mut ok = true;
                for (j, (vals, adj)) in x_cols.iter().enumerate() {
                    match vals[r] {
                        Some(v) => pred += (if *adj { v - rf_v } else { v }) * beta[j],
                        None => { ok = false; break; }
                    }
                }
                if capm.result.has_const {
                    pred += beta[capm.indepvars_all.len()];
                }
                if !ok {
                    out.push(Cell::Missing);
                    continue;
                }
                if want_resid {
                    match dep_vals[r] {
                        Some(yv) => out.push(Cell::Number(yv - pred)),
                        None => out.push(Cell::Missing),
                    }
                } else {
                    out.push(Cell::Number(pred));
                }
            }
            out
        };
        let ds = self.dataset.as_mut().unwrap();
        if ds.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        ds.add_variable(newvar, store_type, cells)?;
        self.data_changed = true;
        Ok(())
    }

    fn exec_finregress_fmb(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmdline = format!("finregress fmb {}", rest.trim());
        let (main_raw, options_raw) = split_top_comma(rest.trim());
        let (eq_part, qualifiers) = split_qualifiers(main_raw)?;
        let (dep_raw, indep_raw) = extract_dep_indep_eq(&eq_part)?;
        let (tvar, tfmt, delta) = format_sample_and_delta(self)?;

        let mut rfrate_var: Option<String> = None;
        let mut adjust_all = false;
        let mut adjust_raw_args: Vec<String> = Vec::new();
        let mut noconstant = false;
        let mut small = false;
        let mut dfk = false;
        let mut gls = false;
        let mut shanken = false;
        let mut gen_spec: Option<String> = None;
        let mut level = self.level;
        let mut coeflegend = false;

        for tok in split_top_options(options_raw) {
            let (name, arg_opt) = opt_name_and_arg(&tok);
            match name.as_str() {
                "rfrate" => rfrate_var = Some(arg_opt.ok_or_else(|| rc_err(198, "rfrate() requires a variable name"))?),
                "adjust" => {
                    if let Some(inner) = arg_opt {
                        adjust_raw_args.push(inner);
                    } else {
                        adjust_all = true;
                    }
                }
                "noconstant" | "nocons" | "noconst" => noconstant = true,
                "small" => small = true,
                "dfk" => dfk = true,
                "gls" => gls = true,
                "shanken" => shanken = true,
                "generate" | "gen" => gen_spec = Some(arg_opt.ok_or_else(|| rc_err(198, "generate() requires variable names or stub*"))?),
                "level" | "l" => {
                    if let Some(s) = arg_opt {
                        level = s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({s})")))?;
                    }
                }
                "coeflegend" => coeflegend = true,
                "noci" | "nopvalues" | "noomitted" | "vsquish" | "noemptycells" | "baselevels"
                | "allbaselevels" | "nofvlabel" | "fvwrap" | "fvwrapon" | "cformat" | "pformat"
                | "sformat" | "nolstretch" => {}
                other => return Err(rc_err(198, format!("option {other} not allowed in finregress fmb"))),
            }
        }
        if (adjust_all || !adjust_raw_args.is_empty()) && rfrate_var.is_none() {
            return Err(rc_err(198, "option adjust requires rfrate()"));
        }

        let (depvars, indep_names, adj_names, unadj_names, y_mat, factors, row_indices, sample_mask, tmin, tmax) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let dep_cols = expand_ts_or_varlist(ds, &tvar, None, delta, &dep_raw)?;
            let indep_cols = expand_ts_or_varlist(ds, &tvar, None, delta, &indep_raw)?;
            if dep_cols.is_empty() || indep_cols.is_empty() {
                return Err(rc_err(198, "finregress fmb requires dependent and independent variables"));
            }
            let depvars: Vec<String> = dep_cols.iter().map(|(n, _, _)| n.clone()).collect();
            let indep_names: Vec<String> = indep_cols.iter().map(|(n, _, _)| n.clone()).collect();
            let mut adjust_vars: Vec<String> = Vec::new();
            for raw in &adjust_raw_args {
                for (nm, _, _) in expand_ts_or_varlist(ds, &tvar, None, delta, raw)? {
                    adjust_vars.push(nm);
                }
            }
            for av in &adjust_vars {
                if !indep_names.iter().any(|nm| nm.eq_ignore_ascii_case(av)) {
                    return Err(rc_err(111, format!("variable {av} not found in indepvars")));
                }
            }
            let mut is_adj = vec![false; indep_names.len()];
            let mut adj_names = Vec::new();
            let mut unadj_names = Vec::new();
            for (j, nm) in indep_names.iter().enumerate() {
                let a = adjust_all || adjust_vars.iter().any(|av| av.eq_ignore_ascii_case(nm));
                is_adj[j] = a;
                if a { adj_names.push(nm.clone()); } else { unadj_names.push(nm.clone()); }
            }
            let rf_col = match &rfrate_var {
                Some(rv) => Some(eval_var_or_ts_col(ds, &tvar, None, delta, rv)?.2),
                None => None,
            };
            let t_col = ds.column_index(&tvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut sample_mask = vec![false; ds.row_count()];
            let mut y_mat = Vec::new();
            let mut factors = Vec::new();
            let mut row_indices = Vec::new();
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                let rf_v = match &rf_col {
                    Some(rc) => match rc[r] { Some(v) => v, None => continue },
                    None => 0.0,
                };
                let mut yrow = Vec::with_capacity(dep_cols.len());
                let mut ok = true;
                for (_, _, vals) in &dep_cols {
                    match vals[r] {
                        Some(v) => yrow.push(v - rf_v),
                        None => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                let mut frow = Vec::with_capacity(indep_cols.len());
                for (j, (_, _, vals)) in indep_cols.iter().enumerate() {
                    match vals[r] {
                        Some(v) => frow.push(if is_adj[j] { v - rf_v } else { v }),
                        None => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                sample_mask[r] = true;
                row_indices.push(r);
                if tv < tmin { tmin = tv; }
                if tv > tmax { tmax = tv; }
                y_mat.push(yrow);
                factors.push(frow);
            }
            (depvars, indep_names, adj_names, unadj_names, y_mat, factors, row_indices, sample_mask, tmin, tmax)
        };

        let res = compute_fmb(&y_mat, &factors, !noconstant, gls, dfk, shanken)
            .map_err(|e| rc_err(498, e))?;

        // Optional generate(newvars | stub*) storing period-by-period price-of-risk estimates
        if let Some(gs) = gen_spec {
            let n_cols = indep_names.len() + 1;
            let gen_names: Vec<String> = if let Some(stub) = gs.trim().strip_suffix('*') {
                let stub = stub.trim();
                if stub.is_empty() {
                    return Err(rc_err(198, "generate(): invalid stub name"));
                }
                (1..=n_cols).map(|j| format!("{stub}{j}")).collect()
            } else {
                let toks: Vec<String> = gs.split_whitespace().map(|s| s.to_string()).collect();
                if toks.len() != n_cols {
                    return Err(rc_err(198, format!("generate() expects {n_cols} variables or stub*")));
                }
                toks
            };
            let n_all = self.dataset.as_ref().unwrap().row_count();
            let ds = self.dataset.as_mut().unwrap();
            let mut seen = std::collections::HashSet::new();
            for nm in &gen_names {
                if !seen.insert(nm.as_str()) {
                    return Err(rc_err(110, format!("variable {nm} specified more than once")));
                }
                if ds.variable_index(nm).is_some() {
                    return Err(rc_err(110, format!("variable {nm} already defined")));
                }
            }
            for (j, nm) in gen_names.iter().enumerate() {
                let mut cells = vec![Cell::Missing; n_all];
                for (ti, &r) in row_indices.iter().enumerate() {
                    cells[r] = Cell::Number(res.theta_t[ti][j]);
                }
                ds.add_variable(nm.clone(), VariableType::Double, cells)?;
            }
            self.data_changed = true;
        }

        let mut labels: Vec<(String, String)> = indep_names
            .iter()
            .map(|iv| ("beta".to_string(), iv.clone()))
            .collect();
        labels.push(("".to_string(), "_cons".to_string()));
        let (b_mat, v_mat) = make_b_v_matrices(&res.b, &res.v, &labels);

        let mut beta_flat = Vec::with_capacity(res.k_dv * res.m_indep);
        for row in &res.betas {
            beta_flat.extend_from_slice(row);
        }
        let mut beta_mat = StataMatrix::new(res.k_dv, res.m_indep, beta_flat);
        beta_mat.row_names = depvars.clone();
        beta_mat.col_names = indep_names.clone();

        let mut sige_flat = Vec::with_capacity(res.k_dv * res.k_dv);
        for row in &res.sigma_e {
            sige_flat.extend_from_slice(row);
        }
        let mut sige_mat = StataMatrix::new(res.k_dv, res.k_dv, sige_flat);
        sige_mat.row_names = depvars.clone();
        sige_mat.col_names = depvars.clone();

        let df_t = if small { Some(res.df_r as f64) } else { None };
        let r_tab = make_r_table(&res.b, &res.v, &labels, level, df_t);
        let tmins = format_time_val(tmin, &tfmt, &self.cwd);
        let tmaxs = format_time_val(tmax, &tfmt, &self.cwd);
        let model_str = if gls { "GLS" } else { "OLS" };

        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results.insert("k_indepvars".to_string(), Cell::Number(res.m_indep as f64));
        self.e_results.insert("hastscons".to_string(), Cell::Number(if noconstant { 0.0 } else { 1.0 }));
        self.e_results.insert("k_dv".to_string(), Cell::Number(res.k_dv as f64));
        self.e_results.insert("dfk".to_string(), Cell::Number(if dfk { 1.0 } else { 0.0 }));
        self.e_results.insert("shanken".to_string(), Cell::Number(if shanken { 1.0 } else { 0.0 }));
        if small {
            self.e_results.insert("df_m".to_string(), Cell::Number(res.df_m as f64));
            self.e_results.insert("df_r".to_string(), Cell::Number(res.df_r as f64));
            self.e_results.insert("small".to_string(), Cell::String("small".to_string()));
        }
        self.e_results.insert("tmin".to_string(), Cell::Number(tmin));
        self.e_results.insert("tmax".to_string(), Cell::Number(tmax));
        self.e_results.insert("cmd".to_string(), Cell::String("finregress".to_string()));
        self.e_results.insert("subcmd".to_string(), Cell::String("fmb".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(cmdline));
        self.e_results.insert("depvar".to_string(), Cell::String(depvars.join(" ")));
        self.e_results.insert("indepvars_adj".to_string(), Cell::String(adj_names.join(" ")));
        self.e_results.insert("indepvars_unadj".to_string(), Cell::String(unadj_names.join(" ")));
        if let Some(ref rv) = rfrate_var {
            self.e_results.insert("rfrate".to_string(), Cell::String(rv.clone()));
        }
        self.e_results.insert("model".to_string(), Cell::String(model_str.to_string()));
        self.e_results.insert("title".to_string(), Cell::String("Fama-MacBeth regression".to_string()));
        self.e_results.insert("tmins".to_string(), Cell::String(tmins.clone()));
        self.e_results.insert("tmaxs".to_string(), Cell::String(tmaxs.clone()));
        self.e_results.insert("tvar".to_string(), Cell::String(tvar.clone()));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("Sigma_e".to_string(), sige_mat);
        self.e_matrices.insert("beta".to_string(), beta_mat);
        self.e_sample = Some(sample_mask);
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for (j, (eq, col)) in labels.iter().enumerate() {
            let key = if eq.is_empty() { col.clone() } else { format!("{eq}:{col}") };
            bmap.insert(key.clone(), res.b[j]);
            semap.insert(key, res.v[j][j].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.last_regression = None;
        self.last_capm = None;
        self.last_arima = None;
        self.last_arch = None;
        self.last_dsge = None;
        self.last_choice_model = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_erm = None;
        self.r_matrices.insert("table".to_string(), r_tab);

        if !quiet && !self.options.quiet {
            println!("Fama-MacBeth regression");
            println!("Sample: {tmins} thru {tmaxs}{:>20}Number of obs     = {}", "", res.n_obs);
            println!("Method: {model_str}{:>38}Number of depvars = {}", "", res.k_dv);
            let stat_col = if small { "t" } else { "z" };
            print_multi_eq_table(&res.b, &res.v, &labels, level, "", stat_col, df_t, coeflegend, "depvar_means");
            if depvars.len() > 11 {
                println!(
                    "Dependent variables: {} ... {}",
                    depvars[..11].join(" "),
                    depvars.last().unwrap()
                );
            } else {
                println!("Dependent variables: {}", depvars.join(" "));
            }
            if let Some(ref rv) = rfrate_var {
                let mut notes = vec![format!("Dependent variables adjusted for risk-free rate {rv}.")];
                if !adj_names.is_empty() {
                    let word = if adj_names.len() == 1 { "Independent variable" } else { "Independent variables" };
                    notes.push(format!("{word} {} adjusted for risk-free rate {rv}.", join_comma_and(&adj_names)));
                }
                print_notes_wrapped(&notes);
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // finvalrisk
    // -----------------------------------------------------------------------
    pub(super) fn exec_finvalrisk(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_top_comma(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let (tvar, tfmt, delta) = format_sample_and_delta(self)?;

        let mut pct_raw: Option<String> = None;
        let mut lvl_raw: Option<String> = None;
        let mut altdef = false;
        let mut model_raw: Option<String> = None;
        let mut novarlabel = false;

        for tok in split_top_options(options_raw) {
            let (nm, arg) = opt_name_and_arg(&tok);
            match nm.as_str() {
                "percentiles" | "percentile" | "pct" => {
                    pct_raw = Some(arg.ok_or_else(|| rc_err(198, "percentiles() requires a numlist"))?);
                }
                "levels" | "level" => {
                    lvl_raw = Some(arg.ok_or_else(|| rc_err(198, "levels() requires a numlist"))?);
                }
                "altdef" => altdef = true,
                "model" => {
                    model_raw = Some(arg.ok_or_else(|| rc_err(198, "model() requires a model specification"))?);
                }
                "novarlabel" => novarlabel = true,
                other => return Err(rc_err(198, format!("option {other} not allowed in finvalrisk"))),
            }
        }
        let (percentiles, is_levels) = parse_percentiles_or_levels(pct_raw.clone(), lvl_raw.clone())?;

        #[derive(Clone)]
        enum VaRModelSpec {
            None,
            Arima { ar_lags: Vec<usize>, d_order: usize, ma_lags: Vec<usize>, noconstant: bool },
            Ewma { lambda: Option<f64>, noconstant: bool },
            Arch {
                ar_lags: Vec<usize>,
                ma_lags: Vec<usize>,
                arch_lags: Vec<usize>,
                garch_lags: Vec<usize>,
                dist: ArchDist,
            },
        }

        let mut model_kind = String::new();
        let mut model_opts_str = String::new();
        let model_spec = if let Some(mr) = model_raw {
            let (mm, mo) = split_top_comma(&mr);
            let (mname, mrest) = split_word(mm.trim());
            let mlow = mname.to_ascii_lowercase();
            model_kind = mlow.clone();
            model_opts_str = mo.to_string();
            match mlow.as_str() {
                "arima" => {
                    let mut ar_lags = Vec::new();
                    let mut d_order = 0usize;
                    let mut ma_lags = Vec::new();
                    let mut noconstant = false;
                    for tok in split_top_options(mo) {
                        let (tn, ta) = opt_name_and_arg(&tok);
                        match tn.as_str() {
                            "ar" => {
                                if let Some(s) = ta {
                                    for ns in super::parse_numlist(&s)? {
                                        if let Ok(v) = ns.parse::<usize>() { if v >= 1 { ar_lags.push(v); } }
                                    }
                                }
                            }
                            "ma" => {
                                if let Some(s) = ta {
                                    for ns in super::parse_numlist(&s)? {
                                        if let Ok(v) = ns.parse::<usize>() { if v >= 1 { ma_lags.push(v); } }
                                    }
                                }
                            }
                            "arima" => {
                                if let Some(s) = ta {
                                    let parts: Vec<usize> = s.split(',').filter_map(|x| x.trim().parse().ok()).collect();
                                    if parts.len() != 3 {
                                        return Err(rc_err(198, format!("invalid arima({s})")));
                                    }
                                    ar_lags = (1..=parts[0]).collect();
                                    d_order = parts[1];
                                    ma_lags = (1..=parts[2]).collect();
                                }
                            }
                            "noconstant" | "nocons" | "noconst" => noconstant = true,
                            _ => {}
                        }
                    }
                    VaRModelSpec::Arima { ar_lags, d_order, ma_lags, noconstant }
                }
                "ewma" => {
                    let lambda = if mrest.trim().is_empty() {
                        None
                    } else {
                        let v: f64 = mrest.trim().parse().map_err(|_| rc_err(198, format!("invalid EWMA lambda '{}'", mrest.trim())))?;
                        if !(0.0 < v && v < 1.0) {
                            return Err(rc_err(198, "EWMA lambda must be in (0, 1)"));
                        }
                        Some(v)
                    };
                    let noconstant = split_top_options(mo).iter().any(|t| t.eq_ignore_ascii_case("noconstant") || t.eq_ignore_ascii_case("nocons"));
                    VaRModelSpec::Ewma { lambda, noconstant }
                }
                "arch" => {
                    let mut ar_lags = Vec::new();
                    let mut ma_lags = Vec::new();
                    let mut arch_lags = Vec::new();
                    let mut garch_lags = Vec::new();
                    let mut dist = ArchDist::Normal;
                    for tok in split_top_options(mo) {
                        let (tn, ta) = opt_name_and_arg(&tok);
                        match tn.as_str() {
                            "ar" => {
                                if let Some(s) = ta {
                                    for ns in super::parse_numlist(&s)? {
                                        if let Ok(v) = ns.parse::<usize>() { if v >= 1 { ar_lags.push(v); } }
                                    }
                                }
                            }
                            "ma" => {
                                if let Some(s) = ta {
                                    for ns in super::parse_numlist(&s)? {
                                        if let Ok(v) = ns.parse::<usize>() { if v >= 1 { ma_lags.push(v); } }
                                    }
                                }
                            }
                            "arch" => {
                                if let Some(s) = ta {
                                    for ns in super::parse_numlist(&s)? {
                                        if let Ok(v) = ns.parse::<usize>() { if v >= 1 { arch_lags.push(v); } }
                                    }
                                }
                            }
                            "garch" => {
                                if let Some(s) = ta {
                                    for ns in super::parse_numlist(&s)? {
                                        if let Ok(v) = ns.parse::<usize>() { if v >= 1 { garch_lags.push(v); } }
                                    }
                                }
                            }
                            "distribution" | "dist" => {
                                if let Some(s) = ta {
                                    let parts: Vec<&str> = s.split_whitespace().collect();
                                    let dn = parts.first().copied().unwrap_or("normal").to_ascii_lowercase();
                                    let sh = parts.get(1).and_then(|x| x.parse::<f64>().ok());
                                    dist = match dn.as_str() {
                                        "normal" | "gaussian" | "gauss" => ArchDist::Normal,
                                        "t" | "student" => ArchDist::StudentT(sh),
                                        "ged" => ArchDist::Ged(sh),
                                        other => return Err(rc_err(198, format!("unknown ARCH distribution '{other}'"))),
                                    };
                                }
                            }
                            _ => {}
                        }
                    }
                    VaRModelSpec::Arch { ar_lags, ma_lags, arch_lags, garch_lags, dist }
                }
                other => return Err(rc_err(198, format!("unknown finvalrisk model '{other}'"))),
            }
        } else {
            VaRModelSpec::None
        };

        let (var_names, var_labels, series_vecs, grid_vecs, has_gaps, tmin, tmax) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.is_empty() {
                return Err(rc_err(198, "finvalrisk requires at least one variable"));
            }
            let t_col = ds.column_index(&tvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut valid_rows = Vec::new();
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                if cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                    valid_rows.push((tv, r));
                    if tv < tmin { tmin = tv; }
                    if tv > tmax { tmax = tv; }
                }
            }
            valid_rows.sort_by(|a, b| a.0.total_cmp(&b.0));
            if valid_rows.len() < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            let obs0: Vec<(f64, usize, f64, Vec<f64>)> = valid_rows
                .iter()
                .map(|&(tv, r)| (tv, r, ds.rows[r][cols[0]].as_number().unwrap(), Vec::new()))
                .collect();
            let grid0 = super::ts_models_cmd::build_ts_grid(&obs0, 0, delta)?;
            let has_gaps = grid0.has_gaps;
            let mut gvecs = Vec::with_capacity(cols.len());
            for &c in &cols {
                let mut gv = vec![f64::NAN; grid0.row_idx.len()];
                for (pos, &r_opt) in grid0.row_idx.iter().enumerate() {
                    if let Some(r) = r_opt {
                        gv[pos] = ds.rows[r][c].as_number().unwrap();
                    }
                }
                gvecs.push(gv);
            }
            let vn: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            let vl: Vec<String> = cols
                .iter()
                .map(|&c| if ds.variables[c].label.is_empty() { ds.variables[c].name.clone() } else { ds.variables[c].label.clone() })
                .collect();
            let mut svecs = Vec::with_capacity(cols.len());
            for &c in &cols {
                svecs.push(valid_rows.iter().map(|&(_, r)| ds.rows[r][c].as_number().unwrap()).collect::<Vec<f64>>());
            }
            (vn, vl, svecs, gvecs, has_gaps, tmin, tmax)
        };
        if has_gaps && matches!(model_spec, VaRModelSpec::Ewma { .. } | VaRModelSpec::Arch { .. }) {
            return Err(rc_err(498, "sample may not contain gaps"));
        }

        if !quiet && !self.options.quiet {
            match &model_spec {
                VaRModelSpec::Arima { .. } => println!("Fitting ARIMA models ..."),
                VaRModelSpec::Ewma { .. } => println!("Fitting EWMA models ..."),
                VaRModelSpec::Arch { .. } => println!("Fitting ARCH models ..."),
                VaRModelSpec::None => {}
            }
        }

        let n_obs = series_vecs[0].len();
        let has_model = !matches!(model_spec, VaRModelSpec::None);
        let ncols = if has_model { 4 } else { 2 };

        // Fit model once per asset and compute quantiles for every requested percentile.
        let mut shape_vals: Vec<f64> = Vec::new();
        let mut err_family = "Normal";

        enum FittedAsset {
            None,
            Arima { mu_hat: Vec<f64>, sigma: f64, next_mu: f64, next_se: f64 },
            Ewma { mu: f64, h: Vec<f64>, h_next: f64 },
            Arch { yhat: Vec<f64>, h: Vec<f64>, yhat_next: f64, h_next: f64, dist: ArchDist, shape: Option<f64> },
        }

        let mut fitted_assets = Vec::with_capacity(var_names.len());
        for (i, ys) in series_vecs.iter().enumerate() {
            let fa = match &model_spec {
                VaRModelSpec::None => FittedAsset::None,
                VaRModelSpec::Arima { ar_lags, d_order, ma_lags, noconstant } => {
                    let g_y = &grid_vecs[i];
                    let y_work = diff_grid(g_y, *d_order);
                    let empty_exog = vec![Vec::new(); y_work.len()];
                    let fit = fit_arima(&var_names[i], &y_work, &[], &empty_exog, *d_order, ar_lags, ma_lags, !*noconstant, 300)
                        .map_err(|e| rc_err(498, e))?;
                    let (mu_hat, next_mu) = if *d_order > 0 {
                        let lvl_hat = integrate_grid(&fit.fitted_in_sample, g_y, *d_order);
                        let mut ext_preds = vec![f64::NAN; g_y.len() + 1];
                        ext_preds[..g_y.len()].copy_from_slice(&fit.fitted_in_sample);
                        ext_preds[g_y.len()] = fit.forecast_1;
                        let mut ext_y = vec![f64::NAN; g_y.len() + 1];
                        ext_y[..g_y.len()].copy_from_slice(g_y);
                        let ext_lvl = integrate_grid(&ext_preds, &ext_y, *d_order);
                        let nm = *ext_lvl.last().unwrap_or(&f64::NAN);
                        let finite_hat: Vec<f64> = lvl_hat
                            .into_iter()
                            .zip(g_y.iter())
                            .filter_map(|(pred, &obs)| (obs.is_finite() && pred.is_finite()).then_some(pred))
                            .collect();
                        (finite_hat, nm)
                    } else {
                        let finite_hat: Vec<f64> = fit
                            .fitted_in_sample
                            .into_iter()
                            .zip(g_y.iter())
                            .filter_map(|(pred, &obs)| (obs.is_finite() && pred.is_finite()).then_some(pred))
                            .collect();
                        (finite_hat, fit.forecast_1)
                    };
                    FittedAsset::Arima {
                        mu_hat,
                        sigma: fit.sigma,
                        next_mu,
                        next_se: fit.forecast_1_se,
                    }
                }
                VaRModelSpec::Ewma { lambda, noconstant } => {
                    let fit = fit_ewma(ys, *lambda, *noconstant).map_err(|e| rc_err(498, e))?;
                    shape_vals.push(fit.lambda);
                    FittedAsset::Ewma { mu: fit.mu, h: fit.h_in_sample, h_next: fit.h_next }
                }
                VaRModelSpec::Arch { ar_lags, ma_lags, arch_lags, garch_lags, dist } => {
                    let fit = fit_arch(&var_names[i], ys, &[], &[], true, ar_lags, ma_lags, arch_lags, garch_lags, *dist, None, 400)
                        .map_err(|e| rc_err(498, e))?;
                    match dist {
                        ArchDist::Normal => err_family = "Normal",
                        ArchDist::StudentT(_) => {
                            err_family = "Student's t";
                            if let Some(s) = fit.shape_est { shape_vals.push(s); }
                        }
                        ArchDist::Ged(_) => {
                            err_family = "Generalized error";
                            if let Some(s) = fit.shape_est { shape_vals.push(s); }
                        }
                    }
                    FittedAsset::Arch {
                        yhat: fit.yhat_in_sample,
                        h: fit.h_in_sample,
                        yhat_next: fit.yhat_next,
                        h_next: fit.h_next,
                        dist: *dist,
                        shape: fit.shape_est,
                    }
                }
            };
            fitted_assets.push(fa);
        }

        let shape_avg = if shape_vals.is_empty() {
            None
        } else {
            Some(shape_vals.iter().sum::<f64>() / (shape_vals.len() as f64))
        };

        let mut table_data = Vec::new();
        let mut table_rows = Vec::new();
        let mut blocks: Vec<(f64, Vec<[f64; 4]>)> = Vec::with_capacity(percentiles.len());
        for &pct in &percentiles {
            let z_norm = var_normal_z(pct);
            let mut brows = Vec::with_capacity(var_names.len());
            for (i, ys) in series_vecs.iter().enumerate() {
                let emp = stata_pctile(ys, pct, altdef);
                let norm = normal_var_quantile(ys, pct);
                let (m_hist, m_next) = match &fitted_assets[i] {
                    FittedAsset::None => (f64::NAN, f64::NAN),
                    FittedAsset::Arima { mu_hat, sigma, next_mu, next_se } => {
                        let hist = mu_hat.iter().map(|&m| m + z_norm * sigma).sum::<f64>() / (mu_hat.len() as f64);
                        (hist, next_mu + z_norm * next_se)
                    }
                    FittedAsset::Ewma { mu, h, h_next } => {
                        let hist = h.iter().map(|&ht| mu + z_norm * ht.sqrt()).sum::<f64>() / (h.len() as f64);
                        (hist, mu + z_norm * h_next.sqrt())
                    }
                    FittedAsset::Arch { yhat, h, yhat_next, h_next, dist, shape } => {
                        let p_prob = pct / 100.0;
                        let zq = match dist {
                            ArchDist::Normal => z_norm,
                            ArchDist::StudentT(_) => std_t_quantile(p_prob, shape.unwrap_or(10.0)),
                            ArchDist::Ged(_) => std_ged_quantile(p_prob, shape.unwrap_or(2.0)),
                        };
                        let hist = yhat
                            .iter()
                            .zip(h.iter())
                            .map(|(&yh, &ht)| yh + zq * ht.sqrt())
                            .sum::<f64>()
                            / (yhat.len() as f64);
                        (hist, yhat_next + zq * h_next.sqrt())
                    }
                };
                brows.push([emp, norm, m_hist, m_next]);
                table_data.push(emp);
                table_data.push(norm);
                if has_model {
                    table_data.push(m_hist);
                    table_data.push(m_next);
                }
                table_rows.push(format!("{pct}%:{}", var_names[i]));
            }
            blocks.push((pct, brows));
        }

        let mut tmat = StataMatrix::new(percentiles.len() * var_names.len(), ncols, table_data);
        tmat.row_names = table_rows;
        tmat.col_names = if has_model {
            vec!["empirical".into(), "normal".into(), "model_hist".into(), "model_onestep".into()]
        } else {
            vec!["empirical".into(), "normal".into()]
        };

        let tmins = format_time_val(tmin, &tfmt, &self.cwd);
        let tmaxs = format_time_val(tmax, &tfmt, &self.cwd);
        let tnexts = format_time_val(tmax + delta, &tfmt, &self.cwd);

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_results.insert("tmin".to_string(), Cell::Number(tmin));
        self.r_results.insert("tmax".to_string(), Cell::Number(tmax));
        self.r_results.insert("altdef".to_string(), Cell::Number(if altdef { 1.0 } else { 0.0 }));
        if let Some(sh) = shape_avg {
            self.r_results.insert("shape".to_string(), Cell::Number(sh));
        }
        if has_model {
            self.r_results.insert("model".to_string(), Cell::String(model_kind.clone()));
            if !model_opts_str.is_empty() {
                self.r_results.insert("modelopts".to_string(), Cell::String(model_opts_str));
            }
        }
        self.r_results.insert("tmins".to_string(), Cell::String(tmins.clone()));
        self.r_results.insert("tmaxs".to_string(), Cell::String(tmaxs.clone()));
        let pct_str: Vec<String> = percentiles.iter().map(|p| fmt_g(*p, 10)).collect();
        self.r_results.insert("percentiles".to_string(), Cell::String(pct_str.join(" ")));
        if is_levels {
            let lv_str: Vec<String> = percentiles.iter().map(|p| fmt_g(100.0 - p, 10)).collect();
            self.r_results.insert("levels".to_string(), Cell::String(lv_str.join(" ")));
        }
        self.r_matrices.insert("table".to_string(), tmat);

        if !quiet && !self.options.quiet {
            println!("Value-at-risk percentiles");
            if has_model {
                let mlabel = model_kind.to_ascii_uppercase();
                println!("Model: {mlabel}");
                println!("Error family: {err_family}");
                if let Some(sh) = shape_avg {
                    println!("Shape parameter = {sh:.2}");
                }
            }
            println!("Number of obs = {n_obs}");
            println!("Sample: {tmins} thru {tmaxs}");
            println!();
            let disp_names: Vec<String> = if novarlabel { var_names.clone() } else { var_labels };
            let max_lbl = disp_names.iter().map(|s| s.len()).max().unwrap_or(8).max(12);
            if has_model {
                let mlabel = model_kind.to_ascii_uppercase();
                println!("{:>max_lbl$} |                          {:>10}  {:>10}", "", mlabel, mlabel);
                println!("{:>max_lbl$} |  Empirical      Normal   historical    one step", "");
                println!("{}+{}", "-".repeat(max_lbl + 1), "-".repeat(48));
            } else {
                println!("{:>max_lbl$} |  Empirical      Normal", "");
                println!("{}+{}", "-".repeat(max_lbl + 1), "-".repeat(24));
            }
            for (bi, (pct, brows)) in blocks.iter().enumerate() {
                if bi > 0 {
                    println!();
                }
                println!("{}%", fmt_g(*pct, 10));
                for (i, vals) in brows.iter().enumerate() {
                    if has_model {
                        println!(
                            "{:>max_lbl$} | {:>10}  {:>10}  {:>11}  {:>10}",
                            disp_names[i],
                            fmt_coef_cell(vals[0], 6),
                            fmt_coef_cell(vals[1], 6),
                            fmt_coef_cell(vals[2], 6),
                            fmt_coef_cell(vals[3], 6),
                        );
                    } else {
                        println!(
                            "{:>max_lbl$} | {:>10}  {:>10}",
                            disp_names[i],
                            fmt_coef_cell(vals[0], 6),
                            fmt_coef_cell(vals[1], 6),
                        );
                    }
                }
            }
            if has_model {
                println!();
                println!("Note: One-step-ahead value at risk for {tnexts}.");
            }
        }
        Ok(())
    }
}
