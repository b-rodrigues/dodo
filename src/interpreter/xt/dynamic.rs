//! Interpreter handlers for Stata 19 dynamic panel GMM (`xtabond`, `xtdpd`,
//! `xtdpdsys`, `estat sargan`, `estat abond`) and panel VAR (`xtvar`,
//! `xtvarsoc`, `varwle`, `vargranger`, `varstable`, `irf`).

use std::collections::HashMap;
use std::fs;

use super::*;
use crate::output::println;
use crate::regression::{chi2_sf, normal_cdf, DesignTerm};
use crate::xt::dynamic::{DpdResult, XtvarResult};
pub(crate) fn format_ts_table_label(lag: usize, diff: usize) -> String {
    match (lag, diff) {
        (0, 0) => "--.".to_string(),
        (l, 0) => format!("L{l}."),
        (0, d) => format!("D{d}."),
        (1, 1) => "LD.".to_string(),
        (l, 1) => format!("L{l}D."),
        (1, d) => format!("LD{d}."),
        (l, d) => format!("L{l}D{d}."),
    }
}

use crate::xt::dynamic::{
    companion_eigenvalues, compute_dpd_ar_test, compute_xtvar_irf, eval_panel_lag_diff_vec,
    eval_panel_lag_vec, fit_dpd, fit_xtvar, pinv_sym_scaled, DpdCmdKind, DpdDgmmSpec,
    DpdLgmmSpec, DpdSpec, DpdVarLag, XtIrfSet, XtvarSpec,
};
use crate::xt::linear::{mat_vec, wald_zero_subset};
use crate::xt::{xml_escape, PanelKey};

// ---------------------------------------------------------------------------
// TS varlist expansion & variable abbreviation helpers
// ---------------------------------------------------------------------------

fn resolve_var_abbrev(ds: &Dataset, raw: &str) -> Result<(String, usize), String> {
    let want = raw.trim();
    if let Some(idx) = ds.variable_index(want) {
        return Ok((ds.variables[idx].name.clone(), idx));
    }
    let low = want.to_ascii_lowercase();
    let matches: Vec<(String, usize)> = ds
        .variables
        .iter()
        .enumerate()
        .filter(|(_, v)| v.name.to_ascii_lowercase().starts_with(&low))
        .map(|(i, v)| (v.name.clone(), i))
        .collect();
    if matches.len() == 1 {
        return Ok(matches[0].clone());
    }
    if matches.is_empty() {
        Err(rc_err(111, format!("variable {want} not found")))
    } else {
        Err(rc_err(111, format!("{want} ambiguous abbreviation")))
    }
}

/// Parse a compound or simple TS prefix such as `L`, `L1`, `L2`, `D`, `LD`, `L2D`
/// returning `(lag_order, diff_order)` if valid.
fn parse_lag_diff_prefix(prefix: &str) -> Option<(usize, usize)> {
    if prefix.is_empty() {
        return None;
    }
    let bytes = prefix.as_bytes();
    let mut i = 0usize;
    let mut lag_ord = 0usize;
    let mut diff_ord = 0usize;
    while i < bytes.len() {
        let ch = (bytes[i] as char).to_ascii_uppercase();
        i += 1;
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let ord = if i == start {
            1usize
        } else {
            prefix[start..i].parse::<usize>().ok()?
        };
        match ch {
            'L' => lag_ord += ord,
            'D' => diff_ord += ord,
            _ => return None,
        }
    }
    Some((lag_ord, diff_ord))
}

/// Join tokens split inside parentheses, e.g., `["l(0/2).(k", "ys)"]` -> `["l(0/2).(k ys)"]`.
fn join_paren_tokens(raw: &str) -> Vec<String> {
    let toks = split_names(raw);
    let mut joined = Vec::new();
    let mut i = 0usize;
    while i < toks.len() {
        let mut cur = toks[i].clone();
        let mut depth = cur.chars().filter(|&c| c == '(').count() as isize
            - cur.chars().filter(|&c| c == ')').count() as isize;
        while depth > 0 && i + 1 < toks.len() {
            i += 1;
            cur.push(' ');
            cur.push_str(&toks[i]);
            depth += toks[i].chars().filter(|&c| c == '(').count() as isize
                - toks[i].chars().filter(|&c| c == ')').count() as isize;
        }
        joined.push(cur);
        i += 1;
    }
    joined
}

/// Expand TS varlists including `l(0/2).(k ys)`, `L1.(w k)`, `L(0/1).w`, and `yr1980-yr1984`.
fn expand_dpd_varlist(ds: &Dataset, raw: &str) -> Result<Vec<(String, usize, usize, usize)>, String> {
    let joined = join_paren_tokens(raw);
    let mut out = Vec::new();
    let mut expanded_toks = Vec::new();
    for tok in &joined {
        // Handle `L(0/2).(k ys)` or `L1.(w k)` or `L.(w k)`
        if let Some((pfx, rest)) = tok.split_once(".(") {
            if let Some(inner) = rest.strip_suffix(')') {
                let inner_vars = split_names(inner);
                if pfx.contains('(') || parse_lag_diff_prefix(pfx).is_some() {
                    for v in &inner_vars {
                        expanded_toks.push(format!("{pfx}.{v}"));
                    }
                    continue;
                }
            }
        }
        expanded_toks.push(tok.clone());
    }
    let step1 = crate::interpreter::parser::expand_grouped_ts_tokens(&expanded_toks)?;
    for tok in step1 {
        if let Some((pfx, base_raw)) = tok.split_once('.') {
            if let Some((lag, diff)) = parse_lag_diff_prefix(pfx) {
                let (name, col) = resolve_var_abbrev(ds, base_raw)?;
                out.push((name, col, lag, diff));
                continue;
            }
        }
        // Check hyphen range or wildcard via expand_varlist_columns first.
        if let Ok(cols) = expand_varlist_columns(ds, &tok) {
            for c in cols {
                out.push((ds.variables[c].name.clone(), c, 0, 0));
            }
        } else {
            let (name, col) = resolve_var_abbrev(ds, &tok)?;
            out.push((name, col, 0, 0));
        }
    }
    Ok(out)
}

/// Split option tokens while preserving nested parentheses (e.g., `pre(w, lag(1,.))`).
fn split_top_options(raw: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0isize;
    let mut in_quote = false;
    for ch in raw.chars() {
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
                depth -= 1;
                cur.push(ch);
                if depth == 0 {
                    let t = cur.trim().to_string();
                    if !t.is_empty() {
                        out.push(t);
                    }
                    cur.clear();
                }
            }
            c if c.is_ascii_whitespace() && !in_quote && depth == 0 => {
                let t = cur.trim().to_string();
                if !t.is_empty() {
                    out.push(t);
                }
                cur.clear();
            }
            c => cur.push(c),
        }
    }
    let t = cur.trim().to_string();
    if !t.is_empty() {
        out.push(t);
    }
    out
}

fn parse_nested_paren<'a>(opt: &'a str, names: &[&str]) -> Option<&'a str> {
    let open = opt.find('(')?;
    if !opt.ends_with(')') {
        return None;
    }
    let key = opt[..open].trim().to_ascii_lowercase();
    if names.iter().any(|n| *n == key) {
        Some(&opt[open + 1..opt.len() - 1])
    } else {
        None
    }
}

fn parse_lag_pair_arg(raw: &str) -> Result<(usize, Option<Option<usize>>), String> {
    let cleaned = raw.replace(',', " ");
    let parts: Vec<&str> = cleaned.split_whitespace().collect();
    if parts.is_empty() || parts.len() > 2 {
        return Err(rc_err(198, format!("invalid lag specification: {raw}")));
    }
    let p1 = parts[0].trim();
    let lo = if p1 == "." {
        0
    } else {
        p1.parse::<usize>()
            .map_err(|_| rc_err(198, format!("invalid lag specification: {raw}")))?
    };
    let hi = if parts.len() == 2 {
        let p2 = parts[1].trim();
        if p2 == "." {
            Some(None)
        } else {
            let m = p2
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid lag specification: {raw}")))?;
            if m == 0 {
                return Err(rc_err(198, format!("invalid lag specification: {raw}")));
            }
            Some(Some(m))
        }
    } else {
        None
    };
    Ok((lo, hi))
}

fn z_crit_from_level(level: f64) -> f64 {
    let target = 0.5 + 0.5 * (level / 100.0).clamp(0.01, 0.9999);
    let (mut lo, mut hi) = (0.0_f64, 5.0_f64);
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if normal_cdf(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn fmt_dpd_num(v: f64, width: usize) -> String {
    if !v.is_finite() {
        return format!("{:>width$}", ".");
    }
    let av = v.abs();
    let s = if av >= 1000.0 {
        format!("{v:.2}")
    } else if av >= 100.0 {
        format!("{v:.4}")
    } else if av >= 10.0 {
        format!("{v:.5}")
    } else if av >= 1.0 {
        format!("{v:.6}")
    } else if av == 0.0 {
        "0".to_string()
    } else {
        let raw = format!("{v:.7}");
        let trimmed = raw.trim_end_matches('0');
        let trimmed = trimmed.trim_end_matches('.');
        if let Some(rest) = trimmed.strip_prefix("0.") {
            format!(".{rest}")
        } else if let Some(rest) = trimmed.strip_prefix("-0.") {
            format!("-.{rest}")
        } else {
            trimmed.to_string()
        }
    };
    format!("{s:>width$}")
}

fn fmt_short_z(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v.abs() < 1.0 && v != 0.0 {
        format!("{v:.5}")
    } else {
        format!("{v:.4}")
    }
}

fn print_grouped_ts_table(
    depvar: &str,
    vcetype_hdr: &str,
    names: &[String],
    coefs: &[f64],
    vcov: &[Vec<f64>],
    omitted: &[bool],
    level: f64,
) {
    let zc = z_crit_from_level(level);
    let lvl_s = if (level - level.round()).abs() < 1e-9 {
        format!("{:.0}", level.round())
    } else {
        format!("{level}")
    };
    println!("{}", "-".repeat(78));
    if !vcetype_hdr.is_empty() {
        println!("{:>12} | {:>11} {:>10}", "", "", vcetype_hdr);
    }
    println!(
        "{depvar:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
        "Coefficient", "std. err.", "z", "P>|z|"
    );
    println!("{}", "-".repeat(78));

    // Determine which base variable names appear with any lag >= 1 or diff >= 1.
    let mut has_ts_var: HashMap<String, bool> = HashMap::new();
    for nm in names {
        if let Some((pfx, base)) = nm.split_once('.') {
            if let Some((lag, diff)) = parse_lag_diff_prefix(pfx) {
                if lag >= 1 || diff >= 1 {
                    has_ts_var.insert(base.to_string(), true);
                }
            }
        }
    }
    let mut cur_group = String::new();
    for (i, nm) in names.iter().enumerate() {
        let (base_var, lag_label, is_grouped) = if nm == "_cons" {
            ("_cons".to_string(), "_cons".to_string(), false)
        } else if let Some((pfx, base)) = nm.split_once('.') {
            if let Some((lag, diff)) = parse_lag_diff_prefix(pfx) {
                let grp = has_ts_var.get(base).copied().unwrap_or(false);
                (base.to_string(), format_ts_table_label(lag, diff), grp)
            } else {
                (nm.clone(), nm.clone(), false)
            }
        } else {
            let grp = has_ts_var.get(nm).copied().unwrap_or(false);
            (nm.clone(), "--.".to_string(), grp)
        };

        if is_grouped {
            if cur_group != base_var {
                println!("{base_var:>12} |");
                cur_group = base_var;
            }
        } else {
            cur_group.clear();
        }

        let lbl = if is_grouped { &lag_label } else { nm };
        if omitted.get(i).copied().unwrap_or(false) {
            println!("{lbl:>12} | {:>11}  (omitted)", "0");
            continue;
        }
        let b = coefs[i];
        let se = vcov[i][i].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { f64::NAN };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        let lo = b - zc * se;
        let hi = b + zc * se;
        println!(
            "{lbl:>12} | {} {} {:>7.2} {:>7.3}  {} {}",
            fmt_dpd_num(b, 11),
            fmt_dpd_num(se, 10),
            z,
            p,
            fmt_dpd_num(lo, 10),
            fmt_dpd_num(hi, 10),
        );
    }
    println!("{}", "-".repeat(78));
}

fn build_r_table(coefs: &[f64], vcov: &[Vec<f64>], names: &[String], col_eqs: &[String], level: f64) -> StataMatrix {
    let k = coefs.len();
    let zc = z_crit_from_level(level);
    let mut data = vec![0.0; 9 * k];
    for i in 0..k {
        let b = coefs[i];
        let se = vcov[i][i].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { f64::NAN };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        data[i] = b;
        data[k + i] = se;
        data[2 * k + i] = z;
        data[3 * k + i] = p;
        data[4 * k + i] = b - zc * se;
        data[5 * k + i] = b + zc * se;
        data[6 * k + i] = f64::NAN;
        data[7 * k + i] = zc;
        data[8 * k + i] = 0.0;
    }
    StataMatrix {
        rows: 9,
        cols: k,
        data,
        row_names: vec![
            "b".into(),
            "se".into(),
            "z".into(),
            "pvalue".into(),
            "ll".into(),
            "ul".into(),
            "df".into(),
            "crit".into(),
            "eform".into(),
        ],
        col_names: names.to_vec(),
        row_eqs: vec![String::new(); 9],
        col_eqs: col_eqs.to_vec(),
    }
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // Dynamic Panel GMM: xtabond, xtdpd, xtdpdsys
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtabond(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_dpd_ab_or_sys(DpdCmdKind::Xtabond, rest, quiet)
    }

    pub(in crate::interpreter) fn exec_xtdpdsys(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_dpd_ab_or_sys(DpdCmdKind::Xtdpdsys, rest, quiet)
    }

    fn print_dpd_results(res: &DpdResult, level: f64) {
        let spec = &res.spec;
        let vcetype_hdr = if spec.robust {
            if spec.twostep {
                "WC-robust"
            } else {
                "Robust"
            }
        } else {
            ""
        };
        for note in &res.omitted_div_notes {
            println!("{note}");
        }
        for note in &res.omitted_x_notes {
            println!("{note}");
        }
        let title = match spec.cmd_kind {
            DpdCmdKind::Xtabond => "Arellano-Bond dynamic panel-data estimation",
            DpdCmdKind::Xtdpd => "Dynamic panel-data estimation",
            DpdCmdKind::Xtdpdsys => "System dynamic panel-data estimation",
        };
        println!(
            "{title:<48}Number of obs      = {:>10}",
            coef_table::fmt_int_commas(res.n_obs)
        );
        println!(
            "{:<48}Number of groups   = {:>10}",
            format!("Group variable: {}", spec.panel_var),
            coef_table::fmt_int_commas(res.n_g)
        );
        println!(
            "{:<48}Obs per group:",
            format!("Time variable: {}", spec.time_var)
        );
        println!("{:<48}               min = {:>10}", "", res.g_min);
        println!("{:<48}               avg = {:>10.6}", "", res.g_avg);
        println!("{:<48}               max = {:>10}", "", res.g_max);
        let inst_str = format!("Number of instruments = {:>9}", res.zrank);
        println!(
            "{inst_str:<48}Wald chi2({})       = {:>10.2}",
            res.df_m, res.chi2
        );
        println!("{:<48}Prob > chi2        = {:>10.4}", "", res.p_chi2);
        println!(
            "{}",
            if spec.twostep {
                "Two-step results"
            } else {
                "One-step results"
            }
        );
        if spec.robust {
            println!(
                "{:>78}",
                format!("(Std. err. adjusted for clustering on {})", spec.panel_var)
            );
        }
        print_grouped_ts_table(
            &spec.depvar,
            vcetype_hdr,
            &res.coef_names,
            &res.coefs,
            &res.vcov,
            &res.omitted,
            level,
        );
        println!("Instruments for differenced equation");
        if !res.diff_gmm_legend.is_empty() {
            println!("        GMM-type: {}", res.diff_gmm_legend.join(" "));
        }
        if !res.diff_std_legend.is_empty() {
            println!("        Standard: {}", res.diff_std_legend.join(" "));
        }
        if res.has_level_eq {
            println!("Instruments for level equation");
            if !res.level_gmm_legend.is_empty() {
                println!("        GMM-type: {}", res.level_gmm_legend.join(" "));
            }
            if !res.level_std_legend.is_empty() {
                println!("        Standard: {}", res.level_std_legend.join(" "));
            }
        }
    }

    fn print_xtvar_results(res: &XtvarResult, eff_level: f64) {
        let spec = &res.spec;
        let vcetype_hdr = if spec.vce_wcrobust { "WC robust" } else { "Robust" };
        let dep_names: Vec<String> = spec.depvars.iter().map(|(v, _)| v.clone()).collect();
        let endog_names: Vec<String> = spec.endog.iter().map(|(v, _)| v.clone()).collect();
        let hi_str = res
            .inst_lag_hi
            .map_or_else(|| ".".to_string(), |h| h.to_string());
        let mut inst_vars = dep_names.clone();
        inst_vars.extend(endog_names.iter().cloned());

        println!(
            "{:<48}Number of obs     = {:>10}",
            "Panel-data vector autoregression",
            coef_table::fmt_int_commas(res.n_obs)
        );
        println!(
            "{:<48}Number of groups  = {:>10}",
            format!("Group variable: {}", spec.panel_var),
            coef_table::fmt_int_commas(res.n_g)
        );
        println!(
            "{:<48}Obs per group:",
            format!("Time variable: {}", spec.time_var)
        );
        println!("{:<48}              min = {:>10}", "", res.g_min);
        println!("{:<48}              avg = {:>10.1}", "", res.g_avg);
        println!("{:<48}              max = {:>10}", "", res.g_max);
        let mc_note = if spec.collapse { " (collapsed)" } else { "" };
        println!(
            "Number of moment conditions = {}{mc_note}",
            res.n_mc
        );
        println!(
            "Fixed-effects transform: {}",
            if spec.transform_fod { "FOD" } else { "FD" }
        );
        println!(
            "{}",
            if spec.onestep {
                "One-step results"
            } else {
                "Two-step results"
            }
        );
        let zc = z_crit_from_level(eff_level);
        let lvl_s = if (eff_level - eff_level.round()).abs() < 1e-9 {
            format!("{:.0}", eff_level.round())
        } else {
            format!("{eff_level}")
        };
        println!("{}", "-".repeat(78));
        println!("{:>12} | {:>11} {:>10}", "", "", vcetype_hdr);
        println!(
            "{:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
            "", "Coefficient", "std. err.", "z", "P>|z|"
        );
        println!("{}", "-".repeat(78));
        for (eq, eq_name) in dep_names.iter().enumerate() {
            println!("{eq_name:<12} |");
            let mut cur_var = String::new();
            for (pj, rname) in res.eq_reg_names.iter().enumerate() {
                let idx = eq * res.p_eq + pj;
                let lbl = if let Some((pfx, base)) = rname.split_once('.') {
                    if cur_var != base {
                        println!("{base:>12} |");
                        cur_var = base.to_string();
                    }
                    format!("{pfx}.")
                } else {
                    cur_var.clear();
                    rname.clone()
                };
                let b = res.theta[idx];
                let se = res.vcov[idx][idx].max(0.0).sqrt();
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = if z.is_finite() {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                } else {
                    f64::NAN
                };
                println!(
                    "{lbl:>12} | {} {} {:>7.2} {:>7.3}  {} {}",
                    fmt_dpd_num(b, 11),
                    fmt_dpd_num(se, 10),
                    z,
                    p,
                    fmt_dpd_num(b - zc * se, 10),
                    fmt_dpd_num(b + zc * se, 10),
                );
            }
            if eq + 1 < dep_names.len() {
                println!("{}", "-".repeat(78));
            }
        }
        println!("{}", "-".repeat(78));
        println!(
            "Hansen's test of overid. restrictions: chi2({}) = {:.2}   Prob > chi2 = {:.3}",
            res.df_j, res.j_stat, res.p_j
        );
        if !endog_names.is_empty() {
            println!("Added endogenous: {}", endog_names.join(" "));
        }
        println!(
            "GMM-type instruments: L({}/{}).({})",
            res.inst_lag_lo,
            hi_str,
            inst_vars.join(" ")
        );
    }

    fn exec_dpd_ab_or_sys(&mut self, kind: DpdCmdKind, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (varlist_str, qualifiers) = split_qualifiers(main)?;

        let mut lags = 1usize;
        let mut noconstant = false;
        let mut twostep = false;
        let mut robust = false;
        let mut artests = 2usize;
        let mut maxldep: Option<usize> = None;
        let mut maxlags: Option<usize> = None;
        let mut pre_raws: Vec<String> = Vec::new();
        let mut endog_raws: Vec<String> = Vec::new();
        let mut level_opt: Option<f64> = None;
        let mut est_opt_seen = false;

        for opt in split_top_options(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "noconstant" | "nocons" | "noconst") {
                noconstant = true;
                est_opt_seen = true;
            } else if matches!(low.as_str(), "twostep" | "twost" | "two") {
                twostep = true;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["lags", "lag"]) {
                lags = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid lags({inner})")))?;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["maxldep", "maxld"]) {
                let t = inner.trim();
                maxldep = if t == "." { None } else { Some(t.parse::<usize>().map_err(|_| rc_err(198, format!("invalid maxldep({t})")))?) };
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["maxlags", "maxlag"]) {
                let t = inner.trim();
                maxlags = if t == "." { None } else { Some(t.parse::<usize>().map_err(|_| rc_err(198, format!("invalid maxlags({t})")))?) };
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["artests", "artest"]) {
                artests = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid artests({inner})")))?;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["vce"]) {
                let vl = inner.trim().to_ascii_lowercase();
                if matches!(vl.as_str(), "robust" | "robus" | "robu" | "rob" | "r") {
                    robust = true;
                } else if vl == "gmm" {
                    robust = false;
                } else {
                    return Err(rc_err(198, format!("vce({inner}) not allowed")));
                }
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["pre", "predetermined"]) {
                pre_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["endogenous", "endog", "endo"]) {
                endog_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["level", "l", "lev"]) {
                level_opt = Some(parse_level_option(inner)?);
            } else if matches!(low.as_str(), "vsquish" | "nolstretch" | "coeflegend" | "diffvars")
            {
                // accepted reporting options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if varlist_str.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            if active_cmd != kind.as_str() {
                return Err(rc_err(301, "last estimates not found"));
            }
            if est_opt_seen {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let res = self
                .last_dpd
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let eff_level = level_opt.unwrap_or(self.level);
            let col_eqs = vec![String::new(); res.coef_names.len()];
            let r_table = build_r_table(&res.coefs, &res.vcov, &res.coef_names, &col_eqs, eff_level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level));
            self.r_matrices.insert("table".to_string(), r_table);
            if !quiet {
                Self::print_dpd_results(&res, eff_level);
            }
            return Ok(());
        }

        let ivar = self.resolve_xt_panel_var(None)?;
        let tvar = self
            .resolve_xt_time_var(None)
            .ok_or_else(|| rc_err(459, "time variable not set; use xtset varname timevar"))?;
        let delta = self.resolve_xt_delta();

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let panel_col = ds.column_index(&ivar)?;
        let time_col = ds.column_index(&tvar)?;
        let if_mask = self.selected_mask(ds, &qualifiers)?;

        let var_items = expand_dpd_varlist(ds, &varlist_str)?;
        if var_items.is_empty() {
            return Err(rc_err(102, "varlist required"));
        }
        let (depvar, dep_col, dep_lag, dep_diff) = var_items[0].clone();
        if dep_lag > 0 || dep_diff > 0 {
            return Err(rc_err(198, "time-series operators not allowed on dependent variable"));
        }

        // Build x_specs: L1..L<lags>.depvar, then pre()/endogenous() vars, then exogenous varlist.
        let mut x_specs: Vec<DpdVarLag> = Vec::new();
        for l in 1..=lags {
            x_specs.push(DpdVarLag {
                var: depvar.clone(),
                col: dep_col,
                lag: l,
                diff: 0,
            });
        }
        let mut dgmm_specs: Vec<DpdDgmmSpec> = vec![DpdDgmmSpec {
            var: depvar.clone(),
            col: dep_col,
            base_lag: 0,
            min_lag: 2,
            max_lag: maxldep,
        }];
        let mut lgmm_specs: Vec<DpdLgmmSpec> = Vec::new();
        if kind == DpdCmdKind::Xtdpdsys {
            lgmm_specs.push(DpdLgmmSpec {
                var: depvar.clone(),
                col: dep_col,
                base_lag: 0,
                diff_lag: 1,
            });
        }

        // Helper for pre() and endogenous().
        let mut parse_pe = |raw: &str, is_endog: bool| -> Result<(), String> {
            let (vpart, opart) = split_comma(raw);
            let mut p_lags = 0usize;
            let mut m_lags: Option<usize> = maxlags;
            for sub_opt in split_top_options(opart) {
                if let Some(inner) = parse_nested_paren(&sub_opt, &["lagstruct", "lag", "lags"]) {
                    let (p, m) = parse_lag_pair_arg(inner)?;
                    p_lags = p;
                    if let Some(mm) = m {
                        m_lags = mm;
                    }
                } else {
                    return Err(rc_err(198, format!("invalid option {sub_opt}")));
                }
            }
            let vars = expand_dpd_varlist(ds, vpart)?;
            for (vname, vcol, vlag, vdiff) in vars {
                if vdiff > 0 || vlag > 0 {
                    return Err(rc_err(198, "time-series operators not allowed in pre() or endogenous()"));
                }
                for l in 0..=p_lags {
                    x_specs.push(DpdVarLag {
                        var: vname.clone(),
                        col: vcol,
                        lag: l,
                        diff: 0,
                    });
                }
                dgmm_specs.push(DpdDgmmSpec {
                    var: vname.clone(),
                    col: vcol,
                    base_lag: p_lags,
                    min_lag: if is_endog { 2 } else { 1 },
                    max_lag: m_lags,
                });
                if kind == DpdCmdKind::Xtdpdsys {
                    let base_l = if is_endog { p_lags } else { p_lags.saturating_sub(1) };
                    lgmm_specs.push(DpdLgmmSpec {
                        var: vname,
                        col: vcol,
                        base_lag: base_l,
                        diff_lag: 1,
                    });
                }
            }
            Ok(())
        };
        for pr in &pre_raws {
            parse_pe(pr, false)?;
        }
        for er in &endog_raws {
            parse_pe(er, true)?;
        }

        let mut div_specs: Vec<(DpdVarLag, bool)> = Vec::new();
        for (vname, vcol, lag, diff) in var_items.into_iter().skip(1) {
            let vl = DpdVarLag {
                var: vname,
                col: vcol,
                lag,
                diff,
            };
            x_specs.push(vl.clone());
            div_specs.push((vl, false));
        }

        let spec = DpdSpec {
            cmd_kind: kind,
            depvar,
            dep_col,
            panel_var: ivar,
            panel_col,
            time_var: tvar,
            time_col,
            delta,
            x_specs,
            has_cons: !noconstant,
            hascons_opt: false,
            div_specs,
            dgmm_specs,
            lgmm_specs,
            liv_specs: Vec::new(),
            twostep,
            robust,
            fodeviation: false,
            artests,
            if_mask,
        };
        let cmdline = format!("{} {rest}", kind.as_str());
        self.finish_dpd_command(spec, cmdline, level_opt, quiet)
    }

    pub(in crate::interpreter) fn exec_xtdpd(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (varlist_str, qualifiers) = split_qualifiers(main)?;

        let mut noconstant = false;
        let mut hascons_opt = false;
        let mut twostep = false;
        let mut fodeviation = false;
        let mut robust = false;
        let mut artests = 2usize;
        let mut dgmm_raws: Vec<String> = Vec::new();
        let mut lgmm_raws: Vec<String> = Vec::new();
        let mut div_raws: Vec<String> = Vec::new();
        let mut liv_raws: Vec<String> = Vec::new();
        let mut iv_raws: Vec<String> = Vec::new();
        let mut level_opt: Option<f64> = None;
        let mut est_opt_seen = false;

        for opt in split_top_options(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "noconstant" | "nocons" | "noconst") {
                noconstant = true;
                est_opt_seen = true;
            } else if matches!(low.as_str(), "hascons" | "hascon") {
                hascons_opt = true;
                est_opt_seen = true;
            } else if matches!(low.as_str(), "twostep" | "twost" | "two") {
                twostep = true;
                est_opt_seen = true;
            } else if matches!(low.as_str(), "fodeviation" | "fodev" | "fod") {
                fodeviation = true;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["dgmmiv", "dgmm"]) {
                dgmm_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["lgmmiv", "lgmm"]) {
                lgmm_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["div"]) {
                div_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["liv"]) {
                liv_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["iv"]) {
                iv_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["artests", "artest"]) {
                artests = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid artests({inner})")))?;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["vce"]) {
                let vl = inner.trim().to_ascii_lowercase();
                if matches!(vl.as_str(), "robust" | "robus" | "robu" | "rob" | "r") {
                    robust = true;
                } else if vl == "gmm" {
                    robust = false;
                } else {
                    return Err(rc_err(198, format!("vce({inner}) not allowed")));
                }
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["level", "l", "lev"]) {
                level_opt = Some(parse_level_option(inner)?);
            } else if matches!(low.as_str(), "vsquish" | "nolstretch" | "coeflegend")
            {
                // accepted reporting options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if varlist_str.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            if active_cmd != "xtdpd" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if est_opt_seen {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let res = self
                .last_dpd
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let eff_level = level_opt.unwrap_or(self.level);
            let col_eqs = vec![String::new(); res.coef_names.len()];
            let r_table = build_r_table(&res.coefs, &res.vcov, &res.coef_names, &col_eqs, eff_level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level));
            self.r_matrices.insert("table".to_string(), r_table);
            if !quiet {
                Self::print_dpd_results(&res, eff_level);
            }
            return Ok(());
        }

        if dgmm_raws.is_empty() {
            return Err(rc_err(198, "option dgmmiv() required"));
        }

        let ivar = self.resolve_xt_panel_var(None)?;
        let tvar = self
            .resolve_xt_time_var(None)
            .ok_or_else(|| rc_err(459, "time variable not set; use xtset varname timevar"))?;
        let delta = self.resolve_xt_delta();

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let panel_col = ds.column_index(&ivar)?;
        let time_col = ds.column_index(&tvar)?;
        let if_mask = self.selected_mask(ds, &qualifiers)?;

        let var_items = expand_dpd_varlist(ds, &varlist_str)?;
        if var_items.is_empty() {
            return Err(rc_err(102, "varlist required"));
        }
        let (depvar, dep_col, dep_lag, dep_diff) = var_items[0].clone();
        if dep_diff > 0 || dep_lag > 0 {
            return Err(rc_err(198, "time-series operators not allowed on dependent variable"));
        }
        let x_specs: Vec<DpdVarLag> = var_items
            .into_iter()
            .skip(1)
            .map(|(v, c, lag, diff)| DpdVarLag {
                var: v,
                col: c,
                lag,
                diff,
            })
            .collect();

        let mut dgmm_specs = Vec::new();
        for raw in &dgmm_raws {
            let (vpart, opart) = split_comma(raw);
            let mut min_lag = 2usize;
            let mut max_lag: Option<usize> = None;
            for sub in split_top_options(opart) {
                if let Some(inner) = parse_nested_paren(&sub, &["lagrange", "lagr", "lag"]) {
                    let (lo, hi) = parse_lag_pair_arg(inner)?;
                    min_lag = lo;
                    max_lag = hi.unwrap_or(None);
                } else {
                    return Err(rc_err(198, format!("invalid dgmmiv option: {sub}")));
                }
            }
            for (v, c, base_lag, vdiff) in expand_dpd_varlist(ds, vpart)? {
                if vdiff > 0 {
                    return Err(rc_err(198, "difference operator D. not allowed in dgmmiv()"));
                }
                dgmm_specs.push(DpdDgmmSpec {
                    var: v,
                    col: c,
                    base_lag,
                    min_lag,
                    max_lag,
                });
            }
        }

        let mut lgmm_specs = Vec::new();
        for raw in &lgmm_raws {
            let (vpart, opart) = split_comma(raw);
            let mut diff_lag = 1usize;
            for sub in split_top_options(opart) {
                if let Some(inner) = parse_nested_paren(&sub, &["lag"]) {
                    diff_lag = inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid lgmmiv lag({inner})")))?;
                } else {
                    return Err(rc_err(198, format!("invalid lgmmiv option: {sub}")));
                }
            }
            for (v, c, base_lag, vdiff) in expand_dpd_varlist(ds, vpart)? {
                if vdiff > 0 {
                    return Err(rc_err(198, "difference operator D. not allowed in lgmmiv()"));
                }
                lgmm_specs.push(DpdLgmmSpec {
                    var: v,
                    col: c,
                    base_lag,
                    diff_lag,
                });
            }
        }
        if fodeviation && !lgmm_specs.is_empty() {
            return Err(rc_err(
                198,
                "fodeviation may not be combined with lgmmiv()",
            ));
        }

        let mut div_specs = Vec::new();
        for raw in &div_raws {
            let (vpart, opart) = split_comma(raw);
            let nodiff = opart.to_ascii_lowercase().contains("nodiff");
            for (v, c, lag, diff) in expand_dpd_varlist(ds, vpart)? {
                div_specs.push((
                    DpdVarLag {
                        var: v,
                        col: c,
                        lag,
                        diff,
                    },
                    nodiff,
                ));
            }
        }
        let mut liv_specs = Vec::new();
        for raw in &liv_raws {
            for (v, c, lag, diff) in expand_dpd_varlist(ds, raw)? {
                liv_specs.push(DpdVarLag {
                    var: v,
                    col: c,
                    lag,
                    diff,
                });
            }
        }
        for raw in &iv_raws {
            let (vpart, opart) = split_comma(raw);
            let nodiff = opart.to_ascii_lowercase().contains("nodiff");
            for (v, c, lag, diff) in expand_dpd_varlist(ds, vpart)? {
                let vl = DpdVarLag {
                    var: v,
                    col: c,
                    lag,
                    diff,
                };
                div_specs.push((vl.clone(), nodiff));
                liv_specs.push(vl);
            }
        }

        let spec = DpdSpec {
            cmd_kind: DpdCmdKind::Xtdpd,
            depvar,
            dep_col,
            panel_var: ivar,
            panel_col,
            time_var: tvar,
            time_col,
            delta,
            x_specs,
            has_cons: !noconstant,
            hascons_opt,
            div_specs,
            dgmm_specs,
            lgmm_specs,
            liv_specs,
            twostep,
            robust,
            fodeviation,
            artests,
            if_mask,
        };
        let cmdline = format!("xtdpd {rest}");
        self.finish_dpd_command(spec, cmdline, level_opt, quiet)
    }

    fn finish_dpd_command(&mut self, spec: DpdSpec, cmdline: String, level_opt: Option<f64>, quiet: bool) -> Result<(), String> {
        self.with_display_level(level_opt, |interp| interp.finish_dpd_command_inner(spec, cmdline, quiet))
    }

    fn finish_dpd_command_inner(&mut self, spec: DpdSpec, cmdline: String, quiet: bool) -> Result<(), String> {
        let res = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            fit_dpd(ds, &spec)?
        };

        let vcetype_hdr = if spec.robust {
            if spec.twostep {
                "WC-robust"
            } else {
                "Robust"
            }
        } else {
            ""
        };
        let cmd_str = spec.cmd_kind.as_str();
        if !quiet {
            Self::print_dpd_results(&res, self.level);
        }

        // Build `e()` results, `e(b)`, `e(V)`, `r(table)`, `e(sample)`, and `last_regression`.
        let k_full = res.coef_names.len();
        let ses: Vec<f64> = (0..k_full).map(|i| res.vcov[i][i].max(0.0).sqrt()).collect();
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String(cmd_str.to_string()));
        e_map.insert("cmdline".to_string(), Cell::String(cmdline));
        e_map.insert("depvar".to_string(), Cell::String(spec.depvar.clone()));
        e_map.insert("ivar".to_string(), Cell::String(spec.panel_var.clone()));
        e_map.insert("tvar".to_string(), Cell::String(spec.time_var.clone()));
        e_map.insert(
            "vce".to_string(),
            Cell::String(if spec.robust { "robust" } else { "gmm" }.to_string()),
        );
        if !vcetype_hdr.is_empty() {
            e_map.insert("vcetype".to_string(), Cell::String(vcetype_hdr.to_string()));
        }
        if spec.twostep {
            e_map.insert("twostep".to_string(), Cell::String("twostep".to_string()));
        }
        if res.is_system_macro {
            e_map.insert("system".to_string(), Cell::String("system".to_string()));
        }
        e_map.insert(
            "transform".to_string(),
            Cell::String(if spec.fodeviation { "fodeviation" } else { "firstdiff" }.to_string()),
        );
        e_map.insert("properties".to_string(), Cell::String("b V".to_string()));
        e_map.insert("estat_cmd".to_string(), Cell::String(format!("{cmd_str}_estat")));
        e_map.insert("predict".to_string(), Cell::String(format!("{cmd_str}_p")));
        e_map.insert("marginsok".to_string(), Cell::String("xb".to_string()));
        e_map.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        e_map.insert("N_g".to_string(), Cell::Number(res.n_g as f64));
        e_map.insert("df_m".to_string(), Cell::Number(res.df_m as f64));
        e_map.insert("g_min".to_string(), Cell::Number(res.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(res.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(res.g_max as f64));
        e_map.insert("t_min".to_string(), Cell::Number(res.t_min));
        e_map.insert("t_max".to_string(), Cell::Number(res.t_max));
        e_map.insert("chi2".to_string(), Cell::Number(res.chi2));
        e_map.insert("rank".to_string(), Cell::Number(res.rank as f64));
        e_map.insert("zrank".to_string(), Cell::Number(res.zrank as f64));
        e_map.insert("sig2".to_string(), Cell::Number(res.sig2));
        e_map.insert("rss".to_string(), Cell::Number(res.rss));
        e_map.insert("artests".to_string(), Cell::Number(spec.artests as f64));
        if !spec.robust {
            e_map.insert("sargan".to_string(), Cell::Number(res.sargan));
        }
        for &(m, z, _) in &res.arm {
            e_map.insert(format!("arm{m}"), Cell::Number(z));
        }

        let col_eqs = vec![String::new(); k_full];
        let b_mat = StataMatrix {
            rows: 1,
            cols: k_full,
            data: res.coefs.clone(),
            row_names: vec!["y1".into()],
            col_names: res.coef_names.clone(),
            row_eqs: vec![String::new()],
            col_eqs: col_eqs.clone(),
        };
        let mut v_data = Vec::with_capacity(k_full * k_full);
        for row in &res.vcov {
            v_data.extend_from_slice(row);
        }
        let v_mat = StataMatrix {
            rows: k_full,
            cols: k_full,
            data: v_data,
            row_names: res.coef_names.clone(),
            col_names: res.coef_names.clone(),
            row_eqs: col_eqs.clone(),
            col_eqs: col_eqs.clone(),
        };
        let r_table = build_r_table(&res.coefs, &res.vcov, &res.coef_names, &col_eqs, self.level);

        // Populate `FittedRegression` so `test`, `lincom`, `margins`, `estat summarize/vce`, and `estimates` work.
        let mut terms: Vec<DesignTerm> = Vec::new();
        let mut term_names: Vec<String> = Vec::new();
        for nm in &res.coef_names {
            if nm == "_cons" {
                continue;
            }
            term_names.push(nm.clone());
            let base_nm = nm.split_once('.').map_or(nm.as_str(), |(_, b)| b);
            let bcol = self
                .dataset
                .as_ref()
                .and_then(|ds| ds.variable_index(base_nm))
                .unwrap_or(spec.dep_col);
            terms.push(DesignTerm::Continuous(bcol));
        }
        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: spec.dep_col,
            depvar_name: spec.depvar.clone(),
            term_names,
            terms,
            coefs: res.coefs.clone(),
            ses: ses.clone(),
            vcov: res.vcov.clone(),
            noconstant: !spec.has_cons,
            sample_mask: res.sample_mask.clone(),
            n_obs: res.n_obs,
            df_m: res.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: res.rss,
            r2: 0.0,
            r2_a: 0.0,
            rmse: res.sig2.max(0.0).sqrt(),
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(res.chi2),
            r2_p: None,
            rank: res.rank,
            vce: if spec.robust { VceMode::Robust } else { VceMode::Ols },
            n_clust: if spec.robust { Some(res.n_g) } else { None },
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: e_map.clone(),
        };

        self.e_results = e_map;
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_sample = Some(res.sample_mask.clone());
        let mut bc = HashMap::with_capacity(k_full);
        let mut sc = HashMap::with_capacity(k_full);
        for (i, nm) in res.coef_names.iter().enumerate() {
            bc.insert(nm.clone(), res.coefs[i]);
            sc.insert(nm.clone(), ses[i]);
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);
        self.r_results.clear();
        self.r_results
            .insert("level".to_string(), Cell::Number(self.level));
        self.r_matrices.clear();
        self.r_matrices.insert("table".to_string(), r_table);
        self.clear_xt_est_state();
        self.last_regression = Some(fitted);
        self.last_dpd = Some(res);
        Ok(())
    }

    pub(in crate::interpreter) fn exec_estat_sargan(&mut self, _rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_dpd
            .as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if res.spec.robust {
            return Err(rc_err(
                198,
                "Sargan test cannot be calculated after vce(robust)",
            ));
        }
        if !quiet {
            println!("Sargan test of overidentifying restrictions");
            println!("H0: Overidentifying restrictions are valid");
            println!();
            println!("chi2({}) = {:>10.5}", res.sargan_df, res.sargan);
            println!("Prob > chi2 = {:>10.4}", res.sargan_p);
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(res.sargan));
        self.r_results
            .insert("df".to_string(), Cell::Number(res.sargan_df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(res.sargan_p));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_estat_abond(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts) = split_comma(rest);
        let mut req_order: Option<usize> = None;
        for opt in split_top_options(opts) {
            if let Some(inner) = parse_nested_paren(&opt, &["artests", "artest"]) {
                req_order = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid artests({inner})")))?,
                );
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let res = self
            .last_dpd
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if res.spec.fodeviation {
            return Err(rc_err(
                198,
                "estat abond is not appropriate after xtdpd, fodeviation",
            ));
        }
        if !res.spec.twostep && !res.spec.robust && res.has_level_eq {
            return Err(rc_err(
                198,
                "Arellano-Bond test cannot be calculated after one-step system estimator without vce(robust)",
            ));
        }
        let max_m = req_order.unwrap_or(res.spec.artests).max(1);
        let mut rows: Vec<(usize, f64, f64)> = Vec::with_capacity(max_m);
        for m in 1..=max_m {
            if let Some(&cached) = res.arm.iter().find(|&&(ord, _, _)| ord == m) {
                rows.push(cached);
            } else {
                let (z, p) = compute_dpd_ar_test(&res, m);
                rows.push((m, z, p));
            }
        }
        if !quiet {
            println!("Arellano-Bond test for zero autocorrelation in first-differenced errors");
            println!("H0: No autocorrelation");
            println!();
            println!("{:>7} | {:>10}  {:>8}", "Order", "z", "Prob > z");
            println!("{}", "-".repeat(32));
            for &(m, z, p) in &rows {
                println!("{m:>7} | {:>10}  {:>8.4}", fmt_short_z(z), p);
            }
            println!("{}", "-".repeat(32));
        }
        self.r_results.clear();
        for &(m, z, p) in &rows {
            self.r_results.insert(format!("arm{m}"), Cell::Number(z));
            self.r_results.insert(format!("p{m}"), Cell::Number(p));
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Panel VAR: xtvar
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtvar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (varlist_str, qualifiers) = split_qualifiers(main)?;

        let mut lags = 1usize;
        let mut minldep = 1usize;
        let mut maxldep: Option<usize> = None;
        let mut collapse = false;
        let mut transform_fod = true;
        let mut onestep = false;
        let mut vce_opt: Option<String> = None;
        let mut winitial_xt = true;
        let mut exog_raws: Vec<String> = Vec::new();
        let mut endog_raws: Vec<String> = Vec::new();
        let mut predet_raws: Vec<String> = Vec::new();
        let mut level_opt: Option<f64> = None;
        let mut est_opt_seen = false;

        for opt in split_top_options(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "fodeviation" | "fodev" | "fod") {
                transform_fod = true;
                est_opt_seen = true;
            } else if low == "fd" {
                transform_fod = false;
                est_opt_seen = true;
            } else if matches!(low.as_str(), "collapse" | "collap" | "coll") {
                collapse = true;
                est_opt_seen = true;
            } else if matches!(low.as_str(), "onestep" | "onest") {
                onestep = true;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["lags", "lag"]) {
                lags = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid lags({inner})")))?;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["minldep", "minld"]) {
                minldep = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid minldep({inner})")))?;
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["maxldep", "maxld"]) {
                let t = inner.trim();
                maxldep = if t == "." {
                    None
                } else {
                    Some(
                        t.parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid maxldep({t})")))?,
                    )
                };
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["exogenous", "exog", "exo"]) {
                exog_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["endogenous", "endog", "endo"]) {
                endog_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["predetermined", "predet", "pre"]) {
                predet_raws.push(inner.to_string());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["vce"]) {
                vce_opt = Some(inner.trim().to_ascii_lowercase());
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["winitial", "winit"]) {
                let wl = inner.trim().to_ascii_lowercase();
                if wl.starts_with("id") {
                    winitial_xt = false;
                } else if wl == "xt" {
                    winitial_xt = true;
                } else {
                    return Err(rc_err(198, format!("invalid winitial({inner})")));
                }
                est_opt_seen = true;
            } else if let Some(inner) = parse_nested_paren(&opt, &["level", "l", "lev"]) {
                level_opt = Some(parse_level_option(inner)?);
            } else if matches!(low.as_str(), "coeflegend" | "vsquish" | "nolstretch")
            {
                // accepted reporting options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if varlist_str.trim().is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            if active_cmd != "xtvar" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if est_opt_seen {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let res = self
                .last_xtvar
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let eff_level = level_opt.unwrap_or(self.level);
            let mut col_eqs = Vec::with_capacity(res.k);
            let mut col_names = Vec::with_capacity(res.k);
            for (eq_name, _) in &res.spec.depvars {
                for rname in &res.eq_reg_names {
                    col_eqs.push(eq_name.clone());
                    col_names.push(rname.clone());
                }
            }
            let r_table = build_r_table(&res.theta, &res.vcov, &col_names, &col_eqs, eff_level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level));
            self.r_matrices.insert("table".to_string(), r_table);
            if !quiet {
                Self::print_xtvar_results(&res, eff_level);
            }
            return Ok(());
        }

        let ivar = self.resolve_xt_panel_var(None)?;
        let tvar = self
            .resolve_xt_time_var(None)
            .ok_or_else(|| rc_err(459, "time variable not set; use xtset varname timevar"))?;
        let delta = self.resolve_xt_delta();

        if onestep && matches!(vce_opt.as_deref(), Some("wcrobust" | "wcrob" | "wc")) {
            return Err(rc_err(198, "onestep may not be combined with vce(wcrobust)"));
        }
        if lags == 0 {
            return Err(rc_err(198, "lags() must be positive"));
        }
        if minldep == 0 {
            return Err(rc_err(198, "minldep() must be positive"));
        }
        if let Some(ml) = maxldep {
            if ml == 0 || ml < minldep {
                return Err(rc_err(198, "invalid maxldep()"));
            }
        }
        let vce_wcrobust = match vce_opt.as_deref() {
            None => !onestep,
            Some("wcrobust" | "wcrob" | "wc") => true,
            Some("robust" | "rob" | "r") => false,
            Some(other) => return Err(rc_err(198, format!("vce({other}) not allowed"))),
        };

        let (spec, res) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let panel_col = ds.column_index(&ivar)?;
            let time_col = ds.column_index(&tvar)?;
            let if_mask = self.selected_mask(ds, &qualifiers)?;
            let dep_items = expand_dpd_varlist(ds, &varlist_str)?;
            if dep_items.is_empty() {
                return Err(rc_err(102, "varlist required"));
            }
            let mut depvars: Vec<(String, usize)> = Vec::with_capacity(dep_items.len());
            for (v, c, lag, diff) in dep_items {
                if lag > 0 || diff > 0 {
                    return Err(rc_err(198, "time-series operators not allowed in xtvar varlist"));
                }
                depvars.push((v, c));
            }
            let mut exog = Vec::new();
            for r in &exog_raws {
                for (v, c, lag, diff) in expand_dpd_varlist(ds, r)? {
                    if lag > 0 || diff > 0 {
                        return Err(rc_err(198, "time-series operators not allowed in exogenous()"));
                    }
                    exog.push((v, c));
                }
            }
            let mut endog = Vec::new();
            for r in &endog_raws {
                for (v, c, lag, diff) in expand_dpd_varlist(ds, r)? {
                    if lag > 0 || diff > 0 {
                        return Err(rc_err(198, "time-series operators not allowed in endogenous()"));
                    }
                    endog.push((v, c));
                }
            }
            let mut predet = Vec::new();
            for r in &predet_raws {
                for (v, c, lag, diff) in expand_dpd_varlist(ds, r)? {
                    if lag > 0 || diff > 0 {
                        return Err(rc_err(198, "time-series operators not allowed in predetermined()"));
                    }
                    predet.push((v, c));
                }
            }
            let spec = XtvarSpec {
                depvars,
                exog,
                endog,
                predet,
                panel_var: ivar.clone(),
                panel_col,
                time_var: tvar.clone(),
                time_col,
                delta,
                lags,
                minldep,
                maxldep,
                collapse,
                transform_fod,
                onestep,
                vce_wcrobust,
                winitial_xt,
                if_mask,
                min_eval_time: None,
            };
            let res = fit_xtvar(ds, &spec)?;
            (spec, res)
        };

        let vcetype_hdr = if vce_wcrobust { "WC robust" } else { "Robust" };
        let vce_name = if vce_wcrobust { "wcrobust" } else { "robust" };
        let dep_names: Vec<String> = spec.depvars.iter().map(|(v, _)| v.clone()).collect();
        let endog_names: Vec<String> = spec.endog.iter().map(|(v, _)| v.clone()).collect();
        let exog_names: Vec<String> = spec.exog.iter().map(|(v, _)| v.clone()).collect();
        let predet_names: Vec<String> = spec.predet.iter().map(|(v, _)| v.clone()).collect();

        let eff_level = level_opt.unwrap_or(self.level);
        if !quiet {
            Self::print_xtvar_results(&res, eff_level);
        }

        // Build `e()` results, `e(b)`, `e(V)`, `r(table)`, `last_regression`, `last_xtvar`.
        let k_p = res.k;
        let mut col_eqs = Vec::with_capacity(k_p);
        let mut col_names = Vec::with_capacity(k_p);
        let mut full_param_names = Vec::with_capacity(k_p);
        let mut terms = Vec::with_capacity(k_p);
        for eq_name in &dep_names {
            for rname in &res.eq_reg_names {
                col_eqs.push(eq_name.clone());
                col_names.push(rname.clone());
                full_param_names.push(format!("{eq_name}:{rname}"));
                let base_nm = rname.split_once('.').map_or(rname.as_str(), |(_, b)| b);
                let bcol = self
                    .dataset
                    .as_ref()
                    .and_then(|ds| ds.variable_index(base_nm))
                    .unwrap_or(spec.depvars[0].1);
                terms.push(DesignTerm::Continuous(bcol));
            }
        }
        let ses: Vec<f64> = (0..k_p).map(|i| res.vcov[i][i].max(0.0).sqrt()).collect();

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("xtvar".to_string()));
        e_map.insert("cmdline".to_string(), Cell::String(format!("xtvar {rest}")));
        e_map.insert("depvar".to_string(), Cell::String(dep_names.join(" ")));
        e_map.insert("eqnames".to_string(), Cell::String(dep_names.join(" ")));
        e_map.insert("ivar".to_string(), Cell::String(spec.panel_var.clone()));
        e_map.insert("tvar".to_string(), Cell::String(spec.time_var.clone()));
        e_map.insert("vce".to_string(), Cell::String(vce_name.to_string()));
        e_map.insert("vcetype".to_string(), Cell::String(vcetype_hdr.to_string()));
        e_map.insert(
            "winit_type".to_string(),
            Cell::String(if spec.winitial_xt { "xt" } else { "identity" }.to_string()),
        );
        e_map.insert(
            "transform".to_string(),
            Cell::String(if spec.transform_fod { "fod" } else { "fd" }.to_string()),
        );
        if spec.collapse {
            e_map.insert("collapse".to_string(), Cell::String("collapse".to_string()));
        }
        if spec.onestep {
            e_map.insert("onestep".to_string(), Cell::String("onestep".to_string()));
        }
        if !endog_names.is_empty() {
            e_map.insert("endogenous".to_string(), Cell::String(endog_names.join(" ")));
        }
        if !exog_names.is_empty() {
            e_map.insert("exogenous".to_string(), Cell::String(exog_names.join(" ")));
        }
        if !predet_names.is_empty() {
            e_map.insert("predetermined".to_string(), Cell::String(predet_names.join(" ")));
        }
        e_map.insert("properties".to_string(), Cell::String("b V".to_string()));
        e_map.insert("predict".to_string(), Cell::String("xtvar_p".to_string()));
        e_map.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        e_map.insert("n_zc".to_string(), Cell::Number(res.n_zc as f64));
        e_map.insert("J".to_string(), Cell::Number(res.j_stat));
        e_map.insert("p_J".to_string(), Cell::Number(res.p_j));
        e_map.insert("df_J".to_string(), Cell::Number(res.df_j as f64));
        e_map.insert("rank_weight".to_string(), Cell::Number(res.rank_weight as f64));
        e_map.insert("k".to_string(), Cell::Number(res.k as f64));
        e_map.insert("k_eq".to_string(), Cell::Number(res.k_eq as f64));
        e_map.insert("N_clust".to_string(), Cell::Number(res.n_clust as f64));
        e_map.insert("N_g".to_string(), Cell::Number(res.n_g as f64));
        e_map.insert("g_min".to_string(), Cell::Number(res.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(res.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(res.g_max as f64));
        e_map.insert("tmin".to_string(), Cell::Number(res.tmin));
        e_map.insert("tmax".to_string(), Cell::Number(res.tmax));
        e_map.insert("maxldep_act".to_string(), Cell::Number(res.maxldep_act as f64));
        if let Some(ml) = spec.maxldep {
            e_map.insert("maxldep".to_string(), Cell::Number(ml as f64));
        }
        e_map.insert("minldep".to_string(), Cell::Number(spec.minldep as f64));
        e_map.insert("lags".to_string(), Cell::Number(spec.lags as f64));

        let b_mat = StataMatrix {
            rows: 1,
            cols: k_p,
            data: res.theta.clone(),
            row_names: vec!["y1".into()],
            col_names: col_names.clone(),
            row_eqs: vec![String::new()],
            col_eqs: col_eqs.clone(),
        };
        let mut v_data = Vec::with_capacity(k_p * k_p);
        for row in &res.vcov {
            v_data.extend_from_slice(row);
        }
        let v_mat = StataMatrix {
            rows: k_p,
            cols: k_p,
            data: v_data,
            row_names: col_names.clone(),
            col_names: col_names.clone(),
            row_eqs: col_eqs.clone(),
            col_eqs: col_eqs.clone(),
        };
        let r_table = build_r_table(&res.theta, &res.vcov, &col_names, &col_eqs, eff_level);

        let fitted = FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: spec.depvars[0].1,
            depvar_name: dep_names[0].clone(),
            term_names: full_param_names.clone(),
            terms,
            coefs: res.theta.clone(),
            ses: ses.clone(),
            vcov: res.vcov.clone(),
            noconstant: true,
            sample_mask: res.sample_mask.clone(),
            n_obs: res.n_obs,
            df_m: res.k,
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
            rank: res.k,
            vce: VceMode::Robust,
            n_clust: Some(res.n_clust),
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: e_map.clone(),
        };

        self.e_results = e_map;
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        {
            let kk = res.sigma_u.len();
            let mut sd = Vec::with_capacity(kk * kk);
            for row in &res.sigma_u {
                sd.extend_from_slice(row);
            }
            self.e_matrices.insert(
                "Sigma".to_string(),
                StataMatrix {
                    rows: kk,
                    cols: kk,
                    data: sd,
                    row_names: dep_names.clone(),
                    col_names: dep_names.clone(),
                    row_eqs: vec![String::new(); kk],
                    col_eqs: vec![String::new(); kk],
                },
            );
        }
        self.e_sample = Some(res.sample_mask.clone());
        let mut bc = HashMap::with_capacity(k_p);
        let mut sc = HashMap::with_capacity(k_p);
        for i in 0..k_p {
            bc.insert(full_param_names[i].clone(), res.theta[i]);
            sc.insert(full_param_names[i].clone(), ses[i]);
        }
        self.b_coefs = Some(bc);
        self.se_coefs = Some(sc);
        self.r_results.clear();
        self.r_results
            .insert("level".to_string(), Cell::Number(eff_level));
        self.r_matrices.clear();
        self.r_matrices.insert("table".to_string(), r_table);
        self.clear_xt_est_state();
        self.last_regression = Some(fitted);
        self.last_xtvar = Some(res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // xtvarsoc
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtvarsoc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let namelist = split_names(main.trim());
        let mut minlag: usize = 1;
        let mut maxlag: Option<usize> = None;
        for opt in split_top_options(options) {
            if let Some(inner) = parse_nested_paren(&opt, &["minlag", "minl"]) {
                minlag = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid minlag({inner})")))?;
            } else if let Some(inner) = parse_nested_paren(&opt, &["maxlag", "maxl"]) {
                maxlag = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid maxlag({inner})")))?,
                );
            } else if parse_nested_paren(&opt, &["estimates", "est", "separator", "sep"]).is_some() {
                // accepted options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        struct SocRow {
            idx_label: String,
            name: String,
            title: String,
            n: f64,
            mc: f64,
            j: f64,
            df_j: f64,
            p_j: f64,
            aic: f64,
            bic: f64,
            hqic: f64,
            ok: bool,
        }
        let mut rows: Vec<SocRow> = Vec::new();
        let mut note_reduced = false;
        let mut inst_line = String::new();

        if !namelist.is_empty() {
            // Stored-estimates instrument selection syntax.
            for (i, nm) in namelist.iter().enumerate() {
                let snap = self
                    .stored_eclass
                    .get(nm)
                    .ok_or_else(|| rc_err(111, format!("estimation result {nm} not found")))?;
                let get_num = |k: &str| snap.e_results.get(k).and_then(Cell::as_number).unwrap_or(f64::NAN);
                let n = get_num("N");
                let n_zc = get_num("n_zc");
                let k_eq = get_num("k_eq");
                let mc = n_zc * k_eq;
                let j = get_num("J");
                let df_j = get_num("df_J");
                let p_j = get_num("p_J");
                let title = snap
                    .e_results
                    .get("title")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.clone()),
                        _ => None,
                    })
                    .unwrap_or_default();
                let ok = df_j > 0.0 && j.is_finite() && n > 2.0;
                let aic = if ok { j - 2.0 * df_j } else { f64::NAN };
                let bic = if ok { j - df_j * n.ln() } else { f64::NAN };
                let hqic = if ok { j - 2.0 * df_j * n.ln().ln() } else { f64::NAN };
                rows.push(SocRow {
                    idx_label: (i + 1).to_string(),
                    name: nm.clone(),
                    title,
                    n,
                    mc,
                    j,
                    df_j,
                    p_j,
                    aic,
                    bic,
                    hqic,
                    ok,
                });
            }
        } else {
            // Lag-order selection syntax using active xtvar.
            let base = self
                .last_xtvar
                .clone()
                .ok_or_else(|| rc_err(301, "last xtvar estimates not found"))?;
            let p_max = maxlag.unwrap_or(base.spec.lags);
            if p_max > base.spec.lags {
                note_reduced = true;
            }
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            // Exact common sample across lags (including unbalanced panels with staggered starts):
            // fit `p_max` first and intersect `if_mask` with its `sample_mask`.
            let mut sp_max = base.spec.clone();
            sp_max.lags = p_max;
            sp_max.min_eval_time = None;
            let r_max = fit_xtvar(ds, &sp_max)?;
            let common_mask: Vec<bool> = base
                .spec
                .if_mask
                .iter()
                .zip(r_max.sample_mask.iter())
                .map(|(&a, &b)| a && b)
                .collect();
            for p in minlag..=p_max {
                let r = if p == p_max {
                    r_max.clone()
                } else {
                    let mut sp = base.spec.clone();
                    sp.lags = p;
                    sp.if_mask = common_mask.clone();
                    sp.min_eval_time = None;
                    fit_xtvar(ds, &sp)?
                };
                let n = r.n_obs as f64;
                let df_j = r.df_j as f64;
                let ok = r.df_j > 0 && r.j_stat.is_finite() && n > 2.0;
                let aic = if ok { r.j_stat - 2.0 * df_j } else { f64::NAN };
                let bic = if ok { r.j_stat - df_j * n.ln() } else { f64::NAN };
                let hqic = if ok {
                    r.j_stat - 2.0 * df_j * n.ln().ln()
                } else {
                    f64::NAN
                };
                if inst_line.is_empty() {
                    let hi_s = r
                        .inst_lag_hi
                        .map_or_else(|| ".".to_string(), |h| h.to_string());
                    let mut vnames: Vec<String> = r.spec.depvars.iter().map(|(v, _)| v.clone()).collect();
                    vnames.extend(r.spec.endog.iter().map(|(v, _)| v.clone()));
                    inst_line = format!(
                        "GMM-type instruments: L({}/{}).({})",
                        r.inst_lag_lo,
                        hi_s,
                        vnames.join(" ")
                    );
                }
                rows.push(SocRow {
                    idx_label: p.to_string(),
                    name: String::new(),
                    title: String::new(),
                    n,
                    mc: r.n_mc as f64,
                    j: r.j_stat,
                    df_j,
                    p_j: r.p_j,
                    aic,
                    bic,
                    hqic,
                    ok,
                });
            }
        }

        let min_aic = rows.iter().filter(|r| r.ok).map(|r| r.aic).fold(f64::INFINITY, f64::min);
        let min_bic = rows.iter().filter(|r| r.ok).map(|r| r.bic).fold(f64::INFINITY, f64::min);
        let min_hqic = rows.iter().filter(|r| r.ok).map(|r| r.hqic).fold(f64::INFINITY, f64::min);

        if !quiet {
            println!("Model- and moment-selection criteria");
            println!();
            let col0 = if namelist.is_empty() { "Lag" } else { "Est. #" };
            println!(
                "{col0:>6} | {:>6} {:>5} {:>10} {:>5} {:>7} {:>11} {:>11} {:>11}",
                "N", "MC", "Hansen J", "df", "p", "MMSC-AIC", "MMSC-BIC", "MMSC-HQIC"
            );
            println!("{}", "-".repeat(86));
            let fmt_m = |v: f64, mmin: f64| -> String {
                if !v.is_finite() {
                    return format!("{:>11}", ".");
                }
                let star = if (v - mmin).abs() <= 1e-9 { "*" } else { "" };
                let av = v.abs();
                let s = if av >= 100.0 {
                    format!("{v:.2}{star}")
                } else {
                    format!("{v:.3}{star}")
                };
                format!("{s:>11}")
            };
            for r in &rows {
                println!(
                    "{:>6} | {:>6.0} {:>5.0} {:>10.2} {:>5.0} {:>7.3} {} {} {}",
                    r.idx_label,
                    r.n,
                    r.mc,
                    r.j,
                    r.df_j,
                    r.p_j,
                    fmt_m(r.aic, min_aic),
                    fmt_m(r.bic, min_bic),
                    fmt_m(r.hqic, min_hqic),
                );
            }
            println!("{}", "-".repeat(86));
            println!("* indicates minimum value within column.");
            if note_reduced {
                println!("Note: Maximum lag order specified exceeds lags used at estimation; using");
                println!("      reduced sample.");
            }
            if !inst_line.is_empty() {
                println!("{inst_line}");
            }
            if !namelist.is_empty() {
                println!();
                println!("{:>6} | {:<12} Title", "Est. #", "Name");
                println!("{}", "-".repeat(48));
                for r in &rows {
                    println!("{:>6} | {:<12} {}", r.idx_label, r.name, r.title);
                }
            }
        }

        let nr = rows.len();
        let mut data = Vec::with_capacity(nr * 8);
        let mut rnames = Vec::with_capacity(nr);
        for r in &rows {
            data.extend_from_slice(&[r.n, r.mc, r.j, r.df_j, r.p_j, r.aic, r.bic, r.hqic]);
            rnames.push(r.idx_label.clone());
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert(
            "results".to_string(),
            StataMatrix {
                rows: nr,
                cols: 8,
                data,
                row_names: rnames,
                col_names: vec![
                    "N".into(),
                    "MC".into(),
                    "J".into(),
                    "df".into(),
                    "p".into(),
                    "MMSC-AIC".into(),
                    "MMSC-BIC".into(),
                    "MMSC-HQIC".into(),
                ],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); 8],
            },
        );
        Ok(())
    }

    // -----------------------------------------------------------------------
    // varwle, vargranger, varstable
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_varwle(&mut self, _rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_xtvar
            .as_ref()
            .ok_or_else(|| rc_err(301, "last xtvar estimates not found"))?;
        let k = res.k_eq;
        let lags = res.spec.lags;
        let p_eq = res.p_eq;
        let n_cols = k + 1;
        let mut chi2_data = vec![0.0_f64; lags * n_cols];
        let mut df_data = vec![0.0_f64; lags * n_cols];
        let mut p_data = vec![0.0_f64; lags * n_cols];

        if !quiet {
            println!("VAR Wald lag-exclusion statistics");
        }
        for eq in 0..k {
            let eq_name = &res.spec.depvars[eq].0;
            if !quiet {
                println!("Equation: {eq_name}");
                println!("{:>5} | {:>10} {:>4} {:>10}", "lag", "chi2", "df", "Prob > chi2");
                println!("{}", "-".repeat(36));
            }
            for l in 0..lags {
                let idxs: Vec<usize> = (0..k).map(|src| eq * p_eq + src * lags + l).collect();
                let (chi2, df, p) = wald_zero_subset(&res.theta, &res.vcov, &idxs);
                chi2_data[l * n_cols + eq] = chi2;
                df_data[l * n_cols + eq] = df as f64;
                p_data[l * n_cols + eq] = p;
                if !quiet {
                    println!("{:>5} | {:>10.6} {:>4} {:>10.3}", l + 1, chi2, df, p);
                }
            }
            if !quiet {
                println!("{}", "-".repeat(36));
            }
        }
        if !quiet {
            println!("Equation: All");
            println!("{:>5} | {:>10} {:>4} {:>10}", "lag", "chi2", "df", "Prob > chi2");
            println!("{}", "-".repeat(36));
        }
        for l in 0..lags {
            let mut idxs = Vec::with_capacity(k * k);
            for eq in 0..k {
                for src in 0..k {
                    idxs.push(eq * p_eq + src * lags + l);
                }
            }
            let (chi2, df, p) = wald_zero_subset(&res.theta, &res.vcov, &idxs);
            chi2_data[l * n_cols + k] = chi2;
            df_data[l * n_cols + k] = df as f64;
            p_data[l * n_cols + k] = p;
            if !quiet {
                println!("{:>5} | {:>10.5} {:>4} {:>10.3}", l + 1, chi2, df, p);
            }
        }
        if !quiet {
            println!("{}", "-".repeat(36));
        }

        let row_names: Vec<String> = (1..=lags).map(|l| format!("lag{l}")).collect();
        let mut col_names: Vec<String> = res.spec.depvars.iter().map(|(nm, _)| nm.clone()).collect();
        col_names.push("All".to_string());
        let make_mat = |data: Vec<f64>| StataMatrix {
            rows: lags,
            cols: n_cols,
            data,
            row_names: row_names.clone(),
            col_names: col_names.clone(),
            row_eqs: vec![String::new(); lags],
            col_eqs: vec![String::new(); n_cols],
        };
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("chi2".to_string(), make_mat(chi2_data));
        self.r_matrices.insert("df".to_string(), make_mat(df_data));
        self.r_matrices.insert("p".to_string(), make_mat(p_data));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_vargranger(&mut self, _rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_xtvar
            .as_ref()
            .ok_or_else(|| rc_err(301, "last xtvar estimates not found"))?;
        let k = res.k_eq;
        let lags = res.spec.lags;
        let p_eq = res.p_eq;
        let mut mat_data = Vec::new();
        let mut rnames = Vec::new();
        if !quiet {
            println!("Granger causality Wald tests");
            println!(
                "{:>14} | {:>14} {:>10} {:>4} {:>10}",
                "Equation", "Excluded", "chi2", "df", "Prob > chi2"
            );
            println!("{}", "-".repeat(60));
        }
        for eq in 0..k {
            let eq_name = &res.spec.depvars[eq].0;
            let mut all_other = Vec::new();
            for src in 0..k {
                if src == eq {
                    continue;
                }
                let src_name = &res.spec.depvars[src].0;
                let idxs: Vec<usize> = (0..lags).map(|l| eq * p_eq + src * lags + l).collect();
                all_other.extend_from_slice(&idxs);
                let (chi2, df, p) = wald_zero_subset(&res.theta, &res.vcov, &idxs);
                mat_data.extend_from_slice(&[chi2, df as f64, p]);
                rnames.push(format!("{eq_name}_{src_name}"));
                if !quiet {
                    println!(
                        "{eq_name:>14} | {src_name:>14} {:>10.4} {:>4} {:>10.3}",
                        chi2, df, p
                    );
                }
            }
            let (chi2_a, df_a, p_a) = wald_zero_subset(&res.theta, &res.vcov, &all_other);
            mat_data.extend_from_slice(&[chi2_a, df_a as f64, p_a]);
            rnames.push(format!("{eq_name}_ALL"));
            if !quiet {
                println!(
                    "{eq_name:>14} | {:>14} {:>10.3} {:>4} {:>10.3}",
                    "ALL", chi2_a, df_a, p_a
                );
                println!("{}", "-".repeat(60));
            }
        }
        let nr = rnames.len();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert(
            "gstats".to_string(),
            StataMatrix {
                rows: nr,
                cols: 3,
                data: mat_data,
                row_names: rnames,
                col_names: vec!["chi2".into(), "df".into(), "p_chi2".into()],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); 3],
            },
        );
        Ok(())
    }

    pub(in crate::interpreter) fn exec_varstable(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_xtvar
            .as_ref()
            .ok_or_else(|| rc_err(301, "last xtvar estimates not found"))?;
        let (_, opts) = split_comma(rest.trim());
        let want_graph = opts.to_ascii_lowercase().contains("graph");
        let eigs = companion_eigenvalues(&res.a_mats);
        let stable = eigs.iter().all(|&(_, _, md)| md < 1.0);
        if !quiet {
            println!("Eigenvalue stability condition");
            println!("{:>28} {:>12}", "Eigenvalue", "Modulus");
            println!("{}", "-".repeat(42));
            for &(re, im, md) in &eigs {
                let ev_s = if im.abs() < 1e-10 {
                    format!("{re:.6}")
                } else {
                    format!("{re:.6} {:+.6}i", im)
                };
                println!("{ev_s:>28} {:>12.6}", md);
            }
            println!("{}", "-".repeat(42));
            if stable {
                println!("All the eigenvalues lie inside the unit circle.");
                println!("VAR satisfies stability condition.");
            } else {
                println!("At least one eigenvalue lies outside the unit circle.");
                println!("VAR does not satisfy stability condition.");
            }
        }
        let n = eigs.len();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert(
            "Re".to_string(),
            StataMatrix {
                rows: 1,
                cols: n,
                data: eigs.iter().map(|e| e.0).collect(),
                row_names: vec!["r1".into()],
                col_names: (1..=n).map(|i| format!("c{i}")).collect(),
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); n],
            },
        );
        self.r_matrices.insert(
            "Im".to_string(),
            StataMatrix {
                rows: 1,
                cols: n,
                data: eigs.iter().map(|e| e.1).collect(),
                row_names: vec!["r1".into()],
                col_names: (1..=n).map(|i| format!("c{i}")).collect(),
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); n],
            },
        );
        self.r_matrices.insert(
            "Modulus".to_string(),
            StataMatrix {
                rows: 1,
                cols: n,
                data: eigs.iter().map(|e| e.2).collect(),
                row_names: vec!["r1".into()],
                col_names: (1..=n).map(|i| format!("c{i}")).collect(),
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); n],
            },
        );
        if want_graph {
            let mut svg = String::from(
                "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"600\" height=\"600\" viewBox=\"0 0 600 600\">",
            );
            svg.push_str("<rect width=\"600\" height=\"600\" fill=\"#eaf2f3\"/>");
            svg.push_str("<rect x=\"60\" y=\"60\" width=\"480\" height=\"480\" fill=\"#ffffff\" stroke=\"#d0d0d0\"/>");
            svg.push_str("<text x=\"300\" y=\"36\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"18\">Roots of the companion matrix</text>");
            svg.push_str("<circle cx=\"300\" cy=\"300\" r=\"200\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1.5\"/>");
            svg.push_str("<line x1=\"60\" y1=\"300\" x2=\"540\" y2=\"300\" stroke=\"#c0c0c0\" stroke-dasharray=\"4,4\"/>");
            svg.push_str("<line x1=\"300\" y1=\"60\" x2=\"300\" y2=\"540\" stroke=\"#c0c0c0\" stroke-dasharray=\"4,4\"/>");
            for &(re, im, _) in &eigs {
                let cx = 300.0 + re * 200.0;
                let cy = 300.0 - im * 200.0;
                svg.push_str(&format!(
                    "<circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"5\" fill=\"#1a476f\"/>"
                ));
            }
            svg.push_str("</svg>");
            self.last_graph_svg = Some(svg);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // irf suite (create, set, graph, cgraph)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xt_irf_create(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (name_raw, opts_raw) = split_comma(rest.trim());
        let irf_name = strip_quotes(name_raw.trim()).to_string();
        let mut steps = 8usize;
        let mut set_file: Option<(String, bool)> = None;
        let mut order: Option<Vec<String>> = None;
        let mut est_name: Option<String> = None;
        let mut level = self.level;
        let mut replace_irf = false;
        for opt in split_top_options(opts_raw) {
            let low = opt.trim().to_ascii_lowercase();
            if let Some(inner) = parse_nested_paren(&opt, &["step", "steps"]) {
                steps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid step({inner})")))?;
            } else if let Some(inner) = parse_nested_paren(&opt, &["set"]) {
                let (fnm, sub) = split_comma(inner);
                let base = strip_quotes(fnm.trim());
                let fname = if base.ends_with(".irf") {
                    base.to_string()
                } else {
                    format!("{base}.irf")
                };
                set_file = Some((fname, sub.to_ascii_lowercase().contains("replace")));
            } else if let Some(inner) = parse_nested_paren(&opt, &["order"]) {
                order = Some(split_names(inner));
            } else if let Some(inner) = parse_nested_paren(&opt, &["estimates", "est"]) {
                let nm = strip_quotes(inner.trim());
                if !nm.is_empty() && nm != "." {
                    est_name = Some(nm.to_string());
                }
            } else if let Some(inner) = parse_nested_paren(&opt, &["level", "l"]) {
                level = parse_level_option(inner)?;
            } else if low == "replace" {
                replace_irf = true;
            } else if matches!(low.as_str(), "nose" | "nodots") {
                // accepted flags
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let res = if let Some(ref ename) = est_name {
            let snap = self
                .stored_eclass
                .get(ename)
                .ok_or_else(|| rc_err(111, format!("estimation result {ename} not found")))?;
            snap.xt_state
                .last_xtvar
                .clone()
                .ok_or_else(|| rc_err(301, format!("estimation result {ename} is not from xtvar")))?
        } else {
            self.last_xtvar
                .clone()
                .ok_or_else(|| rc_err(301, "last xtvar estimates not found"))?
        };
        if self.xt_irf_sets.contains_key(&irf_name) && !replace_irf {
            return Err(rc_err(110, format!("{irf_name} already exists")));
        }
        let iset = compute_xtvar_irf(&res, irf_name.clone(), steps, order.as_deref(), level);
        self.xt_irf_sets.insert(irf_name.clone(), iset.clone());
        let store_key = if let Some((ref fname, _)) = set_file {
            self.active_irf_key = Some(fname.clone());
            fname.clone()
        } else {
            self.active_irf_key.clone().unwrap_or_else(|| {
                let k = "__xtvar__.irf".to_string();
                self.active_irf_key = Some(k.clone());
                k
            })
        };
        let z_crit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (level / 100.0)).max(1e-9);
        #[allow(clippy::type_complexity)]
        let to_freq = |arr: &[Vec<Vec<(f64, f64, f64)>>]| -> irf_cmds::IrfGrid {
            arr.iter()
                .map(|imp_v| {
                    imp_v
                        .iter()
                        .map(|resp_v| {
                            resp_v
                                .iter()
                                .map(|&(est, lo, hi)| (est, ((hi - lo) / (2.0 * z_crit)).max(0.0)))
                                .collect()
                        })
                        .collect()
                })
                .collect()
        };
        let freq_iset = irf_cmds::FreqIrfSet {
            name: irf_name.clone(),
            impulses: iset.depvars.clone(),
            responses: iset.depvars.clone(),
            steps: iset.steps,
            clevel: level,
            irf: to_freq(&iset.irf),
            oirf: Some(to_freq(&iset.oirf)),
            cirf: Some(to_freq(&iset.cirf)),
            coirf: Some(to_freq(&iset.coirf)),
        };
        self.irf_store
            .entry(store_key)
            .or_default()
            .insert(irf_name, freq_iset);
        if let Some((fname, replace)) = set_file {
            let path = self.cwd.join(&fname);
            let existed = path.exists() && !replace;
            let _ = fs::write(&path, b"xtirf\n");
            self.active_irf_file = Some(path);
            if !quiet {
                if !existed {
                    println!("(file {fname} created)");
                    println!("(file {fname} now active)");
                }
                println!("(file {fname} updated)");
            }
        }
        Ok(())
    }

    fn irf_series<'a>(
        iset: &'a XtIrfSet,
        stat: &str,
        imp: usize,
        resp: usize,
    ) -> Result<&'a [(f64, f64, f64)], String> {
        Ok(match stat.to_ascii_lowercase().as_str() {
            "irf" => &iset.irf[imp][resp],
            "oirf" => &iset.oirf[imp][resp],
            "cirf" => &iset.cirf[imp][resp],
            "coirf" => &iset.coirf[imp][resp],
            _ => return Err(rc_err(198, format!("statistic {stat} not allowed"))),
        })
    }

    #[allow(clippy::type_complexity)]
    fn render_irf_svg(title: &str, panels: &[(String, Vec<(f64, f64, f64)>)]) -> String {
        let n = panels.len().max(1);
        let ncols = (n as f64).sqrt().ceil() as usize;
        let nrows = n.div_ceil(ncols);
        let pw = 260.0;
        let ph = 180.0;
        let pad_x = 40.0;
        let pad_y = 50.0;
        let w = pad_x * 2.0 + (ncols as f64) * pw;
        let h = pad_y + 30.0 + (nrows as f64) * ph;
        let mut svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w:.0}\" height=\"{h:.0}\" viewBox=\"0 0 {w:.0} {h:.0}\">"
        );
        svg.push_str(&format!(
            "<rect width=\"{w:.0}\" height=\"{h:.0}\" fill=\"#eaf2f3\"/>"
        ));
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"28\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"16\">{}</text>",
            w * 0.5,
            xml_escape(title)
        ));
        for (idx, (label, data)) in panels.iter().enumerate() {
            let r = idx / ncols;
            let c = idx % ncols;
            let x0 = pad_x + (c as f64) * pw + 18.0;
            let y0 = pad_y + (r as f64) * ph + 24.0;
            let iw = pw - 36.0;
            let ih = ph - 48.0;
            svg.push_str(&format!(
                "<rect x=\"{x0:.1}\" y=\"{y0:.1}\" width=\"{iw:.1}\" height=\"{ih:.1}\" fill=\"#ffffff\" stroke=\"#cccccc\"/>"
            ));
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\">{}</text>",
                x0 + iw * 0.5,
                y0 - 6.0,
                xml_escape(label)
            ));
            let mut ymin = 0.0_f64;
            let mut ymax = 0.0_f64;
            for &(est, lo, hi) in data {
                ymin = ymin.min(est).min(lo);
                ymax = ymax.max(est).max(hi);
            }
            if (ymax - ymin).abs() < 1e-12 {
                ymin -= 1.0;
                ymax += 1.0;
            }
            let steps = data.len().saturating_sub(1).max(1) as f64;
            let map_x = |s: usize| x0 + (s as f64) / steps * iw;
            let map_y = |v: f64| y0 + ih - (v - ymin) / (ymax - ymin) * ih;
            let zy = map_y(0.0);
            svg.push_str(&format!(
                "<line x1=\"{x0:.1}\" y1=\"{zy:.1}\" x2=\"{:.1}\" y2=\"{zy:.1}\" stroke=\"#b0b0b0\" stroke-dasharray=\"3,3\"/>",
                x0 + iw
            ));
            let mut band_pts = Vec::with_capacity(data.len() * 2);
            for (s, &(_, _, hi)) in data.iter().enumerate() {
                band_pts.push(format!("{:.1},{:.1}", map_x(s), map_y(hi)));
            }
            for (s, &(_, lo, _)) in data.iter().enumerate().rev() {
                band_pts.push(format!("{:.1},{:.1}", map_x(s), map_y(lo)));
            }
            svg.push_str(&format!(
                "<polygon points=\"{}\" fill=\"#c8d7e3\" opacity=\"0.6\"/>",
                band_pts.join(" ")
            ));
            let line_pts: Vec<String> = data
                .iter()
                .enumerate()
                .map(|(s, &(est, _, _))| format!("{:.1},{:.1}", map_x(s), map_y(est)))
                .collect();
            svg.push_str(&format!(
                "<polyline points=\"{}\" fill=\"none\" stroke=\"#1a476f\" stroke-width=\"1.8\"/>",
                line_pts.join(" ")
            ));
        }
        svg.push_str("</svg>");
        svg
    }

    pub(in crate::interpreter) fn exec_xt_irf_graph(&mut self, rest: &str) -> Result<(), String> {
        let (stat_raw, opts_raw) = split_comma(rest.trim());
        let stat = stat_raw.split_whitespace().next().unwrap_or("irf");
        let mut irf_names_opt: Option<Vec<String>> = None;
        let mut impulses_opt: Option<Vec<String>> = None;
        let mut responses_opt: Option<Vec<String>> = None;
        let mut level_opt: Option<f64> = None;
        for opt in split_top_options(opts_raw) {
            if let Some(inner) = parse_nested_paren(&opt, &["irf"]) {
                let mut seen = std::collections::HashSet::new();
                let names: Vec<String> = split_names(inner)
                    .into_iter()
                    .filter(|n| seen.insert(n.clone()))
                    .collect();
                if names.is_empty() {
                    return Err(rc_err(198, "option irf() incorrectly specified"));
                }
                irf_names_opt = Some(names);
            } else if let Some(inner) = parse_nested_paren(&opt, &["impulse", "imp"]) {
                let names = split_names(inner);
                if names.is_empty() {
                    return Err(rc_err(198, "option impulse() incorrectly specified"));
                }
                impulses_opt = Some(names);
            } else if let Some(inner) = parse_nested_paren(&opt, &["response", "res"]) {
                let names = split_names(inner);
                if names.is_empty() {
                    return Err(rc_err(198, "option response() incorrectly specified"));
                }
                responses_opt = Some(names);
            } else if let Some(inner) = parse_nested_paren(&opt, &["level", "l", "lev"]) {
                level_opt = Some(parse_level_option(inner)?);
            }
        }
        let irf_names: Vec<String> = match irf_names_opt {
            Some(names) => {
                for nm in &names {
                    if !self.xt_irf_sets.contains_key(nm) {
                        return Err(rc_err(111, format!("irf result {nm} not found")));
                    }
                }
                names
            }
            None => {
                let mut keys: Vec<String> = self.xt_irf_sets.keys().cloned().collect();
                keys.sort();
                if keys.is_empty() {
                    return Err(rc_err(301, "no irf results found"));
                }
                keys
            }
        };
        let mut union_vars: Vec<String> = Vec::new();
        for nm in &irf_names {
            for v in &self.xt_irf_sets[nm].depvars {
                if !union_vars.iter().any(|u| u.eq_ignore_ascii_case(v)) {
                    union_vars.push(v.clone());
                }
            }
        }
        let impulses: Vec<String> = match impulses_opt {
            Some(list) => {
                for v in &list {
                    if !union_vars.iter().any(|u| u.eq_ignore_ascii_case(v)) {
                        return Err(rc_err(111, format!("variable {v} not found in irf")));
                    }
                }
                list
            }
            None => union_vars.clone(),
        };
        let responses: Vec<String> = match responses_opt {
            Some(list) => {
                for v in &list {
                    if !union_vars.iter().any(|u| u.eq_ignore_ascii_case(v)) {
                        return Err(rc_err(111, format!("variable {v} not found in irf")));
                    }
                }
                list
            }
            None => union_vars.clone(),
        };
        let eff_level = level_opt.unwrap_or(self.level);
        let z_eff = z_crit_from_level(eff_level);
        let mut panels = Vec::new();
        for nm in &irf_names {
            let iset = &self.xt_irf_sets[nm];
            let z_orig = z_crit_from_level(iset.clevel).max(1e-9);
            let scale = if (eff_level - iset.clevel).abs() > 1e-9 {
                z_eff / z_orig
            } else {
                1.0
            };
            for imp_nm in &impulses {
                let Some(imp) = iset
                    .depvars
                    .iter()
                    .position(|d| d.eq_ignore_ascii_case(imp_nm))
                else {
                    continue;
                };
                for resp_nm in &responses {
                    let Some(resp) = iset
                        .depvars
                        .iter()
                        .position(|d| d.eq_ignore_ascii_case(resp_nm))
                    else {
                        continue;
                    };
                    let series: Vec<(f64, f64, f64)> = Self::irf_series(iset, stat, imp, resp)?
                        .iter()
                        .map(|&(est, lo, hi)| {
                            if (scale - 1.0).abs() > 1e-12 {
                                (est, est + (lo - est) * scale, est + (hi - est) * scale)
                            } else {
                                (est, lo, hi)
                            }
                        })
                        .collect();
                    panels.push((
                        format!("{}, {}, {}", iset.name, iset.depvars[imp], iset.depvars[resp]),
                        series,
                    ));
                }
            }
        }
        if panels.is_empty() {
            return Err(rc_err(111, "no matching impulse-response combinations found"));
        }
        let title = format!("IRF graph ({stat})");
        self.last_graph_svg = Some(Self::render_irf_svg(&title, &panels));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xt_irf_cgraph(&mut self, rest: &str) -> Result<(), String> {
        let (main, _) = split_comma(rest.trim());
        let groups = super::irf_cmds::extract_top_level_paren_groups(main)?;
        let mut panels = Vec::new();
        for inner in groups {
            let (spec_part, _gopts) = split_comma(inner);
            let toks: Vec<&str> = spec_part.split_whitespace().collect();
            if toks.len() < 4 {
                return Err(rc_err(198, "invalid irf cgraph specification"));
            }
            let nm = toks[0];
            let imp_nm = toks[1];
            let resp_nm = toks[2];
            let stat = toks[3];
            let iset = self
                .xt_irf_sets
                .get(nm)
                .ok_or_else(|| rc_err(111, format!("irf result {nm} not found")))?;
            let imp = iset
                .depvars
                .iter()
                .position(|v| v.eq_ignore_ascii_case(imp_nm))
                .ok_or_else(|| rc_err(111, format!("variable {imp_nm} not found in irf")))?;
            let resp = iset
                .depvars
                .iter()
                .position(|v| v.eq_ignore_ascii_case(resp_nm))
                .ok_or_else(|| rc_err(111, format!("variable {resp_nm} not found in irf")))?;
            let series = Self::irf_series(iset, stat, imp, resp)?.to_vec();
            panels.push((format!("{nm}, {imp_nm}, {resp_nm}, {stat}"), series));
        }
        if panels.is_empty() {
            return Err(rc_err(198, "invalid irf cgraph specification"));
        }
        self.last_graph_svg = Some(Self::render_irf_svg("IRF cgraph", &panels));
        Ok(())
    }

    // -----------------------------------------------------------------------
    // predict after xtabond / xtdpd / xtdpdsys / xtvar
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xt_dynamic_predict(&mut self, rest: &str) -> Result<bool, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        if !matches!(cmd.as_str(), "xtabond" | "xtdpd" | "xtdpdsys" | "xtvar") {
            return Ok(false);
        }
        let (main, options) = split_comma(rest.trim());
        let (var_s, qualifiers) = split_qualifiers(main)?;
        let (vtype, newvar) = super::parse_xt_single_predict_var(&var_s)?;

        if cmd == "xtvar" {
            let res = self
                .last_xtvar
                .clone()
                .ok_or_else(|| rc_err(301, "last xtvar estimates not found"))?;
            let mut stat = "xb".to_string();
            let mut eq_idx = 0usize;
            for opt in split_top_options(options) {
                let low = opt.to_ascii_lowercase();
                if matches!(low.as_str(), "xb" | "xbu" | "u" | "e") {
                    stat = low;
                } else if let Some(inner) = parse_nested_paren(&opt, &["equation", "eq"]) {
                    let t = inner.trim();
                    if let Some(num) = t.strip_prefix('#') {
                        let k = num
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid equation({t})")))?;
                        if k == 0 || k > res.spec.depvars.len() {
                            return Err(rc_err(303, format!("equation {t} not found")));
                        }
                        eq_idx = k - 1;
                    } else if let Some(pos) = res
                        .spec
                        .depvars
                        .iter()
                        .position(|(v, _)| v.eq_ignore_ascii_case(t))
                    {
                        eq_idx = pos;
                    } else {
                        return Err(rc_err(111, format!("equation {t} not found")));
                    }
                } else {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }
            let vals = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let n = ds.row_count();
                let if_mask = self.selected_mask(ds, &qualifiers)?;
                let mut reg_vecs: Vec<Vec<f64>> = Vec::with_capacity(res.p_eq);
                for (_, col) in &res.spec.depvars {
                    for l in 1..=res.spec.lags {
                        reg_vecs.push(eval_panel_lag_vec(
                            ds,
                            res.spec.panel_col,
                            res.spec.time_col,
                            res.spec.delta,
                            *col,
                            l,
                        ));
                    }
                }
                for (_, col) in res
                    .spec
                    .exog
                    .iter()
                    .chain(res.spec.endog.iter())
                    .chain(res.spec.predet.iter())
                {
                    reg_vecs.push(eval_panel_lag_vec(
                        ds,
                        res.spec.panel_col,
                        res.spec.time_col,
                        res.spec.delta,
                        *col,
                        0,
                    ));
                }
                let dep_col = res.spec.depvars[eq_idx].1;
                let mut out = vec![Cell::Missing; n];
                for r in 0..n {
                    if !if_mask[r] {
                        continue;
                    }
                    let mut ok = true;
                    let mut xb = 0.0;
                    for (pj, rv) in reg_vecs.iter().enumerate() {
                        if !rv[r].is_finite() {
                            ok = false;
                            break;
                        }
                        xb += res.theta[eq_idx * res.p_eq + pj] * rv[r];
                    }
                    if !ok {
                        continue;
                    }
                    let val = match stat.as_str() {
                        "xb" => Some(xb),
                        "u" => res.sample_mask[r]
                            .then(|| PanelKey::from_cell(&ds.rows[r][res.spec.panel_col]))
                            .flatten()
                            .and_then(|pk| res.u_panel.get(&pk).map(|uv| uv[eq_idx])),
                        "xbu" => res.sample_mask[r]
                            .then(|| PanelKey::from_cell(&ds.rows[r][res.spec.panel_col]))
                            .flatten()
                            .and_then(|pk| res.u_panel.get(&pk).map(|uv| xb + uv[eq_idx])),
                        "e" => {
                            let yv = ds.rows[r][dep_col].as_number();
                            let uv = res.sample_mask[r]
                                .then(|| PanelKey::from_cell(&ds.rows[r][res.spec.panel_col]))
                                .flatten()
                                .and_then(|pk| res.u_panel.get(&pk).map(|v| v[eq_idx]));
                            match (yv, uv) {
                                (Some(y), Some(u)) => Some(y - xb - u),
                                _ => None,
                            }
                        }
                        _ => None,
                    };
                    if let Some(v) = val {
                        out[r] = Cell::Number(v);
                    }
                }
                out
            };
            let ds = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
            ds.add_variable(newvar, vtype, vals)?;
            return Ok(true);
        }

        // Dynamic panel GMM (`xtabond`, `xtdpd`, `xtdpdsys`).
        let dpd = self
            .last_dpd
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let mut stat = "xb".to_string();
        let mut diff_opt = false;
        for opt in split_top_options(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "xb" | "e" | "stdp") {
                stat = low;
            } else if matches!(low.as_str(), "difference" | "differenc" | "differen" | "differe" | "differ" | "diffe" | "diff" | "dif") {
                diff_opt = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if stat == "stdp" && diff_opt {
            return Err(rc_err(198, "option difference not allowed with stdp"));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if ds.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        let vals = {
            let n = ds.row_count();
            let if_mask = self.selected_mask(ds, &qualifiers)?;
            let k = dpd.coef_names.len();
            // Build level and (optional) differenced design vectors for all `coef_names`.
            let mut x_vecs: Vec<Vec<f64>> = Vec::with_capacity(k);
            for nm in &dpd.coef_names {
                if nm == "_cons" {
                    x_vecs.push(vec![if diff_opt { 0.0 } else { 1.0 }; n]);
                } else {
                    let (col, lag, diff) = if let Some((pfx, base)) = nm.split_once('.') {
                        let (l, d) = parse_lag_diff_prefix(pfx).unwrap_or((0, 0));
                        (ds.column_index(base)?, l, d)
                    } else {
                        (ds.column_index(nm)?, 0, 0)
                    };
                    x_vecs.push(eval_panel_lag_diff_vec(
                        ds,
                        dpd.spec.panel_col,
                        dpd.spec.time_col,
                        dpd.spec.delta,
                        col,
                        lag,
                        diff + usize::from(diff_opt),
                    ));
                }
            }
            let y_vec = eval_panel_lag_diff_vec(
                ds,
                dpd.spec.panel_col,
                dpd.spec.time_col,
                dpd.spec.delta,
                dpd.spec.dep_col,
                0,
                usize::from(diff_opt),
            );

            let mut out = vec![Cell::Missing; n];
            for r in 0..n {
                if !if_mask[r] {
                    continue;
                }
                let mut ok = true;
                let mut xrow = vec![0.0; k];
                for j in 0..k {
                    if dpd.omitted[j] {
                        continue;
                    }
                    let v = x_vecs[j][r];
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    xrow[j] = v;
                }
                if !ok {
                    continue;
                }
                let xb: f64 = xrow
                    .iter()
                    .zip(dpd.coefs.iter())
                    .map(|(a, b)| a * b)
                    .sum();
                let v = match stat.as_str() {
                    "xb" => Some(xb),
                    "e" => y_vec[r].is_finite().then_some(y_vec[r] - xb),
                    "stdp" => {
                        let vx = mat_vec(&dpd.vcov, &xrow);
                        let var: f64 = xrow.iter().zip(vx.iter()).map(|(a, b)| a * b).sum();
                        Some(var.max(0.0).sqrt())
                    }
                    _ => None,
                };
                if let Some(val) = v {
                    out[r] = Cell::Number(val);
                }
            }
            out
        };
        let ds = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
        ds.add_variable(newvar, vtype, vals)?;
        Ok(true)
    }
}

/// Suppress unused import warnings for helpers reserved across Wave 4+.
#[allow(dead_code)]
fn _keep_dyn_imports() {
    let _ = (chi2_sf, pinv_sym_scaled);
}
