#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for Stata 19 `[XT]` nonlinear panel commands (Wave 5A):
//! - `xtgee` + `estat wcorrelation`
//! - `xtprobit` (RE / PA)
//! - `xtcloglog` (RE / PA)
//! - `xtlogit` (RE / PA / FE via `clogit`)
//! - `xtologit` / `xtoprobit` (RE ordered logit/probit)
//! - Postestimation `predict` and `margins` hooks for all of the above

use std::collections::BTreeMap;
use super::*;
use crate::output::{print, println};
use crate::dataset::{Cell, Dataset};
use crate::regression::{
    chi2_sf, expand_rhs_design, fit_clogit, normal_cdf, DesignTerm, FittedRegression, ModelKind,
    VceMode,
};
use crate::xt::gee_binary::{
    clogit_cond_scores, fit_xt_re_binary, fit_xt_re_ordered, fit_xtgee_engine, is_canonical_link,
    logistic, GeeCorr, GeeFamily, GeeInput, GeeLink, GeeScaleOpt, OrderedLink, ReBinaryInput,
    ReBinaryLink, ReOrderedInput,
};
use crate::xt::{gh_rule, IntMethod, PanelKey, QuadchkSpec};
use dta::stata::dta::variable_type::VariableType;

/// Stored metadata enabling replay, `estat wcorrelation`, `predict`, and `margins`.
#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(in crate::interpreter) struct XtNonlinearMeta {
    pub cmd: String,
    pub cmd2: Option<String>,
    pub model: String,
    pub depvar: String,
    pub ivar: String,
    pub tvar: Option<String>,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub noconstant: bool,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub offset_name: Option<String>,
    pub beta: Vec<f64>,
    pub vcov_beta: Vec<Vec<f64>>,
    pub full_param_names: Vec<String>,
    pub full_coefs: Vec<f64>,
    pub full_ses: Vec<f64>,
    pub full_vcov: Vec<Vec<f64>>,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    // GEE fields
    pub gee_family: Option<GeeFamily>,
    pub gee_link: Option<GeeLink>,
    pub gee_corr: Option<GeeCorr>,
    pub corr_mat: Vec<Vec<f64>>,
    pub alpha: f64,
    pub phi: f64,
    pub nmp: bool,
    pub vcetype: String,
    #[serde(default)]
    pub clustvar: Option<String>,
    pub df_pear: usize,
    pub pearson_chi2: f64,
    pub deviance: f64,
    pub dispers: f64,
    pub chi2_dis: f64,
    // RE binary fields
    pub bin_link: Option<ReBinaryLink>,
    pub intmethod: IntMethod,
    pub n_quad: usize,
    pub lnsig2u: f64,
    pub lnsig2u_se: f64,
    pub sigma_u: f64,
    pub sigma_u_se: f64,
    pub rho: f64,
    pub rho_se: f64,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    // RE ordered fields
    pub ord_link: Option<OrderedLink>,
    pub categories: Vec<f64>,
    pub cuts: Vec<f64>,
    pub sigma2_u: f64,
    pub sigma2_u_se: f64,
}

// ---------------------------------------------------------------------------
// Parsing helpers
// ---------------------------------------------------------------------------

fn parse_gee_family(raw: &str) -> Result<GeeFamily, String> {
    let s = raw.trim().to_ascii_lowercase();
    let (head, arg) = split_word(&s);
    match head {
        "gaussian" | "gau" | "gaus" | "normal" | "nor" => Ok(GeeFamily::Gaussian),
        "binomial" | "bin" | "bernoulli" => Ok(GeeFamily::Binomial),
        "poisson" | "poi" | "pois" => Ok(GeeFamily::Poisson),
        "gamma" | "gam" => Ok(GeeFamily::Gamma),
        "igaussian" | "igau" | "ig" => Ok(GeeFamily::IGaussian),
        "nbinomial" | "nb" | "nbin" => {
            let k = if arg.trim().is_empty() {
                1.0
            } else {
                arg.trim().parse::<f64>().unwrap_or(1.0)
            };
            Ok(GeeFamily::NBinomial(k))
        }
        other => Err(rc_err(198, format!("invalid family({other})"))),
    }
}

fn parse_gee_link(raw: &str) -> Result<GeeLink, String> {
    let s = raw.trim().to_ascii_lowercase();
    let (head, arg) = split_word(&s);
    match head {
        "identity" | "id" | "iden" => Ok(GeeLink::Identity),
        "logit" | "logi" => Ok(GeeLink::Logit),
        "probit" | "prob" => Ok(GeeLink::Probit),
        "cloglog" | "clog" => Ok(GeeLink::Cloglog),
        "log" => Ok(GeeLink::Log),
        "reciprocal" | "rec" | "recip" => Ok(GeeLink::Reciprocal),
        "power" | "pow" => {
            let p = arg.trim().parse::<f64>().unwrap_or(1.0);
            Ok(GeeLink::Power(p))
        }
        other => Err(rc_err(198, format!("invalid link({other})"))),
    }
}

fn parse_gee_corr(raw: &str) -> Result<GeeCorr, String> {
    let s = raw.trim().to_ascii_lowercase();
    let (head, arg) = split_word(&s);
    let lag = arg.trim().parse::<usize>().unwrap_or(1).max(1);
    match head {
        "independent" | "ind" | "indep" => Ok(GeeCorr::Independent),
        "exchangeable" | "exc" | "exch" => Ok(GeeCorr::Exchangeable),
        "unstructured" | "uns" | "unstruct" | "unstruc" => Ok(GeeCorr::Unstructured),
        "ar" | "ar1" => Ok(GeeCorr::Ar(lag)),
        "stationary" | "sta" | "stat" => Ok(GeeCorr::Stationary(lag)),
        "nonstationary" | "non" | "nonstat" => Ok(GeeCorr::Nonstationary(lag)),
        other => Err(rc_err(198, format!("invalid correlation({other})"))),
    }
}

fn parse_gee_scale(raw: &str) -> Result<GeeScaleOpt, String> {
    let s = raw.trim().to_ascii_lowercase();
    match s.as_str() {
        "x2" | "pearson" => Ok(GeeScaleOpt::X2),
        "dev" | "deviance" => Ok(GeeScaleOpt::Dev),
        "phi" | "" => Ok(GeeScaleOpt::Default),
        other => {
            let v = other
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid scale({raw})")))?;
            if v <= 0.0 || !v.is_finite() {
                return Err(rc_err(198, format!("invalid scale({raw})")));
            }
            Ok(GeeScaleOpt::Fixed(v))
        }
    }
}

/// Format a number cleanly like Stata `%9.0g` for GEE scale / correlation output.
fn fmt_stata_g9(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let av = v.abs();
    if !(1e-4..1e9).contains(&av) {
        let s = format!("{v:.3e}");
        if let Some((m, e)) = s.split_once('e') {
            let ev: i32 = e.parse().unwrap_or(0);
            format!("{m}e{}{:02}", if ev < 0 { '-' } else { '+' }, ev.abs())
        } else {
            s
        }
    } else if av < 1.0 {
        let s = format!("{v:.7}");
        let t = s.trim_end_matches('0').trim_end_matches('.');
        if let Some(r) = t.strip_prefix("-0.") {
            format!("-.{r}")
        } else if let Some(r) = t.strip_prefix("0.") {
            format!(".{r}")
        } else {
            t.to_string()
        }
    } else {
        let int_d = (av.log10().floor() as i32 + 1).max(1) as usize;
        let dec = 7usize.saturating_sub(int_d);
        let s = format!("{v:.dec$}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Format a value using a simple Stata `%W.Df` or `%W.Dg` format specification.
fn fmt_with_spec(v: f64, fmt: Option<&str>) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if let Some(f) = fmt {
        let fl = f.trim().trim_start_matches('%').to_ascii_lowercase();
        if let Some(core) = fl.strip_suffix('f') {
            if let Some((_, dec_s)) = core.split_once('.') {
                if let Ok(dec) = dec_s.parse::<usize>() {
                    return format!("{v:.dec$}");
                }
            }
        }
    }
    if (v - 1.0).abs() < 1e-12 {
        "1".to_string()
    } else {
        fmt_stata_g9(v)
    }
}

/// Format z-statistic / p-value / CI numbers consistently with Stata tables.
fn fmt_p3(p: f64) -> String {
    if !p.is_finite() {
        ".".to_string()
    } else {
        format!("{p:.3}")
    }
}

fn fmt_coef_val(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v == 0.0 {
        return "0".to_string();
    }
    let av = v.abs();
    if (1e-4..1.0).contains(&av) {
        let s = format!("{v:.7}");
        let t = s.trim_end_matches('0').trim_end_matches('.');
        if let Some(r) = t.strip_prefix("-0.") {
            format!("-.{r}")
        } else if let Some(r) = t.strip_prefix("0.") {
            format!(".{r}")
        } else {
            t.to_string()
        }
    } else if !(1e-4..1e7).contains(&av) {
        let s = format!("{v:.3e}");
        if let Some((m, e)) = s.split_once('e') {
            let ev: i32 = e.parse().unwrap_or(0);
            format!("{m}e{}{:02}", if ev < 0 { '-' } else { '+' }, ev.abs())
        } else {
            s
        }
    } else {
        let int_d = (av.log10().floor() as i32 + 1).max(1) as usize;
        let dec = 7usize.saturating_sub(int_d);
        let s = format!("{v:.dec$}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Build a `StataMatrix` for `e(b)` (1 x k) and `e(V)` (k x k) with optional equation prefixes.
fn build_b_v_mats(
    names: &[String],
    coefs: &[f64],
    vcov: &[Vec<f64>],
) -> (StataMatrix, StataMatrix) {
    let k = names.len();
    let mut col_eqs = Vec::with_capacity(k);
    let mut col_names = Vec::with_capacity(k);
    for nm in names {
        if let Some((eq, bare)) = nm.split_once(':') {
            col_eqs.push(eq.to_string());
            col_names.push(bare.to_string());
        } else {
            col_eqs.push(String::new());
            col_names.push(nm.clone());
        }
    }
    let mut b_mat = StataMatrix::new(1, k, coefs.to_vec());
    b_mat.row_names = vec!["y1".to_string()];
    b_mat.col_eqs = col_eqs.clone();
    b_mat.col_names = col_names.clone();

    let mut v_data = Vec::with_capacity(k * k);
    for r in 0..k {
        for c in 0..k {
            v_data.push(vcov.get(r).and_then(|row| row.get(c)).copied().unwrap_or(0.0));
        }
    }
    let mut v_mat = StataMatrix::new(k, k, v_data);
    v_mat.row_eqs = col_eqs.clone();
    v_mat.row_names = col_names.clone();
    v_mat.col_eqs = col_eqs;
    v_mat.col_names = col_names;
    (b_mat, v_mat)
}

fn build_r_table_raw(names: &[String], coefs: &[f64], ses: &[f64], level: f64, eform: bool) -> StataMatrix {
    let k = names.len();
    let z_crit = crate::xt::gee_binary::inv_normal_cdf(0.5 + level / 200.0);
    let mut data = vec![0.0; 9 * k];
    for j in 0..k {
        let b = coefs[j];
        let se = ses[j];
        let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        let lo = b - z_crit * se;
        let hi = b + z_crit * se;
        let (b_o, se_o, lo_o, hi_o) = if eform && !names[j].starts_with('/') {
            let eb = b.exp();
            (eb, eb * se, lo.exp(), hi.exp())
        } else {
            (b, se, lo, hi)
        };
        data[j] = b_o;
        data[k + j] = se_o;
        data[2 * k + j] = z;
        data[3 * k + j] = p;
        data[4 * k + j] = lo_o;
        data[5 * k + j] = hi_o;
        data[6 * k + j] = f64::NAN;
        data[7 * k + j] = z_crit;
        data[8 * k + j] = if eform && !names[j].starts_with('/') { 1.0 } else { 0.0 };
    }
    let mut m = StataMatrix::new(9, k, data);
    m.row_names = vec![
        "b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform",
    ]
    .into_iter()
    .map(String::from)
    .collect();
    m.col_names = names.to_vec();
    m
}

/// Print a Stata-style `[XT]` nonlinear coefficient table handling factor-variable
/// interaction headers (`south#c.year` -> `1`, `cc#tv` -> `1 1`) and `eform`.
#[allow(clippy::too_many_arguments)]
fn print_xt_nl_coef_table(
    dataset: Option<&Dataset>,
    depvar: &str,
    term_names: &[String],
    coefs: &[f64],
    ses: &[f64],
    col_hdr: &str,
    vcetype_hdr: Option<&str>,
    clustvar: Option<&str>,
    level: f64,
    eform: bool,
    eform_cons: bool,
    offset_name: Option<&str>,
    note_baseline_irr: bool,
    extra_aux_rows: &[(&str, f64, f64, f64, f64)], // (label, est, se, lo, hi)
) {
    let z_crit = crate::xt::gee_binary::inv_normal_cdf(0.5 + level / 200.0);
    let lvl_s = coef_table::fmt_level(level);
    let line = "-".repeat(78);
    println!();
    if let Some(cv) = clustvar {
        println!(
            "{:>50}",
            format!("(Std. err. adjusted for clustering on {cv})")
        );
    }
    println!("{line}");
    if let Some(vt) = vcetype_hdr {
        println!(
            "{:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
            "", "", vt, "", ""
        );
    }
    println!(
        "{depvar:>12} | {col_hdr:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
        "Std. err.", "z", "P>|z|"
    );
    println!("{:-<13}+{:-<64}", "", "");

    for (i, raw_nm) in term_names.iter().enumerate() {
        let nm = raw_nm.split_once(':').map(|(_, r)| r).unwrap_or(raw_nm);
        let b = coefs[i];
        let se = ses[i];
        let is_aux = raw_nm.starts_with('/') || raw_nm.starts_with("/:") || nm.starts_with('/');
        if is_aux {
            continue;
        }
        if b == 0.0 && se == 0.0 {
            continue;
        }
        let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        let lo = b - z_crit * se;
        let hi = b + z_crit * se;
        let do_exp = eform && (eform_cons || nm != "_cons");
        let (est_o, se_o, lo_o, hi_o) = if do_exp {
            let eb = b.exp();
            (eb, eb * se, lo.exp(), hi.exp())
        } else {
            (b, se, lo, hi)
        };
        let z_s = if z.is_finite() { format!("{z:.2}") } else { ".".to_string() };
        let p_s = fmt_p3(p);

        // Format interaction names like `1.south#c.year` -> header `south#c.year` + row `1`
        let (hdr_opt, stub) = if nm.contains('#') {
            let parts: Vec<&str> = nm.split('#').collect();
            let all_cont = parts.iter().all(|pt| pt.starts_with("c.") || pt.starts_with("C."));
            if all_cont {
                (None, nm.to_string())
            } else {
                let mut hdr_parts = Vec::with_capacity(parts.len());
                let mut code_parts = Vec::with_capacity(parts.len());
                for pt in &parts {
                    if pt.starts_with("c.") || pt.starts_with("C.") {
                        hdr_parts.push((*pt).to_string());
                    } else if let Some((lvl, vname)) = pt.split_once('.') {
                        hdr_parts.push(vname.to_string());
                        code_parts.push(lvl.trim_end_matches(['b', 'n', 'o']).to_string());
                    } else {
                        hdr_parts.push((*pt).to_string());
                    }
                }
                (Some(hdr_parts.join("#")), code_parts.join("  "))
            }
        } else if let Some((lvl, vname)) = nm.split_once('.') {
            if !lvl.eq_ignore_ascii_case("c") && !vname.contains('#') {
                let code = lvl.trim_end_matches(['b', 'n', 'o']);
                if let Some(lbl) = coef_table::lookup_value_label(dataset, vname, code) {
                    (None, lbl)
                } else {
                    (None, nm.to_string())
                }
            } else {
                (None, nm.to_string())
            }
        } else {
            (None, nm.to_string())
        };
        if let Some(hdr) = hdr_opt {
            println!("{hdr:>12} |");
        }
        println!(
            "{stub:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
            fmt_coef_val(est_o),
            fmt_coef_val(se_o),
            z_s,
            p_s,
            fmt_coef_val(lo_o),
            fmt_coef_val(hi_o)
        );
    }

    if let Some(on) = offset_name {
        let kind = if on.starts_with("ln(") {
            "(exposure)"
        } else {
            "(offset)"
        };
        println!("{on:>12} | {:>11}  {kind}", "1");
    }

    if !extra_aux_rows.is_empty() {
        let mut saw_slash = false;
        for &(lbl, est, se, lo, hi) in extra_aux_rows {
            if !lbl.starts_with('/') && !saw_slash {
                saw_slash = true;
                println!("{:-<13}+{:-<64}", "", "");
            } else if lbl.starts_with("/cut1") || lbl == "/lnsig2u" {
                println!("{:-<13}+{:-<64}", "", "");
            }
            println!(
                "{lbl:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                fmt_coef_val(est),
                fmt_coef_val(se),
                "",
                "",
                fmt_coef_val(lo),
                fmt_coef_val(hi)
            );
        }
    }
    println!("{line}");
    if note_baseline_irr {
        println!(
            "Note: _cons estimates baseline incidence rate (conditional on zero random\n      effects)."
        );
    }
}

/// Check if a `DesignTerm` references dataset column `col`.
fn term_uses_col(term: &DesignTerm, col: usize) -> bool {
    match term {
        DesignTerm::Continuous(c) => *c == col,
        DesignTerm::Indicator { col: c, .. } => *c == col,
        DesignTerm::Product(parts) => parts.iter().any(|pt| term_uses_col(pt, col)),
    }
}

/// Check if any term in `term_names` treats `var_name` as a factor variable (`#.var_name`).
fn var_is_factor_in_model(term_names: &[String], var_name: &str) -> bool {
    let vl = var_name.to_ascii_lowercase();
    for tn in term_names {
        let bare = tn.split_once(':').map(|(_, r)| r).unwrap_or(tn);
        for part in bare.split('#') {
            if let Some((pfx, vn)) = part.split_once('.') {
                if !pfx.eq_ignore_ascii_case("c") && vn.eq_ignore_ascii_case(&vl) {
                    return true;
                }
            }
        }
    }
    false
}

/// Collect unique base variable names in order of appearance in `term_names`.
fn collect_model_base_vars(ds: &Dataset, term_names: &[String]) -> Vec<String> {
    let mut vars = Vec::new();
    for tn in term_names {
        let bare = tn.split_once(':').map(|(_, r)| r).unwrap_or(tn);
        if bare == "_cons" || bare.starts_with('/') {
            continue;
        }
        for part in bare.split('#') {
            let vn = part.rsplit_once('.').map(|(_, v)| v).unwrap_or(part);
            if ds.variable_index(vn).is_some()
                && !vars.iter().any(|x: &String| x.eq_ignore_ascii_case(vn))
            {
                vars.push(vn.to_string());
            }
        }
    }
    vars
}

/// Parse `outcome(val|#idx)` token inside `predict` or `margins`.
fn parse_outcome_spec(raw: &str, categories: &[f64]) -> Result<usize, String> {
    let s = raw.trim();
    if let Some(num_s) = s.strip_prefix('#') {
        let idx = num_s
            .trim()
            .parse::<usize>()
            .map_err(|_| rc_err(198, format!("invalid outcome({raw})")))?;
        if idx == 0 || idx > categories.len() {
            return Err(rc_err(198, format!("outcome({raw}) out of range")));
        }
        Ok(idx - 1)
    } else {
        let v = s
            .parse::<f64>()
            .map_err(|_| rc_err(198, format!("invalid outcome({raw})")))?;
        categories
            .iter()
            .position(|&c| (c - v).abs() < 1e-9)
            .ok_or_else(|| rc_err(198, format!("outcome({raw}) not found")))
    }
}

/// Print Stata-style `xtgee` header lines.
fn print_xtgee_header(meta: &XtNonlinearMeta) {
    let obs_s = coef_table::fmt_int_commas(meta.n_obs);
    let ng_s = coef_table::fmt_int_commas(meta.n_groups);
    let fam = meta.gee_family.unwrap_or(GeeFamily::Gaussian);
    let link = meta.gee_link.unwrap_or(GeeLink::Identity);
    let corr = meta.gee_corr.unwrap_or(GeeCorr::Exchangeable);
    let grp_line = if corr.uses_time_var() {
        format!(
            "Group and time vars: {} {}",
            meta.ivar,
            meta.tvar.as_deref().unwrap_or("")
        )
    } else {
        format!("Group variable: {}", meta.ivar)
    };
    println!("{:<48}Number of obs     = {:>10}", "GEE population-averaged model", obs_s);
    println!("{grp_line:<48}Number of groups  = {:>10}", ng_s);
    let fam_disp = match fam {
        GeeFamily::NBinomial(k) => {
            if (k - k.round()).abs() < 1e-12 {
                format!("Negative binomial(k={})", k.round() as i64)
            } else {
                format!("Negative binomial(k={k})")
            }
        }
        other => other.display_name().to_string(),
    };
    println!("{:<48}Obs per group:", format!("Family: {fam_disp}"));
    println!(
        "{:<48}              min = {:>10}",
        format!("Link:   {}", link.display_name()),
        coef_table::fmt_int_commas(meta.g_min)
    );
    println!(
        "{:<48}              avg = {:>10.1}",
        format!("Correlation: {}", corr.display_name()),
        meta.g_avg
    );
    println!(
        "{:<48}              max = {:>10}",
        "",
        coef_table::fmt_int_commas(meta.g_max)
    );
    println!(
        "{:<48}Wald chi2({})      = {:>10.2}",
        "", meta.df_m, meta.chi2
    );
    let phi_s = if (meta.phi - 1.0).abs() < 1e-12 {
        "1".to_string()
    } else {
        fmt_stata_g9(meta.phi)
    };
    println!(
        "{:<48}Prob > chi2       = {:>10.4}",
        format!("Scale parameter = {phi_s}"),
        meta.p_val
    );
    if corr == GeeCorr::Independent {
        println!(
            "{:<48}Deviance          = {:>10.2}",
            format!("Pearson chi2({}) = {:>9.2}", meta.df_pear, meta.pearson_chi2),
            meta.deviance
        );
        println!(
            "{:<48}Dispersion        = {:>10}",
            format!("Dispersion (Pearson) = {:>9}", fmt_stata_g9(meta.chi2_dis)),
            fmt_stata_g9(meta.dispers)
        );
    }
}

/// Convert `GeeCorr` to a `StataMatrix` for `e(R)`.
fn corr_vec_to_matrix(corr: &[Vec<f64>]) -> StataMatrix {
    let n = corr.len();
    let mut data = Vec::with_capacity(n * n);
    for row in corr {
        data.extend_from_slice(row);
    }
    let mut m = StataMatrix::new(n, n, data);
    m.row_names = (1..=n).map(|i| format!("r{i}")).collect();
    m.col_names = (1..=n).map(|i| format!("c{i}")).collect();
    m
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // 1. xtgee (population-averaged GEE)
    // -----------------------------------------------------------------------
    pub(in crate::interpreter) fn exec_xtgee_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtgee", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let nmp = opts.flag(&["nmp"]);
        let rgf = opts.flag(&["rgf"]);
        let force = opts.flag(&["force"]);
        let nolog = opts.flag(&["nolog"]);
        let _log = opts.flag(&["log"]);
        let eform_flag = opts.flag(&["eform", "or", "irr", "rrr"]);
        let eform_val = opts.value(&["eform"]);
        let eform = eform_flag || eform_val.is_some();
        let nodisplay = opts.flag(&["nodisplay"]);
        let ivar_opt = opts.value(&["i"]);
        let tvar_opt = opts.value(&["t"]);
        let fam_raw = opts.value(&["family", "fam"]);
        let link_raw = opts.value(&["link"]);
        let corr_raw = opts.value(&["corr", "correlation"]);
        let scale_raw = opts.value(&["scale"]);
        let offset_raw = opts.value(&["offset", "off"]);
        let exposure_raw = opts.value(&["exposure", "exp"]);
        let max_iter = opts
            .value(&["iterate", "iter"])
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(100);
        let tol = opts
            .value(&["tolerance", "tol"])
            .and_then(|s| s.parse::<f64>().ok())
            .unwrap_or(1e-6);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["coef", "asis"]);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        opts.finish()?;

        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights("xtgee", true, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);

        // Replay existing GEE estimates if no varlist provided
        if tokens.is_empty() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            let meta = self
                .last_xt_nonlinear
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if active_cmd != "xtgee" || meta.cmd != "xtgee" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if fam_raw.is_some()
                || link_raw.is_some()
                || corr_raw.is_some()
                || scale_raw.is_some()
                || offset_raw.is_some()
                || exposure_raw.is_some()
                || ivar_opt.is_some()
                || tvar_opt.is_some()
                || noconstant
                || nmp
                || matches!(vce, VceMode::Robust | VceMode::Cluster(_))
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let eff_level_gee = level_opt.unwrap_or(self.level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level_gee));
            let is_pois_eform = eform
                && matches!(
                    meta.gee_family,
                    Some(GeeFamily::Poisson | GeeFamily::NBinomial(_))
                );
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_raw(&meta.full_param_names, &meta.full_coefs, &meta.full_ses, eff_level_gee, eform),
            );
            if !quiet && !nodisplay {
                let col_hdr = if is_pois_eform {
                    "IRR"
                } else if eform && meta.gee_link == Some(GeeLink::Logit) {
                    "Odds ratio"
                } else if eform {
                    "exp(b)"
                } else {
                    "Coefficient"
                };
                print_xtgee_header(&meta);
                let vt = if meta.vcetype.is_empty() {
                    None
                } else {
                    Some(meta.vcetype.as_str())
                };
                let cv = if meta.vcetype.is_empty() {
                    None
                } else {
                    meta.clustvar.as_deref().or(Some(meta.ivar.as_str()))
                };
                let off_disp = meta.offset_name.as_ref().map(|v| {
                    if meta.offset_is_log && !v.starts_with("ln(") {
                        format!("ln({v})")
                    } else {
                        v.clone()
                    }
                });
                print_xt_nl_coef_table(
                    self.dataset.as_ref(),
                    &meta.depvar,
                    &meta.full_param_names,
                    &meta.full_coefs,
                    &meta.full_ses,
                    col_hdr,
                    vt,
                    cv,
                    eff_level_gee,
                    eform,
                    is_pois_eform,
                    off_disp.as_deref(),
                    is_pois_eform,
                    &[],
                );
            }
            return Ok(());
        }

        let family = match fam_raw {
            Some(ref r) => parse_gee_family(r)?,
            None => GeeFamily::Gaussian,
        };
        let link = match link_raw {
            Some(ref r) => parse_gee_link(r)?,
            None => family.default_link(),
        };
        let corr = match corr_raw {
            Some(ref r) => parse_gee_corr(r)?,
            None => GeeCorr::Exchangeable,
        };
        let scale_opt = match scale_raw {
            Some(ref r) => parse_gee_scale(r)?,
            None => GeeScaleOpt::Default,
        };
        let (offset_var, offset_is_log) = if let Some(ov) = exposure_raw {
            (Some(ov), true)
        } else if let Some(ov) = offset_raw {
            (Some(ov), false)
        } else {
            (None, false)
        };
        let panel_var = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let tvar_name = self.resolve_xt_time_var(tvar_opt.as_deref());
        if corr.uses_time_var() && tvar_name.is_none() {
            return Err(rc_err(459, "time variable not set; use xtset panelvar timevar or t()"));
        }
        let robust = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
        let clust_var_opt = match &vce {
            VceMode::Cluster(cv) => Some(cv.clone()),
            _ => None,
        };

        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "xtgee requires a dependent variable"));
        };

        let (
            depvar_col,
            depvar_name,
            term_names,
            terms,
            offset_col,
            sample_mask,
            res,
            n_clusters_opt,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let depvar_col = ds.column_index(depvar)?;
            let depvar_name = ds.variables[depvar_col].name.clone();
            let ivar_col = ds.column_index(&panel_var)?;
            let tvar_col = tvar_name.as_deref().and_then(|nm| ds.variable_index(nm));
            let cl_col = match &clust_var_opt {
                Some(cv) => Some(ds.column_index(cv)?),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
            let k_x = terms.len();
            let p = k_x + usize::from(!noconstant);

            let mut y = Vec::new();
            let mut x = Vec::new();
            let mut off = Vec::new();
            let mut pmap: BTreeMap<PanelKey, usize> = BTreeMap::new();
            let mut pkeys = Vec::new();
            let mut tvals = Vec::new();
            let mut cl_map: HashMap<PanelKey, usize> = HashMap::new();
            let mut panel_cl_ids: Vec<usize> = Vec::new();
            let mut sample_mask = vec![false; ds.row_count()];

            for &r in &row_indices {
                let cells = &ds.rows[r];
                let Some(yv) = cells[depvar_col].as_number() else {
                    continue;
                };
                let Some(pk) = PanelKey::from_cell(&cells[ivar_col]) else {
                    continue;
                };
                let ov = if let Some(oc) = offset_col {
                    let Some(rv) = cells[oc].as_number() else {
                        continue;
                    };
                    if offset_is_log {
                        if rv <= 0.0 {
                            continue;
                        }
                        rv.ln()
                    } else {
                        rv
                    }
                } else {
                    0.0
                };
                let mut xrow = Vec::with_capacity(p);
                let mut ok = true;
                for t in &terms {
                    match t.eval(cells) {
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
                if !noconstant {
                    xrow.push(1.0);
                }
                let next_id = pmap.len();
                let pid = *pmap.entry(pk).or_insert(next_id);
                if let Some(cc) = cl_col {
                    let ckey = PanelKey::from_cell(&cells[cc])
                        .ok_or_else(|| rc_err(459, "missing cluster value"))?;
                    let next_cid = cl_map.len();
                    let cid = *cl_map.entry(ckey).or_insert(next_cid);
                    if pid == panel_cl_ids.len() {
                        panel_cl_ids.push(cid);
                    } else if panel_cl_ids[pid] != cid {
                        return Err(rc_err(498, "panels are not nested within clusters"));
                    }
                }
                let tv = tvar_col
                    .and_then(|tc| cells[tc].as_number())
                    .unwrap_or(y.len() as f64);
                sample_mask[r] = true;
                y.push(if family == GeeFamily::Binomial {
                    if yv != 0.0 { 1.0 } else { 0.0 }
                } else {
                    yv
                });
                x.push(xrow);
                off.push(ov);
                pkeys.push(pid);
                tvals.push(tv);
            }
            let (panel_cluster_ids, n_clusters, n_clusters_opt) = if cl_col.is_some() {
                let nc = cl_map.len();
                (Some(panel_cl_ids), nc, Some(nc))
            } else {
                (None, 0, if robust { Some(pmap.len()) } else { None })
            };
            let is_time_corr = matches!(
                corr,
                GeeCorr::Ar(_) | GeeCorr::Stationary(_) | GeeCorr::Nonstationary(_)
            );
            if is_time_corr && !force && tvar_col.is_some() {
                let delta = self.resolve_xt_delta();
                let tol_gap = 1e-6 * (1.0 + delta.abs());
                let mut by_panel_t: Vec<Vec<f64>> = vec![Vec::new(); pmap.len()];
                for (&pid, &tv) in pkeys.iter().zip(tvals.iter()) {
                    by_panel_t[pid].push(tv);
                }
                for ts in &mut by_panel_t {
                    ts.sort_by(|a, b| a.total_cmp(b));
                    for w in ts.windows(2) {
                        if ((w[1] - w[0]) - delta).abs() > tol_gap {
                            return Err(rc_err(
                                459,
                                "observations not equally spaced in time; specify force to override",
                            ));
                        }
                    }
                }
            }
            let inp = GeeInput {
                y,
                x,
                offset: off,
                panel_keys: pkeys,
                time_vals: tvals,
                family,
                link,
                corr,
                nmp,
                scale_opt,
                robust,
                panel_cluster_ids,
                n_clusters,
                rgf,
                max_iter,
                tol,
            };
            let res = fit_xtgee_engine(&inp, k_x)?;
            (depvar_col, depvar_name, term_names, terms, offset_col, sample_mask, res, n_clusters_opt)
        };

        let mut param_names = term_names.clone();
        if !noconstant {
            param_names.push("_cons".to_string());
        }
        let kind = match (family, link) {
            (GeeFamily::Binomial, GeeLink::Probit) => ModelKind::Probit,
            (GeeFamily::Binomial, GeeLink::Logit) => ModelKind::Logit,
            (GeeFamily::Binomial, GeeLink::Cloglog) => ModelKind::Cloglog,
            (GeeFamily::Poisson, GeeLink::Log) => ModelKind::Poisson,
            _ => ModelKind::Ols,
        };
        let vcetype_s = if robust {
            if is_canonical_link(family, link) {
                "Robust".to_string()
            } else {
                "Semirobust".to_string()
            }
        } else {
            String::new()
        };

        let meta = XtNonlinearMeta {
            cmd: "xtgee".to_string(),
            cmd2: None,
            model: "pa".to_string(),
            depvar: depvar_name.clone(),
            ivar: panel_var.clone(),
            tvar: tvar_name.clone(),
            term_names: term_names.clone(),
            terms: terms.clone(),
            noconstant,
            offset_col,
            offset_is_log,
            offset_name: offset_var.clone(),
            beta: res.beta.clone(),
            vcov_beta: res.vcov.clone(),
            full_param_names: param_names.clone(),
            full_coefs: res.beta.clone(),
            full_ses: res.ses.clone(),
            full_vcov: res.vcov.clone(),
            sample_mask: sample_mask.clone(),
            n_obs: res.n_obs,
            n_groups: res.n_groups,
            g_min: res.g_min,
            g_avg: res.g_avg,
            g_max: res.g_max,
            chi2: res.chi2,
            df_m: res.df_m,
            p_val: res.p_val,
            gee_family: Some(family),
            gee_link: Some(link),
            gee_corr: Some(corr),
            corr_mat: res.corr_mat.clone(),
            alpha: res.alpha,
            phi: res.phi,
            nmp,
            vcetype: vcetype_s.clone(),
            clustvar: if robust {
                clust_var_opt.clone().or_else(|| Some(panel_var.clone()))
            } else {
                None
            },
            df_pear: res.df_pear,
            pearson_chi2: res.pearson_chi2,
            deviance: res.deviance,
            dispers: res.dispers,
            chi2_dis: res.chi2_dis,
            bin_link: None,
            intmethod: IntMethod::Mvaghermite,
            n_quad: 0,
            lnsig2u: 0.0,
            lnsig2u_se: 0.0,
            sigma_u: 0.0,
            sigma_u_se: 0.0,
            rho: res.alpha,
            rho_se: 0.0,
            ll: f64::NAN,
            ll_c: f64::NAN,
            chi2_c: 0.0,
            p_c: f64::NAN,
            ord_link: None,
            categories: Vec::new(),
            cuts: Vec::new(),
            sigma2_u: 0.0,
            sigma2_u_se: 0.0,
        };

        if !quiet && !nodisplay {
            if !nolog {
                for &(it, it_tol) in &res.iter_log {
                    println!("Iteration {it}:   Tolerance = {:>10}", fmt_stata_g9(it_tol));
                }
            }
            print_xtgee_header(&meta);
            let is_pois_eform = eform
                && matches!(family, GeeFamily::Poisson | GeeFamily::NBinomial(_));
            let col_hdr = if is_pois_eform {
                "IRR"
            } else if eform && link == GeeLink::Logit {
                "Odds ratio"
            } else if eform {
                "exp(b)"
            } else {
                "Coefficient"
            };
            let vt = if robust { Some(vcetype_s.as_str()) } else { None };
            let cv = if robust {
                meta.clustvar.as_deref().or(Some(panel_var.as_str()))
            } else {
                None
            };
            let off_disp = offset_var.as_ref().map(|v| {
                if offset_is_log && !v.starts_with("ln(") {
                    format!("ln({v})")
                } else {
                    v.clone()
                }
            });
            print_xt_nl_coef_table(
                self.dataset.as_ref(),
                &depvar_name,
                &param_names,
                &res.beta,
                &res.ses,
                col_hdr,
                vt,
                cv,
                level_opt.unwrap_or(self.level),
                eform,
                is_pois_eform,
                off_disp.as_deref(),
                is_pois_eform,
                &[],
            );
        }

        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("xtgee".to_string()));
        extra_e.insert("model".to_string(), Cell::String("pa".to_string()));
        extra_e.insert("family".to_string(), Cell::String(family.e_name().to_string()));
        extra_e.insert("link".to_string(), Cell::String(link.e_name().to_string()));
        extra_e.insert("corr".to_string(), Cell::String(corr.e_name()));
        extra_e.insert("ivar".to_string(), Cell::String(panel_var));
        if let Some(ref tv) = tvar_name {
            extra_e.insert("tvar".to_string(), Cell::String(tv.clone()));
        }
        if let Some(ref ov) = offset_var {
            let off_val = if offset_is_log && !ov.starts_with("ln(") {
                format!("ln({ov})")
            } else {
                ov.clone()
            };
            extra_e.insert("offset".to_string(), Cell::String(off_val));
        }
        extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        extra_e.insert("N_g".to_string(), Cell::Number(res.n_groups as f64));
        extra_e.insert("g_min".to_string(), Cell::Number(res.g_min as f64));
        extra_e.insert("g_avg".to_string(), Cell::Number(res.g_avg));
        extra_e.insert("g_max".to_string(), Cell::Number(res.g_max as f64));
        extra_e.insert("phi".to_string(), Cell::Number(res.phi));
        extra_e.insert("scale".to_string(), Cell::Number(res.phi));
        extra_e.insert("alpha".to_string(), Cell::Number(res.alpha));
        extra_e.insert("rho".to_string(), Cell::Number(res.alpha));
        extra_e.insert("df_pear".to_string(), Cell::Number(res.df_pear as f64));
        extra_e.insert("deviance".to_string(), Cell::Number(res.deviance));
        extra_e.insert("dispers".to_string(), Cell::Number(res.dispers));
        extra_e.insert("chi2_dis".to_string(), Cell::Number(res.chi2_dis));
        extra_e.insert("chi2".to_string(), Cell::Number(res.chi2));
        extra_e.insert("p".to_string(), Cell::Number(res.p_val));
        extra_e.insert("tol".to_string(), Cell::Number(tol));
        extra_e.insert("dif".to_string(), Cell::Number(res.final_tol));
        extra_e.insert("rank".to_string(), Cell::Number(param_names.len() as f64));
        if nmp {
            extra_e.insert("nmp".to_string(), Cell::String("nmp".to_string()));
        }
        if let Some(ref cv) = clust_var_opt {
            extra_e.insert("vce".to_string(), Cell::String("cluster".to_string()));
            extra_e.insert("vcetype".to_string(), Cell::String(vcetype_s));
            extra_e.insert("clustvar".to_string(), Cell::String(cv.clone()));
            if let Some(nc) = n_clusters_opt {
                extra_e.insert("N_clust".to_string(), Cell::Number(nc as f64));
            }
        } else if robust {
            extra_e.insert("vce".to_string(), Cell::String("robust".to_string()));
            extra_e.insert("vcetype".to_string(), Cell::String(vcetype_s));
            extra_e.insert("N_clust".to_string(), Cell::Number(res.n_groups as f64));
        } else {
            extra_e.insert("vce".to_string(), Cell::String("conventional".to_string()));
        }
        extra_e.insert("predict".to_string(), Cell::String("xtgee_p".to_string()));

        let fitted = FittedRegression {
            kind,
            depvar_col,
            depvar_name,
            term_names,
            terms,
            coefs: res.beta.clone(),
            ses: res.ses.clone(),
            vcov: res.vcov.clone(),
            noconstant,
            sample_mask,
            n_obs: res.n_obs,
            df_m: res.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: res.phi.sqrt(),
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(res.chi2),
            r2_p: None,
            rank: param_names.len(),
            vce,
            n_clust: n_clusters_opt,
            offset_col,
            offset_is_log,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };
        let (b_mat, v_mat) = build_b_v_mats(&param_names, &res.beta, &res.vcov);
        let (_, vmb_mat) = build_b_v_mats(&param_names, &res.beta, &res.v_modelbased);
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("xtgee {rest}")));
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("V_modelbased".to_string(), vmb_mat);
        self.e_matrices
            .insert("R".to_string(), corr_vec_to_matrix(&res.corr_mat));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        let eff_level_gee = level_opt.unwrap_or(self.level);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_gee));
        self.r_matrices.insert(
            "table".to_string(),
            build_r_table_raw(&param_names, &res.beta, &res.ses, eff_level_gee, eform),
        );
        self.e_sample = Some(fitted.sample_mask.clone());
        self.clear_xt_est_state();
        self.last_regression = Some(fitted);
        self.last_xt_nonlinear = Some(meta);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 2. estat wcorrelation [, compact format(%fmt)]
    // -----------------------------------------------------------------------
    pub(in crate::interpreter) fn exec_estat_wcorrelation(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_, options) = split_comma(rest.trim());
        let mut compact = false;
        let mut fmt_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "compact" || low == "comp" {
                compact = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["format", "fmt"]) {
                fmt_opt = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let r_mat = self
            .e_matrices
            .get("R")
            .cloned()
            .ok_or_else(|| rc_err(301, "estat wcorrelation requires xtgee estimates"))?;
        let ivar = self
            .e_results
            .get("ivar")
            .map(format_cell_for_display)
            .unwrap_or_else(|| "group".to_string());
        let corr_str = self
            .e_results
            .get("corr")
            .map(format_cell_for_display)
            .unwrap_or_default();
        self.r_matrices.insert("R".to_string(), r_mat.clone());
        if !quiet {
            if compact {
                println!("Estimated within-{ivar} correlation ({corr_str}):");
                if r_mat.rows >= 2 {
                    println!(
                        "    alpha = {}",
                        fmt_with_spec(r_mat.data[r_mat.cols], fmt_opt.as_deref())
                    );
                } else {
                    println!("    R[1,1] = 1");
                }
            } else {
                println!("Estimated within-{ivar} correlation matrix R:");
                let n = r_mat.rows;
                let cols_per_block = if fmt_opt.is_some() { 7 } else { 6 };
                let col_w = 11usize;
                let mut start = 0usize;
                while start < n {
                    let end = (start + cols_per_block).min(n);
                    print!("{:>8}", "");
                    for c in start..end {
                        print!("{:>col_w$}", format!("c{}", c + 1));
                    }
                    println!();
                    for r in start..n {
                        print!("{:>8}", format!("r{}", r + 1));
                        for c in start..end.min(r + 1) {
                            let val = r_mat.data[r * r_mat.cols + c];
                            print!("{:>col_w$}", fmt_with_spec(val, fmt_opt.as_deref()));
                        }
                        println!();
                    }
                    start = end;
                }
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 3. xtprobit, xtcloglog, xtlogit (RE / PA / FE)
    // -----------------------------------------------------------------------
    pub(in crate::interpreter) fn exec_xtprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_xt_binary_dispatch("xtprobit", ReBinaryLink::Probit, rest, quiet)
    }

    pub(in crate::interpreter) fn exec_xtcloglog_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_xt_binary_dispatch("xtcloglog", ReBinaryLink::Cloglog, rest, quiet)
    }

    pub(in crate::interpreter) fn exec_xtlogit_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_xt_binary_dispatch("xtlogit", ReBinaryLink::Logit, rest, quiet)
    }

    fn exec_xt_binary_dispatch(
        &mut self,
        cmd_name: &str,
        link: ReBinaryLink,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse(cmd_name, options);
        let is_pa = opts.flag(&["pa"]);
        let is_fe = opts.flag(&["fe"]);
        let is_re = opts.flag(&["re"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let nolog = opts.flag(&["nolog"]);
        let _log = opts.flag(&["log"]);
        let show_or = opts.flag(&["or", "eform"]);
        let nmp = opts.flag(&["nmp"]);
        let ivar_opt = opts.value(&["i", "group"]);
        let tvar_opt = opts.value(&["t"]);
        let corr_opt = opts.value(&["corr", "correlation"]);
        let scale_opt = opts.value(&["scale"]);
        let offset_raw = opts.value(&["offset", "off"]);
        let exposure_raw = opts.value(&["exposure", "exp"]);
        let intmethod_raw = opts.value(&["intmethod", "intm"]);
        let intpoints_raw = opts.value(&["intpoints", "intp"]);
        let intpoints = intpoints_raw
            .as_deref()
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(12);
        let max_iter = opts
            .value(&["iterate", "iter"])
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(100);
        let vce_raw = opts.value(&["vce"]);
        let mut jk_opts: Option<String> = None;
        let mut bs_opts: Option<String> = None;
        let mut vce_override: Option<VceMode> = None;
        if let Some(ref vr) = vce_raw {
            let (vt, vrest) = split_word(vr.trim());
            let vtl = vt.trim_end_matches(',').to_ascii_lowercase();
            let vrc = vrest.trim().trim_start_matches(',').trim().to_string();
            match vtl.as_str() {
                "jackknife" | "jack" | "jk" => jk_opts = Some(vrc),
                "bootstrap" | "boot" | "bs" => bs_opts = Some(vrc),
                "oim" | "eim" | "conventional" => vce_override = Some(VceMode::Oim),
                "robust" | "r" => vce_override = Some(VceMode::Robust),
                "cluster" | "cl" => vce_override = Some(VceMode::Cluster(vrc)),
                other => return Err(rc_err(198, format!("{cmd_name} vce({other}) is not implemented"))),
            }
        }
        let vce = vce_override.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["coef", "asis", "force"]);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        opts.accept_value(&["tolerance", "tol"]);
        opts.finish()?;

        // Check empty-varlist replay BEFORE `if is_pa` so `xtlogit, pa` never overwrites active e()
        let (main_no_w_chk, w_chk) = split_weight_clause(main)?;
        if !is_fe {
            super::check_xt_weights(cmd_name, false, &w_chk)?;
        }
        let (varlist_chk, _) = split_qualifiers(&main_no_w_chk)?;
        if split_names(&varlist_chk).is_empty() {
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
            if active_cmd != cmd_name && active_cmd2 != cmd_name {
                return Err(rc_err(301, "last estimates not found"));
            }
            if is_pa
                || is_fe
                || is_re
                || noconstant
                || nmp
                || ivar_opt.is_some()
                || tvar_opt.is_some()
                || corr_opt.is_some()
                || scale_opt.is_some()
                || offset_raw.is_some()
                || exposure_raw.is_some()
                || intmethod_raw.is_some()
                || intpoints_raw.is_some()
                || vce_raw.is_some()
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let meta = self
                .last_xt_nonlinear
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let eff_level = level_opt.unwrap_or(self.level);
            let is_or = show_or && link == ReBinaryLink::Logit;
            if meta.model == "pa" {
                let mut gopts = vec![format!("level({eff_level})")];
                if is_or {
                    gopts.push("eform".to_string());
                }
                return self.exec_xtgee_v2(&format!(", {}", gopts.join(" ")), quiet);
            }
            self.r_results.insert("level".to_string(), Cell::Number(eff_level));
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_raw(&meta.full_param_names, &meta.full_coefs, &meta.full_ses, eff_level, is_or),
            );
            if !quiet {
                let title = if meta.model == "fe" {
                    "Conditional fixed-effects logistic regression"
                } else {
                    match link {
                        ReBinaryLink::Logit => "Random-effects logistic regression",
                        ReBinaryLink::Probit => "Random-effects probit regression",
                        ReBinaryLink::Cloglog => "Random-effects complementary log-log regression",
                    }
                };
                println!(
                    "{title:<48}Number of obs     = {:>10}",
                    coef_table::fmt_int_commas(meta.n_obs)
                );
                let col_hdr = if is_or { "Odds ratio" } else { "Coefficient" };
                let vt = if meta.vcetype.is_empty() { None } else { Some(meta.vcetype.as_str()) };
                let cv = if vt.is_some() {
                    meta.clustvar.as_deref().or_else(|| {
                        self.e_results.get("clustvar").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                    })
                } else {
                    None
                };
                print_xt_nl_coef_table(
                    self.dataset.as_ref(),
                    &meta.depvar,
                    &meta.full_param_names,
                    &meta.full_coefs,
                    &meta.full_ses,
                    col_hdr,
                    vt,
                    cv,
                    eff_level,
                    is_or,
                    false,
                    meta.offset_name.as_deref(),
                    false,
                    &[],
                );
            }
            return Ok(());
        }

        // --- jackknife:/bootstrap: prefix delegation for FE, RE, and PA ---
        if is_fe && link != ReBinaryLink::Logit {
            return Err(rc_err(198, format!("{cmd_name} does not support fe")));
        }
        if jk_opts.is_some() || bs_opts.is_some() {
            let ivar = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
            let build_sub_opts = |id_var: &str| -> String {
                let mut sub_opts = if is_fe {
                    vec!["fe".to_string(), format!("i({id_var})")]
                } else if is_pa {
                    let mut v = vec!["pa".to_string(), format!("i({id_var})")];
                    if let Some(ref t) = tvar_opt {
                        v.push(format!("t({t})"));
                    }
                    if let Some(ref c) = corr_opt {
                        v.push(format!("corr({c})"));
                    }
                    if let Some(ref s) = scale_opt {
                        v.push(format!("scale({s})"));
                    }
                    if noconstant {
                        v.push("noconstant".to_string());
                    }
                    if nmp {
                        v.push("nmp".to_string());
                    }
                    if nolog {
                        v.push("nolog".to_string());
                    }
                    v
                } else {
                    let mut v = vec!["re".to_string(), format!("i({id_var})")];
                    if let Some(ref im) = intmethod_raw {
                        v.push(format!("intmethod({im})"));
                    }
                    if let Some(ref ip) = intpoints_raw {
                        v.push(format!("intpoints({ip})"));
                    }
                    v.push(format!("iterate({max_iter})"));
                    if noconstant {
                        v.push("noconstant".to_string());
                    }
                    if nolog {
                        v.push("nolog".to_string());
                    }
                    v
                };
                if show_or && (is_fe || is_pa || link == ReBinaryLink::Logit) {
                    sub_opts.push("or".to_string());
                }
                if let Some(ref ov) = offset_raw {
                    sub_opts.push(format!("offset({ov})"));
                }
                if !is_fe {
                    if let Some(ref ev) = exposure_raw {
                        sub_opts.push(format!("exposure({ev})"));
                    }
                }
                if let Some(lv) = level_opt {
                    sub_opts.push(format!("level({lv})"));
                }
                sub_opts.join(" ")
            };
            if let Some(jko) = jk_opts {
                let prefix_opts = if jko.is_empty() {
                    format!("cluster({ivar})")
                } else {
                    format!("cluster({ivar}) {jko}")
                };
                let cmd = format!("jackknife, {prefix_opts}: {cmd_name} {main}, {}", build_sub_opts(&ivar));
                let res = self.exec_command(&cmd, quiet).map(|_| ());
                if res.is_ok() {
                    self.e_results.insert("ivar".to_string(), Cell::String(ivar));
                    if is_pa {
                        self.e_results.insert("cmd2".to_string(), Cell::String(cmd_name.to_string()));
                    }
                }
                return res;
            }
            if let Some(bso) = bs_opts {
                let idc = format!("__xtbs_id_{}", self.temp_counter);
                self.temp_counter += 1;
                let had_orig = self
                    .dataset
                    .as_ref()
                    .is_some_and(|ds| ds.variable_index(&idc).is_some());
                if !had_orig {
                    if let Some(ds) = self.dataset.as_mut() {
                        let ic = ds.column_index(&ivar)?;
                        let col_data: Vec<Cell> = ds.rows.iter().map(|r| r[ic].clone()).collect();
                        ds.add_variable(idc.clone(), VariableType::Long, col_data)?;
                    }
                }
                let prefix_opts = if bso.is_empty() {
                    format!("cluster({ivar}) idcluster({idc})")
                } else {
                    format!("cluster({ivar}) idcluster({idc}) {bso}")
                };
                let cmd = format!("bootstrap, {prefix_opts}: {cmd_name} {main}, {}", build_sub_opts(&idc));
                let res = self.exec_command(&cmd, quiet).map(|_| ());
                if !had_orig {
                    if let Some(ds) = self.dataset.as_mut() {
                        let _ = ds.drop_variable(&idc);
                    }
                }
                if res.is_ok() {
                    self.e_results.insert("ivar".to_string(), Cell::String(ivar));
                    if is_pa {
                        self.e_results.insert("cmd2".to_string(), Cell::String(cmd_name.to_string()));
                    }
                }
                return res;
            }
        }

        // --- PA branch: delegate to exec_xtgee with exact e(cmd)/e(cmd2) parity ---
        if is_pa {
            let mut gopts = vec![
                "family(binomial)".to_string(),
                format!("link({})", link.as_str()),
            ];
            if let Some(c) = corr_opt {
                gopts.push(format!("corr({c})"));
            } else {
                gopts.push("corr(exchangeable)".to_string());
            }
            if let Some(i) = ivar_opt {
                gopts.push(format!("i({i})"));
            }
            if let Some(t) = tvar_opt {
                gopts.push(format!("t({t})"));
            }
            if let Some(s) = scale_opt {
                gopts.push(format!("scale({s})"));
            }
            if let Some(o) = offset_raw {
                gopts.push(format!("offset({o})"));
            }
            if let Some(e) = exposure_raw {
                gopts.push(format!("exposure({e})"));
            }
            if noconstant {
                gopts.push("noconstant".to_string());
            }
            if nmp {
                gopts.push("nmp".to_string());
            }
            if nolog {
                gopts.push("nolog".to_string());
            }
            if let Some(lv) = level_opt {
                gopts.push(format!("level({lv})"));
            }
            if show_or {
                gopts.push("eform".to_string());
            }
            match &vce {
                VceMode::Robust => gopts.push("vce(robust)".to_string()),
                VceMode::Cluster(cv) => gopts.push(format!("vce(cluster {cv})")),
                _ => {}
            }
            let gee_rest = format!("{main}, {}", gopts.join(" "));
            self.exec_xtgee_v2(&gee_rest, quiet)?;
            self.e_results
                .insert("cmd".to_string(), Cell::String("xtgee".to_string()));
            self.e_results
                .insert("cmd2".to_string(), Cell::String(cmd_name.to_string()));
            self.e_results
                .insert("cmdline".to_string(), Cell::String(format!("{cmd_name} {rest}")));
            if let Some(ref mut meta) = self.last_xt_nonlinear {
                meta.cmd2 = Some(cmd_name.to_string());
            }
            return Ok(());
        }

        // --- FE branch (`xtlogit, fe` via `clogit`) ---
        if is_fe {
            let ivar = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
            let (main_no_w, weight_raw) = split_weight_clause(main)?;
            let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
            let tokens = split_names(&varlist_str);
            let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                return Err(rc_err(100, "xtlogit requires a dependent variable"));
            };
            let (mut fitted, n_g, g_min, g_avg, g_max) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let depvar_col = ds.column_index(depvar)?;
                let depvar_name = ds.variables[depvar_col].name.clone();
                let group_col = ds.column_index(&ivar)?;
                let offset_col = match offset_raw {
                    Some(ref ov) => Some(ds.column_index(ov)?),
                    None => None,
                };
                let weight = match weight_raw {
                    Some((kind, ref wvar)) => Some((kind, ds.column_index(wvar)?)),
                    None => None,
                };
                let mask = self.selected_mask(ds, &qualifiers)?;
                let row_indices: Vec<usize> = mask
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &k)| if k { Some(i) } else { None })
                    .collect();
                let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
                let fit = fit_clogit(
                    ds,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar.clone(),
                    term_names,
                    terms,
                    &row_indices,
                    offset_col,
                    weight,
                    vce.clone(),
                )?;
                let (ng, gmin, gavg, gmax) =
                    Self::compute_group_stats_from_mask(ds, group_col, &fit.sample_mask);
                (fit, ng, gmin, gavg, gmax)
            };
            let n_drop = fitted
                .extra_e
                .get("N_drop")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let n_gdrop = fitted
                .extra_e
                .get("N_group_drop")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let has_mult = fitted.extra_e.contains_key("multiple");
            fitted
                .extra_e
                .insert("cmd".to_string(), Cell::String("clogit".to_string()));
            fitted
                .extra_e
                .insert("cmd2".to_string(), Cell::String("xtlogit".to_string()));
            fitted
                .extra_e
                .insert("model".to_string(), Cell::String("fe".to_string()));
            fitted
                .extra_e
                .insert("ivar".to_string(), Cell::String(ivar.clone()));
            fitted
                .extra_e
                .insert("N_g".to_string(), Cell::Number(n_g as f64));
            fitted
                .extra_e
                .insert("g_min".to_string(), Cell::Number(g_min as f64));
            fitted
                .extra_e
                .insert("g_avg".to_string(), Cell::Number(g_avg));
            fitted
                .extra_e
                .insert("g_max".to_string(), Cell::Number(g_max as f64));
            fitted
                .extra_e
                .insert("converged".to_string(), Cell::Number(1.0));
            let is_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
            let eff_clust = match &vce {
                VceMode::Cluster(cv) => Some(cv.clone()),
                VceMode::Robust => Some(ivar.clone()),
                _ => None,
            };
            if is_rob {
                let nc = fitted.n_clust.unwrap_or(n_g);
                fitted.n_clust = Some(nc);
                fitted.extra_e.insert(
                    "vce".to_string(),
                    Cell::String(if matches!(vce, VceMode::Cluster(_)) { "cluster" } else { "robust" }.to_string()),
                );
                fitted.extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
                if let Some(ref cv) = eff_clust {
                    fitted.extra_e.insert("clustvar".to_string(), Cell::String(cv.clone()));
                }
                fitted.extra_e.insert("N_clust".to_string(), Cell::Number(nc as f64));
            }
            let ll_v = fitted.ll.unwrap_or(0.0);
            let chi2_v = fitted.chi2.unwrap_or(0.0);
            let p_v = chi2_sf(chi2_v, fitted.df_m.max(1) as f64);

            if !quiet {
                if has_mult {
                    println!("note: multiple positive outcomes within groups encountered.");
                }
                if n_gdrop > 0 {
                    println!(
                        "note: {} groups ({} obs) omitted because of all positive or",
                        coef_table::fmt_int_commas(n_gdrop),
                        coef_table::fmt_int_commas(n_drop)
                    );
                    println!("      all negative outcomes.");
                }
                println!(
                    "{:<48}Number of obs     = {:>10}",
                    "Conditional fixed-effects logistic regression",
                    coef_table::fmt_int_commas(fitted.n_obs)
                );
                println!(
                    "{:<48}Number of groups  = {:>10}",
                    format!("Group variable: {ivar}"),
                    coef_table::fmt_int_commas(n_g)
                );
                println!("{:<48}Obs per group:", "");
                println!(
                    "{:<48}              min = {:>10}",
                    "",
                    coef_table::fmt_int_commas(g_min)
                );
                println!("{:<48}              avg = {:>10.1}", "", g_avg);
                println!(
                    "{:<48}              max = {:>10}",
                    "",
                    coef_table::fmt_int_commas(g_max)
                );
                if is_rob {
                    println!(
                        "{:<48}Wald chi2({})      = {:>10.2}",
                        "", fitted.df_m, chi2_v
                    );
                    println!(
                        "{:<48}Prob > chi2       = {:>10.4}",
                        format!("Log pseudolikelihood = {ll_v:.4}"),
                        p_v
                    );
                } else {
                    println!(
                        "{:<48}LR chi2({})        = {:>10.2}",
                        "", fitted.df_m, chi2_v
                    );
                    println!(
                        "{:<48}Prob > chi2       = {:>10.4}",
                        format!("Log likelihood = {ll_v:.4}"),
                        p_v
                    );
                }
                print_xt_nl_coef_table(
                    self.dataset.as_ref(),
                    &fitted.depvar_name,
                    &fitted.term_names,
                    &fitted.coefs,
                    &fitted.ses,
                    if show_or { "Odds ratio" } else { "Coefficient" },
                    if is_rob { Some("Robust") } else { None },
                    eff_clust.as_deref(),
                    level_opt.unwrap_or(self.level),
                    show_or,
                    false,
                    offset_raw.as_deref(),
                    false,
                    &[],
                );
            }
            let (b_mat, v_mat) = build_b_v_mats(&fitted.term_names, &fitted.coefs, &fitted.vcov);
            self.e_results = fitted.to_e_results();
            self.e_results
                .insert("cmdline".to_string(), Cell::String(format!("xtlogit {rest}")));
            self.e_matrices.clear();
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
            self.b_coefs = Some(fitted.coef_map());
            self.se_coefs = Some(fitted.se_map());
            let eff_level_fe = level_opt.unwrap_or(self.level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level_fe));
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_raw(&fitted.term_names, &fitted.coefs, &fitted.ses, eff_level_fe, show_or),
            );
            self.e_sample = Some(fitted.sample_mask.clone());
            self.clear_xt_est_state();
            self.last_xt_nonlinear = Some(XtNonlinearMeta {
                cmd: "clogit".to_string(),
                cmd2: Some("xtlogit".to_string()),
                model: "fe".to_string(),
                depvar: fitted.depvar_name.clone(),
                ivar,
                tvar: None,
                term_names: fitted.term_names.clone(),
                terms: fitted.terms.clone(),
                noconstant: true,
                offset_col: fitted.offset_col,
                offset_is_log: false,
                offset_name: offset_raw,
                beta: fitted.coefs.clone(),
                vcov_beta: fitted.vcov.clone(),
                full_param_names: fitted.term_names.clone(),
                full_coefs: fitted.coefs.clone(),
                full_ses: fitted.ses.clone(),
                full_vcov: fitted.vcov.clone(),
                sample_mask: fitted.sample_mask.clone(),
                n_obs: fitted.n_obs,
                n_groups: n_g,
                g_min,
                g_avg,
                g_max,
                chi2: chi2_v,
                df_m: fitted.df_m,
                p_val: p_v,
                gee_family: None,
                gee_link: None,
                gee_corr: None,
                corr_mat: Vec::new(),
                alpha: 0.0,
                phi: 1.0,
                nmp: false,
                vcetype: if is_rob { "Robust".to_string() } else { String::new() },
                clustvar: eff_clust,
                df_pear: 0,
                pearson_chi2: 0.0,
                deviance: 0.0,
                dispers: 0.0,
                chi2_dis: 0.0,
                bin_link: Some(ReBinaryLink::Logit),
                intmethod: IntMethod::Mvaghermite,
                n_quad: 0,
                lnsig2u: 0.0,
                lnsig2u_se: 0.0,
                sigma_u: 0.0,
                sigma_u_se: 0.0,
                rho: 0.0,
                rho_se: 0.0,
                ll: ll_v,
                ll_c: f64::NAN,
                chi2_c: 0.0,
                p_c: f64::NAN,
                ord_link: None,
                categories: Vec::new(),
                cuts: Vec::new(),
                sigma2_u: 0.0,
                sigma2_u_se: 0.0,
            });
            self.last_regression = Some(fitted);
            return Ok(());
        }

        // --- RE branch (`xtprobit`, `xtlogit`, `xtcloglog`) ---
        let intmethod = match intmethod_raw {
            Some(ref m) => IntMethod::parse(m)?,
            None => IntMethod::Mvaghermite,
        };
        let panel_var = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let (offset_var, offset_is_log) = if let Some(ov) = exposure_raw {
            (Some(ov), true)
        } else if let Some(ov) = offset_raw {
            (Some(ov), false)
        } else {
            (None, false)
        };
        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights(cmd_name, false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, format!("{cmd_name} requires a dependent variable")));
        };
        let robust = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
        let init_ov = self.quadchk_init_override.take();

        let (
            depvar_col,
            depvar_name,
            term_names,
            terms,
            offset_col,
            sample_mask,
            res,
            n_clust_opt,
            clust_var_str,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let depvar_col = ds.column_index(depvar)?;
            let depvar_name = ds.variables[depvar_col].name.clone();
            let ivar_col = ds.column_index(&panel_var)?;
            let cvar_col = match &vce {
                VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let clust_var_str = match &vce {
                VceMode::Cluster(cv) => cv.clone(),
                _ => panel_var.clone(),
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
            let k_x = terms.len();
            let p = k_x + usize::from(!noconstant);

            let mut y = Vec::new();
            let mut x = Vec::new();
            let mut off = Vec::new();
            let mut panel_map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            let mut panel_row_map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            let mut sample_mask = vec![false; ds.row_count()];

            for &r in &row_indices {
                let cells = &ds.rows[r];
                let Some(yv) = cells[depvar_col].as_number() else {
                    continue;
                };
                let Some(pk) = PanelKey::from_cell(&cells[ivar_col]) else {
                    continue;
                };
                if let Some(cc) = cvar_col {
                    if PanelKey::from_cell(&cells[cc]).is_none() {
                        continue;
                    }
                }
                let ov = if let Some(oc) = offset_col {
                    let Some(rv) = cells[oc].as_number() else {
                        continue;
                    };
                    if offset_is_log {
                        if rv <= 0.0 {
                            continue;
                        }
                        rv.ln()
                    } else {
                        rv
                    }
                } else {
                    0.0
                };
                let mut xrow = Vec::with_capacity(p);
                let mut ok = true;
                for t in &terms {
                    match t.eval(cells) {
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
                if !noconstant {
                    xrow.push(1.0);
                }
                let idx = y.len();
                sample_mask[r] = true;
                y.push(yv != 0.0);
                x.push(xrow);
                off.push(ov);
                panel_map.entry(pk.clone()).or_default().push(idx);
                panel_row_map.entry(pk).or_default().push(r);
            }
            let (cluster_of_panel, n_clust_val) = if robust {
                Self::build_nested_panel_clusters(ds, &panel_row_map, cvar_col)?
            } else {
                (vec![0usize; panel_map.len()], 0)
            };
            let panels: Vec<Vec<usize>> = panel_map.into_values().collect();
            let n_clust = if robust { Some(n_clust_val) } else { None };
            let inp = ReBinaryInput {
                y,
                x,
                offset: off,
                panels,
                cluster_of_panel,
                link,
                intmethod,
                intpoints,
                init_override: init_ov,
                max_iter,
                robust,
                n_clust,
            };
            let res = fit_xt_re_binary(&inp, k_x)?;
            (depvar_col, depvar_name, term_names, terms, offset_col, sample_mask, res, n_clust, clust_var_str)
        };

        let k_x = terms.len();
        let p = k_x + usize::from(!noconstant);
        let q = p + 1;
        let mut full_names = Vec::with_capacity(q);
        for tn in &term_names {
            full_names.push(format!("{depvar_name}:{tn}"));
        }
        if !noconstant {
            full_names.push(format!("{depvar_name}:_cons"));
        }
        full_names.push("/:lnsig2u".to_string());

        let lns2 = res.theta[p];
        let se_lns2 = res.ses[p];
        let eff_level_re = level_opt.unwrap_or(self.level);
        let z_crit = crate::xt::gee_binary::inv_normal_cdf(0.5 + eff_level_re / 200.0);
        let lns_lo = lns2 - z_crit * se_lns2;
        let lns_hi = lns2 + z_crit * se_lns2;
        let sig_lo = (0.5 * lns_lo).exp();
        let sig_hi = (0.5 * lns_hi).exp();
        let denom = link.rho_denom();
        let rho_lo = lns_lo.exp() / (lns_lo.exp() + denom);
        let rho_hi = lns_hi.exp() / (lns_hi.exp() + denom);

        let title = match link {
            ReBinaryLink::Probit => "Random-effects probit regression",
            ReBinaryLink::Logit => "Random-effects logistic regression",
            ReBinaryLink::Cloglog => "Random-effects complementary log-log model",
        };
        if !quiet {
            if !nolog {
                for &(it, llv) in &res.iter_log {
                    println!("Iteration {it}:   Log likelihood = {llv:.4}");
                }
            }
            println!(
                "{title:<48}Number of obs     = {:>10}",
                coef_table::fmt_int_commas(res.n_obs)
            );
            println!(
                "{:<48}Number of groups  = {:>10}",
                format!("Group variable: {panel_var}"),
                coef_table::fmt_int_commas(res.n_groups)
            );
            println!("{:<48}Obs per group:", "Random effects u_i ~ Gaussian");
            println!(
                "{:<48}              min = {:>10}",
                "",
                coef_table::fmt_int_commas(res.g_min)
            );
            println!("{:<48}              avg = {:>10.1}", "", res.g_avg);
            println!(
                "{:<48}              max = {:>10}",
                "",
                coef_table::fmt_int_commas(res.g_max)
            );
            println!(
                "{:<48}Integration pts.  = {:>10}",
                format!("Integration method: {}", intmethod.as_str()),
                intpoints
            );
            println!(
                "{:<48}Wald chi2({})      = {:>10.2}",
                "", res.df_m, res.chi2
            );
            println!(
                "{:<48}Prob > chi2       = {:>10.4}",
                format!("Log likelihood = {:.4}", res.ll),
                res.p_val
            );
            let aux = [
                ("/lnsig2u", lns2, se_lns2, lns_lo, lns_hi),
                ("sigma_u", res.sigma_u, res.sigma_u_se, sig_lo, sig_hi),
                ("rho", res.rho, res.rho_se, rho_lo, rho_hi),
            ];
            let col_hdr = if show_or && link == ReBinaryLink::Logit {
                "Odds ratio"
            } else {
                "Coefficient"
            };
            print_xt_nl_coef_table(
                self.dataset.as_ref(),
                &depvar_name,
                &full_names,
                &res.theta,
                &res.ses,
                col_hdr,
                if robust { Some("Robust") } else { None },
                if robust { Some(clust_var_str.as_str()) } else { None },
                eff_level_re,
                show_or && link == ReBinaryLink::Logit,
                false,
                offset_var.as_deref(),
                false,
                &aux,
            );
            println!(
                "LR test of rho=0: chibar2(01) = {:.2}                    Prob >= chibar2 = {:.3}",
                res.chi2_c, res.p_c
            );
        }

        let beta = res.theta[..p].to_vec();
        let vcov_beta: Vec<Vec<f64>> = (0..p).map(|i| res.vcov[i][..p].to_vec()).collect();
        let kind = match link {
            ReBinaryLink::Probit => ModelKind::Probit,
            ReBinaryLink::Logit => ModelKind::Logit,
            ReBinaryLink::Cloglog => ModelKind::Cloglog,
        };
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        extra_e.insert("model".to_string(), Cell::String("re".to_string()));
        extra_e.insert("ivar".to_string(), Cell::String(panel_var.clone()));
        extra_e.insert("distrib".to_string(), Cell::String("Gaussian".to_string()));
        extra_e.insert("intmethod".to_string(), Cell::String(intmethod.as_str().to_string()));
        extra_e.insert("n_quad".to_string(), Cell::Number(intpoints as f64));
        extra_e.insert("k_aux".to_string(), Cell::Number(1.0));
        extra_e.insert("N_g".to_string(), Cell::Number(res.n_groups as f64));
        extra_e.insert("g_min".to_string(), Cell::Number(res.g_min as f64));
        extra_e.insert("g_avg".to_string(), Cell::Number(res.g_avg));
        extra_e.insert("g_max".to_string(), Cell::Number(res.g_max as f64));
        extra_e.insert("ll".to_string(), Cell::Number(res.ll));
        extra_e.insert("ll_0".to_string(), Cell::Number(res.ll_0));
        extra_e.insert("ll_c".to_string(), Cell::Number(res.ll_c));
        extra_e.insert("chi2".to_string(), Cell::Number(res.chi2));
        extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        extra_e.insert("chi2_c".to_string(), Cell::Number(res.chi2_c));
        extra_e.insert("chi2_ct".to_string(), Cell::String("LR".to_string()));
        extra_e.insert("p".to_string(), Cell::Number(res.p_val));
        extra_e.insert("sigma_u".to_string(), Cell::Number(res.sigma_u));
        extra_e.insert("rho".to_string(), Cell::Number(res.rho));
        extra_e.insert("converged".to_string(), Cell::Number(if res.converged { 1.0 } else { 0.0 }));
        extra_e.insert("ic".to_string(), Cell::Number(res.n_iter as f64));
        extra_e.insert("rank".to_string(), Cell::Number(q as f64));
        if let Some(nc) = n_clust_opt {
            extra_e.insert("N_clust".to_string(), Cell::Number(nc as f64));
            extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            extra_e.insert("clustvar".to_string(), Cell::String(clust_var_str.clone()));
            extra_e.insert(
                "vce".to_string(),
                Cell::String(if matches!(vce, VceMode::Cluster(_)) { "cluster" } else { "robust" }.to_string()),
            );
        }

        let fitted = FittedRegression {
            kind,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names.clone(),
            terms: terms.clone(),
            coefs: res.theta.clone(),
            ses: res.ses.clone(),
            vcov: res.vcov.clone(),
            noconstant,
            sample_mask: sample_mask.clone(),
            n_obs: res.n_obs,
            df_m: res.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: res.sigma_u,
            f_stat: None,
            ll: Some(res.ll),
            ll_0: Some(res.ll_0),
            chi2: Some(res.chi2),
            r2_p: None,
            rank: q,
            vce: vce.clone(),
            n_clust: n_clust_opt,
            offset_col,
            offset_is_log,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };
        let (b_mat, v_mat) = build_b_v_mats(&full_names, &res.theta, &res.vcov);
        let (_, vmb_mat) = build_b_v_mats(&full_names, &res.theta, &res.v_modelbased);
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("{cmd_name} {rest}")));
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("V_modelbased".to_string(), vmb_mat);
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_re));
        self.r_matrices.insert(
            "table".to_string(),
            build_r_table_raw(&full_names, &res.theta, &res.ses, eff_level_re, false),
        );
        self.e_sample = Some(sample_mask.clone());

        let qspec_names: Vec<String> = full_names
            .iter()
            .map(|nm| {
                if nm == "/:lnsig2u" {
                    "/lnsig2u".to_string()
                } else {
                    nm.clone()
                }
            })
            .collect();
        self.clear_xt_est_state();
        self.last_quadchk = Some(QuadchkSpec {
            cmd: cmd_name.to_string(),
            depvar: depvar_name.clone(),
            rhs_tokens: rhs_tokens.to_vec(),
            panel_var: panel_var.clone(),
            time_var: self.resolve_xt_time_var(None),
            mask: sample_mask.clone(),
            offset_var: offset_var.clone(),
            offset_is_log,
            noconstant,
            intmethod,
            intpoints,
            vce,
            extra_opts: HashMap::new(),
            orig_ll: res.ll,
            orig_param_names: qspec_names,
            orig_coefs: res.theta.clone(),
            orig_raw_theta: res.theta.clone(),
        });
        self.last_xt_nonlinear = Some(XtNonlinearMeta {
            cmd: cmd_name.to_string(),
            cmd2: None,
            model: "re".to_string(),
            depvar: depvar_name,
            ivar: panel_var,
            tvar: self.resolve_xt_time_var(None),
            term_names,
            terms,
            noconstant,
            offset_col,
            offset_is_log,
            offset_name: offset_var,
            beta,
            vcov_beta,
            full_param_names: full_names,
            full_coefs: res.theta,
            full_ses: res.ses,
            full_vcov: res.vcov,
            sample_mask,
            n_obs: res.n_obs,
            n_groups: res.n_groups,
            g_min: res.g_min,
            g_avg: res.g_avg,
            g_max: res.g_max,
            chi2: res.chi2,
            df_m: res.df_m,
            p_val: res.p_val,
            gee_family: None,
            gee_link: None,
            gee_corr: None,
            corr_mat: Vec::new(),
            alpha: 0.0,
            phi: 1.0,
            nmp: false,
            vcetype: if robust { "Robust".to_string() } else { String::new() },
            clustvar: if robust { Some(clust_var_str) } else { None },
            df_pear: 0,
            pearson_chi2: 0.0,
            deviance: 0.0,
            dispers: 0.0,
            chi2_dis: 0.0,
            bin_link: Some(link),
            intmethod,
            n_quad: intpoints,
            lnsig2u: lns2,
            lnsig2u_se: se_lns2,
            sigma_u: res.sigma_u,
            sigma_u_se: res.sigma_u_se,
            rho: res.rho,
            rho_se: res.rho_se,
            ll: res.ll,
            ll_c: res.ll_c,
            chi2_c: res.chi2_c,
            p_c: res.p_c,
            ord_link: None,
            categories: Vec::new(),
            cuts: Vec::new(),
            sigma2_u: res.sigma_u * res.sigma_u,
            sigma2_u_se: 0.0,
        });
        self.last_regression = Some(fitted);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 4. xtologit / xtoprobit (RE ordered logit/probit)
    // -----------------------------------------------------------------------
    pub(in crate::interpreter) fn exec_xtologit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_xt_ordered_dispatch("xtologit", OrderedLink::Logit, rest, quiet)
    }

    pub(in crate::interpreter) fn exec_xtoprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_xt_ordered_dispatch("xtoprobit", OrderedLink::Probit, rest, quiet)
    }

    fn exec_xt_ordered_dispatch(
        &mut self,
        cmd_name: &str,
        link: OrderedLink,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse(cmd_name, options);
        let nolog = opts.flag(&["nolog"]);
        let _log = opts.flag(&["log"]);
        let show_or = opts.flag(&["or"]);
        let ivar_opt = opts.value(&["i"]);
        let offset_raw = opts.value(&["offset", "off"]);
        let intmethod_raw = opts.value(&["intmethod", "intm"]);
        let intpoints_raw = opts.value(&["intpoints", "intp"]);
        let intpoints = intpoints_raw
            .as_deref()
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(12);
        let iter_raw = opts.value(&["iterate", "iter"]);
        let max_iter = iter_raw
            .as_deref()
            .and_then(|s| s.parse::<usize>().ok())
            .unwrap_or(100);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["coef"]);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        opts.accept_value(&["tolerance", "tol"]);
        opts.finish()?;

        let (main_no_w, w) = split_weight_clause(main)?;
        super::check_xt_weights(cmd_name, false, &w)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);

        // Replay (`xtologit, or` / `xtoprobit`)
        if tokens.is_empty() {
            let active_cmd2 = self
                .e_results
                .get("cmd2")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            let meta = self
                .last_xt_nonlinear
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if active_cmd2 != cmd_name || meta.cmd2.as_deref() != Some(cmd_name) {
                return Err(rc_err(301, "last estimates not found"));
            }
            if ivar_opt.is_some()
                || offset_raw.is_some()
                || intmethod_raw.is_some()
                || intpoints_raw.is_some()
                || iter_raw.is_some()
                || matches!(vce, VceMode::Robust | VceMode::Cluster(_))
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let eff_level_ord = level_opt.unwrap_or(self.level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level_ord));
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_raw(&meta.full_param_names, &meta.full_coefs, &meta.full_ses, eff_level_ord, show_or),
            );
            if !quiet {
                self.print_xt_ordered_output(&meta, show_or, eff_level_ord);
            }
            return Ok(());
        }

        let intmethod = match intmethod_raw {
            Some(ref m) => IntMethod::parse(m)?,
            None => IntMethod::Mvaghermite,
        };
        let panel_var = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let robust = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
        let init_ov = self.quadchk_init_override.take();
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, format!("{cmd_name} requires a dependent variable")));
        };

        let (
            depvar_col,
            depvar_name,
            term_names,
            terms,
            offset_col,
            sample_mask,
            res,
            n_clust_opt,
            clust_var_str,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let depvar_col = ds.column_index(depvar)?;
            let depvar_name = ds.variables[depvar_col].name.clone();
            let ivar_col = ds.column_index(&panel_var)?;
            let cvar_col = match &vce {
                VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let clust_var_str = match &vce {
                VceMode::Cluster(cv) => cv.clone(),
                _ => panel_var.clone(),
            };
            let offset_col = match &offset_raw {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &row_indices)?;
            let k_x = terms.len();

            let mut raw_y = Vec::new();
            let mut x = Vec::new();
            let mut off = Vec::new();
            let mut panel_map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            let mut panel_row_map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            let mut sample_mask = vec![false; ds.row_count()];

            for &r in &row_indices {
                let cells = &ds.rows[r];
                let Some(yv) = cells[depvar_col].as_number() else {
                    continue;
                };
                let Some(pk) = PanelKey::from_cell(&cells[ivar_col]) else {
                    continue;
                };
                if let Some(cc) = cvar_col {
                    if PanelKey::from_cell(&cells[cc]).is_none() {
                        continue;
                    }
                }
                let ov = if let Some(oc) = offset_col {
                    let Some(rv) = cells[oc].as_number() else {
                        continue;
                    };
                    rv
                } else {
                    0.0
                };
                let mut xrow = Vec::with_capacity(k_x);
                let mut ok = true;
                for t in &terms {
                    match t.eval(cells) {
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
                let idx = raw_y.len();
                sample_mask[r] = true;
                raw_y.push(yv);
                x.push(xrow);
                off.push(ov);
                panel_map.entry(pk.clone()).or_default().push(idx);
                panel_row_map.entry(pk).or_default().push(r);
            }
            let mut sorted_y = raw_y.clone();
            sorted_y.sort_by(|a, b| a.total_cmp(b));
            let mut categories: Vec<f64> = Vec::new();
            for v in sorted_y {
                if categories.is_empty() || (v - *categories.last().unwrap()).abs() > 1e-9 {
                    categories.push(v);
                }
            }
            let y_idx: Vec<usize> = raw_y
                .iter()
                .map(|&v| {
                    categories
                        .iter()
                        .position(|&c| (c - v).abs() < 1e-9)
                        .unwrap_or(0)
                })
                .collect();
            let (cluster_of_panel, n_clust_val) = if robust {
                Self::build_nested_panel_clusters(ds, &panel_row_map, cvar_col)?
            } else {
                (vec![0usize; panel_map.len()], 0)
            };
            let panels: Vec<Vec<usize>> = panel_map.into_values().collect();
            let n_clust = if robust { Some(n_clust_val) } else { None };
            let inp = ReOrderedInput {
                y_idx,
                categories,
                x,
                offset: off,
                panels,
                cluster_of_panel,
                link,
                intmethod,
                intpoints,
                init_override: init_ov,
                max_iter,
                robust,
                n_clust,
            };
            let res = fit_xt_re_ordered(&inp)?;
            (depvar_col, depvar_name, term_names, terms, offset_col, sample_mask, res, n_clust, clust_var_str)
        };

        let k_x = terms.len();
        let n_cats = res.categories.len();
        let n_cuts = n_cats - 1;
        let q = k_x + n_cuts + 1;
        let mut full_names = Vec::with_capacity(q);
        for tn in &term_names {
            full_names.push(format!("{depvar_name}:{tn}"));
        }
        for j in 0..n_cuts {
            full_names.push(format!("/:cut{}", j + 1));
        }
        full_names.push(format!("/:var(_cons[{panel_var}])"));

        let beta = res.coefs[..k_x].to_vec();
        let cuts = res.coefs[k_x..k_x + n_cuts].to_vec();
        let vcov_beta: Vec<Vec<f64>> = (0..k_x).map(|i| res.vcov[i][..k_x].to_vec()).collect();

        let meta = XtNonlinearMeta {
            cmd: "meglm".to_string(),
            cmd2: Some(cmd_name.to_string()),
            model: "re".to_string(),
            depvar: depvar_name.clone(),
            ivar: panel_var.clone(),
            tvar: None,
            term_names,
            terms,
            noconstant: true,
            offset_col,
            offset_is_log: false,
            offset_name: offset_raw,
            beta,
            vcov_beta,
            full_param_names: full_names.clone(),
            full_coefs: res.coefs.clone(),
            full_ses: res.ses.clone(),
            full_vcov: res.vcov.clone(),
            sample_mask: sample_mask.clone(),
            n_obs: res.n_obs,
            n_groups: res.n_groups,
            g_min: res.g_min,
            g_avg: res.g_avg,
            g_max: res.g_max,
            chi2: res.chi2,
            df_m: res.df_m,
            p_val: res.p_val,
            gee_family: None,
            gee_link: None,
            gee_corr: None,
            corr_mat: Vec::new(),
            alpha: 0.0,
            phi: 1.0,
            nmp: false,
            vcetype: if robust { "Robust".to_string() } else { String::new() },
            clustvar: if robust { Some(clust_var_str.clone()) } else { None },
            df_pear: 0,
            pearson_chi2: 0.0,
            deviance: 0.0,
            dispers: 0.0,
            chi2_dis: 0.0,
            bin_link: None,
            intmethod,
            n_quad: intpoints,
            lnsig2u: res.lnsig2u,
            lnsig2u_se: res.lnsig2u_se,
            sigma_u: res.sigma_u,
            sigma_u_se: 0.0,
            rho: 0.0,
            rho_se: 0.0,
            ll: res.ll,
            ll_c: res.ll_c,
            chi2_c: res.chi2_c,
            p_c: res.p_c,
            ord_link: Some(link),
            categories: res.categories.clone(),
            cuts,
            sigma2_u: res.sigma2_u,
            sigma2_u_se: res.sigma2_u_se,
        };

        let kind = match link {
            OrderedLink::Logit => ModelKind::Ologit,
            OrderedLink::Probit => ModelKind::Oprobit,
        };
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("meglm".to_string()));
        extra_e.insert("cmd2".to_string(), Cell::String(cmd_name.to_string()));
        extra_e.insert("ivar".to_string(), Cell::String(panel_var.clone()));
        extra_e.insert("distrib".to_string(), Cell::String("Gaussian".to_string()));
        extra_e.insert("intmethod".to_string(), Cell::String(intmethod.as_str().to_string()));
        extra_e.insert("n_quad".to_string(), Cell::Number(intpoints as f64));
        extra_e.insert("k_cat".to_string(), Cell::Number(n_cats as f64));
        extra_e.insert("k_aux".to_string(), Cell::Number(n_cats as f64));
        extra_e.insert("N_g".to_string(), Cell::Number(res.n_groups as f64));
        extra_e.insert("g_min".to_string(), Cell::Number(res.g_min as f64));
        extra_e.insert("g_avg".to_string(), Cell::Number(res.g_avg));
        extra_e.insert("g_max".to_string(), Cell::Number(res.g_max as f64));
        extra_e.insert("ll".to_string(), Cell::Number(res.ll));
        extra_e.insert("ll_0".to_string(), Cell::Number(res.ll_0));
        extra_e.insert("ll_c".to_string(), Cell::Number(res.ll_c));
        extra_e.insert("chi2".to_string(), Cell::Number(res.chi2));
        extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        extra_e.insert("chi2_c".to_string(), Cell::Number(res.chi2_c));
        extra_e.insert("p".to_string(), Cell::Number(res.p_val));
        extra_e.insert("sigma_u".to_string(), Cell::Number(res.sigma_u));
        extra_e.insert("converged".to_string(), Cell::Number(if res.converged { 1.0 } else { 0.0 }));
        extra_e.insert("rank".to_string(), Cell::Number(q as f64));
        if let Some(nc) = n_clust_opt {
            extra_e.insert("N_clust".to_string(), Cell::Number(nc as f64));
            extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            extra_e.insert("clustvar".to_string(), Cell::String(clust_var_str));
            extra_e.insert(
                "vce".to_string(),
                Cell::String(if matches!(vce, VceMode::Cluster(_)) { "cluster" } else { "robust" }.to_string()),
            );
        }

        let fitted = FittedRegression {
            kind,
            depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: full_names.clone(),
            terms: meta.terms.clone(),
            coefs: res.coefs.clone(),
            ses: res.ses.clone(),
            vcov: res.vcov.clone(),
            noconstant: true,
            sample_mask: sample_mask.clone(),
            n_obs: res.n_obs,
            df_m: res.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: res.sigma_u,
            f_stat: None,
            ll: Some(res.ll),
            ll_0: Some(res.ll_0),
            chi2: Some(res.chi2),
            r2_p: None,
            rank: q,
            vce: vce.clone(),
            n_clust: n_clust_opt,
            offset_col,
            offset_is_log: false,
            categories: res.categories.clone(),
            base_outcome: None,
            extra_e,
        };
        let (b_mat, v_mat) = build_b_v_mats(&full_names, &res.coefs, &res.vcov);
        let (_, vmb_mat) = build_b_v_mats(&full_names, &res.coefs, &res.v_modelbased);
        let cat_mat = StataMatrix::new(1, n_cats, res.categories.clone());
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("{cmd_name} {rest}")));
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("V_modelbased".to_string(), vmb_mat);
        self.e_matrices.insert("cat".to_string(), cat_mat);
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        let eff_level_ord = level_opt.unwrap_or(self.level);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_ord));
        self.r_matrices.insert(
            "table".to_string(),
            build_r_table_raw(&full_names, &res.coefs, &res.ses, eff_level_ord, show_or),
        );
        self.e_sample = Some(sample_mask.clone());
        self.clear_xt_est_state();
        self.last_quadchk = Some(QuadchkSpec {
            cmd: cmd_name.to_string(),
            depvar: depvar_name,
            rhs_tokens: rhs_tokens.to_vec(),
            panel_var,
            time_var: None,
            mask: sample_mask,
            offset_var: meta.offset_name.clone(),
            offset_is_log: false,
            noconstant: true,
            intmethod,
            intpoints,
            vce,
            extra_opts: HashMap::new(),
            orig_ll: res.ll,
            orig_param_names: full_names,
            orig_coefs: res.coefs,
            orig_raw_theta: res.raw_theta,
        });
        self.last_xt_nonlinear = Some(meta.clone());
        self.last_regression = Some(fitted);
        if !quiet {
            if !nolog {
                for &(it, llv) in &res.iter_log {
                    println!("Iteration {it}:   Log likelihood = {llv:.4}");
                }
            }
            self.print_xt_ordered_output(&meta, show_or, eff_level_ord);
        }
        Ok(())
    }

    fn print_xt_ordered_output(&self, meta: &XtNonlinearMeta, show_or: bool, level: f64) {
        let is_logit = meta.ord_link == Some(OrderedLink::Logit);
        let title = if is_logit {
            "Random-effects ordered logistic regression"
        } else {
            "Random-effects ordered probit regression"
        };
        println!(
            "{title:<48}Number of obs     = {:>10}",
            coef_table::fmt_int_commas(meta.n_obs)
        );
        println!(
            "{:<48}Number of groups  = {:>10}",
            format!("Group variable: {}", meta.ivar),
            coef_table::fmt_int_commas(meta.n_groups)
        );
        println!("{:<48}Obs per group:", "Random effects u_i ~ Gaussian");
        println!(
            "{:<48}              min = {:>10}",
            "",
            coef_table::fmt_int_commas(meta.g_min)
        );
        println!("{:<48}              avg = {:>10.1}", "", meta.g_avg);
        println!(
            "{:<48}              max = {:>10}",
            "",
            coef_table::fmt_int_commas(meta.g_max)
        );
        println!(
            "{:<48}Integration pts.  = {:>10}",
            format!("Integration method: {}", meta.intmethod.as_str()),
            meta.n_quad
        );
        println!(
            "{:<48}Wald chi2({})      = {:>10.2}",
            "", meta.df_m, meta.chi2
        );
        println!(
            "{:<48}Prob > chi2       = {:>10.4}",
            format!("Log likelihood = {:.4}", meta.ll),
            meta.p_val
        );

        let z_crit = crate::xt::gee_binary::inv_normal_cdf(0.5 + level / 200.0);
        let k_x = meta.terms.len();
        let n_cuts = meta.cuts.len();
        let mut aux_labels: Vec<String> = (1..=n_cuts).map(|j| format!("/cut{j}")).collect();
        aux_labels.push("/sigma2_u".to_string());
        let mut aux_rows: Vec<(&str, f64, f64, f64, f64)> = Vec::with_capacity(n_cuts + 1);
        for j in 0..n_cuts {
            let est = meta.full_coefs[k_x + j];
            let se = meta.full_ses[k_x + j];
            aux_rows.push((&aux_labels[j], est, se, est - z_crit * se, est + z_crit * se));
        }
        let s2_lo = (meta.lnsig2u - z_crit * meta.lnsig2u_se).exp();
        let s2_hi = (meta.lnsig2u + z_crit * meta.lnsig2u_se).exp();
        aux_rows.push((
            &aux_labels[n_cuts],
            meta.sigma2_u,
            meta.sigma2_u_se,
            s2_lo,
            s2_hi,
        ));
        print_xt_nl_coef_table(
            self.dataset.as_ref(),
            &meta.depvar,
            &meta.full_param_names,
            &meta.full_coefs,
            &meta.full_ses,
            if show_or && is_logit {
                "Odds ratio"
            } else {
                "Coefficient"
            },
            if meta.vcetype.is_empty() {
                None
            } else {
                Some(meta.vcetype.as_str())
            },
            if meta.vcetype.is_empty() {
                None
            } else {
                meta.clustvar.as_deref().or_else(|| {
                    self.e_results.get("clustvar").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                })
            },
            level,
            show_or && is_logit,
            false,
            meta.offset_name.as_deref(),
            false,
            &aux_rows,
        );
        let base_lbl = if is_logit { "ologit" } else { "oprobit" };
        println!(
            "LR test vs. {base_lbl} model: chibar2(01) = {:.2}              Prob >= chibar2 = {:.4}",
            meta.chi2_c, meta.p_c
        );
    }

    // -----------------------------------------------------------------------
    // 5. Postestimation `predict` hook for Wave 5A nonlinear XT commands
    // -----------------------------------------------------------------------
    pub(in crate::interpreter) fn exec_xt_nonlinear_predict(
        &mut self,
        rest: &str,
    ) -> Result<bool, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let cmd2 = self
            .e_results
            .get("cmd2")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let is_nl = matches!(
            cmd.as_str(),
            "xtgee" | "xtprobit" | "xtcloglog" | "xtlogit"
        ) || (cmd == "clogit" && cmd2 == "xtlogit")
            || (cmd == "meglm" && matches!(cmd2.as_str(), "xtologit" | "xtoprobit"));
        if !is_nl {
            return Ok(false);
        }
        let Some(meta) = self.last_xt_nonlinear.clone() else {
            return Ok(false);
        };

        let (main, options) = split_comma(rest.trim());
        let (var_s, qualifiers) = split_qualifiers(main)?;
        let (vtype, name_toks) = super::parse_xt_predict_vars(&var_s)?;

        let mut stat: Option<String> = None;
        let mut nooffset = false;
        let mut pr_args: Option<String> = None;
        let mut outcome_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "nooffset" || low == "nooff" {
                nooffset = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["pr"]) {
                stat = Some("pr_arg".to_string());
                pr_args = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["outcome", "out"]) {
                outcome_opt = Some(inner);
            } else if matches!(
                low.as_str(),
                "mu" | "rate" | "xb" | "stdp" | "score" | "pr" | "pu0" | "pc1"
            ) {
                stat = Some(low);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let n = ds.row_count();

        let ord_pr_multi = meta.ord_link.is_some()
            && matches!(stat.as_deref(), Some("pr") | Some("pu0"))
            && outcome_opt.is_none();
        if !ord_pr_multi && name_toks.len() > 1 {
            return Err(rc_err(103, "too many variables specified"));
        }
        if ord_pr_multi && !(name_toks.len() == 1 && name_toks[0].ends_with('*')) {
            let kc = meta.categories.len();
            if name_toks.len() > 1 && name_toks.len() < kc {
                return Err(rc_err(102, "too few variables specified"));
            }
            if name_toks.len() > kc {
                return Err(rc_err(103, "too many variables specified"));
            }
        }
        let eval_row_x = |row: usize| -> Option<Vec<f64>> {
            let cells = &ds.rows[row];
            let mut x = Vec::with_capacity(meta.terms.len() + usize::from(!meta.noconstant));
            for t in &meta.terms {
                x.push(t.eval(cells)?);
            }
            if !meta.noconstant {
                x.push(1.0);
            }
            Some(x)
        };
        let eval_row_off = |row: usize, include_off: bool| -> Option<f64> {
            if !include_off {
                return Some(0.0);
            }
            let Some(oc) = meta.offset_col else {
                return Some(0.0);
            };
            let v = ds.rows[row][oc].as_number()?;
            if meta.offset_is_log {
                if v <= 0.0 {
                    None
                } else {
                    Some(v.ln())
                }
            } else {
                Some(v)
            }
        };
        let eval_xb = |row: usize, include_off: bool| -> Option<f64> {
            let x = eval_row_x(row)?;
            let off = eval_row_off(row, include_off)?;
            let mut s = off;
            for (xj, &bj) in x.iter().zip(meta.beta.iter()) {
                s += xj * bj;
            }
            Some(s)
        };
        let eval_stdp = |row: usize| -> Option<f64> {
            let x = eval_row_x(row)?;
            let p = x.len();
            let mut v = 0.0_f64;
            for a in 0..p {
                for b in 0..p {
                    v += x[a] * meta.vcov_beta[a][b] * x[b];
                }
            }
            Some(v.max(0.0).sqrt())
        };

        // --- Ordered RE (`xtologit`, `xtoprobit`) ---
        if let Some(olink) = meta.ord_link {
            let eff_stat = stat.as_deref().unwrap_or("xb");
            let k_cats = meta.categories.len();
            let n_cuts = meta.cuts.len();
            let new_cols: Vec<(String, Vec<Cell>)> = match eff_stat {
                "xb" => {
                    let vals = (0..n)
                        .map(|r| {
                            if mask[r] {
                                eval_xb(r, !nooffset).map(Cell::Number).unwrap_or(Cell::Missing)
                            } else {
                                Cell::Missing
                            }
                        })
                        .collect();
                    vec![(name_toks[0].clone(), vals)]
                }
                "stdp" => {
                    let vals = (0..n)
                        .map(|r| {
                            if mask[r] {
                                eval_stdp(r).map(Cell::Number).unwrap_or(Cell::Missing)
                            } else {
                                Cell::Missing
                            }
                        })
                        .collect();
                    vec![(name_toks[0].clone(), vals)]
                }
                "pr" | "pu0" => {
                    let use_gh = eff_stat == "pr";
                    let rule = gh_rule(meta.n_quad.max(12));
                    let sigu = meta.sigma2_u.max(0.0).sqrt();
                    let target_names: Vec<String> = if let Some(ref oc) = outcome_opt {
                        let _ = oc;
                        vec![name_toks[0].clone()]
                    } else if name_toks.len() == 1 && name_toks[0].ends_with('*') {
                        let stub = name_toks[0].trim_end_matches('*');
                        (1..=k_cats).map(|k| format!("{stub}{k}")).collect()
                    } else {
                        name_toks.clone()
                    };
                    if use_gh && !self.options.quiet {
                        println!("(using {} quadrature points)", meta.n_quad.max(12));
                    }
                    let target_cats: Vec<usize> = if let Some(ref oc) = outcome_opt {
                        vec![parse_outcome_spec(oc, &meta.categories)?]
                    } else if target_names.len() == 1 {
                        vec![0]
                    } else {
                        (0..target_names.len().min(k_cats)).collect()
                    };
                    let prob_cat = |xb: f64, c: usize| -> f64 {
                        let eval_u = |u: f64| -> f64 {
                            let lp = xb + u;
                            let hi = if c < n_cuts {
                                olink.cdf(meta.cuts[c] - lp)
                            } else {
                                1.0
                            };
                            let lo = if c > 0 {
                                olink.cdf(meta.cuts[c - 1] - lp)
                            } else {
                                0.0
                            };
                            (hi - lo).clamp(0.0, 1.0)
                        };
                        if !use_gh {
                            eval_u(0.0)
                        } else {
                            let mut s = 0.0_f64;
                            for k in 0..rule.z.len() {
                                s += rule.log_w[k].exp() * eval_u(sigu * rule.z[k]);
                            }
                            s
                        }
                    };
                    let mut out = Vec::with_capacity(target_cats.len());
                    for (idx, &c) in target_cats.iter().enumerate() {
                        let vals = (0..n)
                            .map(|r| {
                                if mask[r] {
                                    eval_xb(r, !nooffset)
                                        .map(|xb| Cell::Number(prob_cat(xb, c)))
                                        .unwrap_or(Cell::Missing)
                                } else {
                                    Cell::Missing
                                }
                            })
                            .collect();
                        out.push((target_names[idx].clone(), vals));
                    }
                    out
                }
                other => return Err(rc_err(198, format!("predict option {other} not implemented"))),
            };
            let ds_m = self.dataset.as_mut().unwrap();
            for (nm, _) in &new_cols {
                if ds_m.variable_index(nm).is_some() {
                    return Err(rc_err(110, format!("variable {nm} already defined")));
                }
            }
            for (nm, vals) in new_cols {
                ds_m.add_variable(nm, vtype, vals)?;
            }
            return Ok(true);
        }

        // --- FE Logit (`xtlogit, fe`) ---
        if cmd == "clogit" && cmd2 == "xtlogit" {
            let eff_stat = stat.as_deref().unwrap_or("pc1");
            let newvar = name_toks[0].clone();
            let vals: Vec<Cell> = match eff_stat {
                "xb" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_xb(r, !nooffset).map(Cell::Number).unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                "pu0" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_xb(r, !nooffset)
                                .map(|xb| Cell::Number(logistic(xb)))
                                .unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                "stdp" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_stdp(r).map(Cell::Number).unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                "pc1" => {
                    let gcol = ds.column_index(&meta.ivar)?;
                    let mut groups: HashMap<PanelKey, Vec<(usize, f64)>> = HashMap::new();
                    for r in 0..n {
                        if let (Some(pk), Some(xb)) =
                            (PanelKey::from_cell(&ds.rows[r][gcol]), eval_xb(r, !nooffset))
                        {
                            groups.entry(pk).or_default().push((r, xb));
                        }
                    }
                    let mut out = vec![Cell::Missing; n];
                    for entries in groups.values() {
                        let mx = entries
                            .iter()
                            .map(|(_, xb)| *xb)
                            .fold(f64::NEG_INFINITY, f64::max);
                        let den: f64 = entries.iter().map(|(_, xb)| (xb - mx).exp()).sum();
                        if den > 0.0 && den.is_finite() {
                            for &(r, xb) in entries {
                                if mask[r] {
                                    out[r] = Cell::Number((xb - mx).exp() / den);
                                }
                            }
                        }
                    }
                    out
                }
                "score" => {
                    let gcol = ds.column_index(&meta.ivar)?;
                    let dcol = ds.column_index(&meta.depvar)?;
                    let mut groups: HashMap<PanelKey, Vec<(usize, bool, f64)>> = HashMap::new();
                    for r in 0..n {
                        if !meta.sample_mask.is_empty() && !meta.sample_mask.get(r).copied().unwrap_or(false) {
                            continue;
                        }
                        if let (Some(pk), Some(yv), Some(xb)) = (
                            PanelKey::from_cell(&ds.rows[r][gcol]),
                            ds.rows[r][dcol].as_number(),
                            eval_xb(r, !nooffset),
                        ) {
                            groups.entry(pk).or_default().push((r, yv != 0.0, xb));
                        }
                    }
                    let mut out = vec![Cell::Missing; n];
                    for entries in groups.values() {
                        let ys: Vec<bool> = entries.iter().map(|&(_, y, _)| y).collect();
                        let es: Vec<f64> = entries.iter().map(|&(_, _, e)| e).collect();
                        let sc = clogit_cond_scores(&ys, &es);
                        for (loc, &(r, _, _)) in entries.iter().enumerate() {
                            out[r] = Cell::Number(sc[loc]);
                        }
                    }
                    out
                }
                other => return Err(rc_err(198, format!("predict option {other} not implemented"))),
            };
            let ds_m = self.dataset.as_mut().unwrap();
            if ds_m.variable_index(&newvar).is_some() {
                return Err(rc_err(110, format!("variable {newvar} already defined")));
            }
            ds_m.add_variable(newvar, vtype, vals)?;
            return Ok(true);
        }

        // --- RE Binary (`xtprobit`, `xtlogit`, `xtcloglog`, `model == "re"`) ---
        if let Some(blink) = meta.bin_link {
            let eff_stat = stat.as_deref().unwrap_or("xb");
            let newvar = name_toks[0].clone();
            let rule = gh_rule(meta.n_quad.max(12));
            let vals: Vec<Cell> = match eff_stat {
                "xb" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_xb(r, !nooffset).map(Cell::Number).unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                "pu0" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_xb(r, !nooffset)
                                .map(|xb| Cell::Number(blink.prob(xb)))
                                .unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                "pr" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_xb(r, !nooffset)
                                .map(|xb| {
                                    let mut s = 0.0_f64;
                                    for k in 0..rule.z.len() {
                                        s += rule.log_w[k].exp()
                                            * blink.prob(xb + meta.sigma_u * rule.z[k]);
                                    }
                                    Cell::Number(s)
                                })
                                .unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                "stdp" => (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_stdp(r).map(Cell::Number).unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect(),
                other => return Err(rc_err(198, format!("predict option {other} not implemented"))),
            };
            let ds_m = self.dataset.as_mut().unwrap();
            if ds_m.variable_index(&newvar).is_some() {
                return Err(rc_err(110, format!("variable {newvar} already defined")));
            }
            ds_m.add_variable(newvar, vtype, vals)?;
            return Ok(true);
        }

        // --- GEE / PA (`xtgee`, `xtprobit, pa`, `xtlogit, pa`, `xtcloglog, pa`) ---
        let fam = meta.gee_family.unwrap_or(GeeFamily::Gaussian);
        let link = meta.gee_link.unwrap_or(GeeLink::Identity);
        let eff_stat = stat.as_deref().unwrap_or("mu");
        let newvar = name_toks[0].clone();
        let vals: Vec<Cell> = match eff_stat {
            "xb" => (0..n)
                .map(|r| {
                    if mask[r] {
                        eval_xb(r, !nooffset).map(Cell::Number).unwrap_or(Cell::Missing)
                    } else {
                        Cell::Missing
                    }
                })
                .collect(),
            "mu" => (0..n)
                .map(|r| {
                    if mask[r] {
                        eval_xb(r, !nooffset)
                            .map(|eta| Cell::Number(link.inv_link(eta)))
                            .unwrap_or(Cell::Missing)
                    } else {
                        Cell::Missing
                    }
                })
                .collect(),
            "rate" => (0..n)
                .map(|r| {
                    if mask[r] {
                        eval_xb(r, false)
                            .map(|eta| Cell::Number(link.inv_link(eta)))
                            .unwrap_or(Cell::Missing)
                    } else {
                        Cell::Missing
                    }
                })
                .collect(),
            "stdp" => (0..n)
                .map(|r| {
                    if mask[r] {
                        eval_stdp(r).map(Cell::Number).unwrap_or(Cell::Missing)
                    } else {
                        Cell::Missing
                    }
                })
                .collect(),
            "score" => {
                let dcol = ds.column_index(&meta.depvar)?;
                (0..n)
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        let (Some(yv), Some(eta)) = (ds.rows[r][dcol].as_number(), eval_xb(r, !nooffset))
                        else {
                            return Cell::Missing;
                        };
                        let mu = link.inv_link(eta);
                        let dm = link.dmu_deta(eta, mu);
                        let var = match fam {
                            GeeFamily::Gaussian => 1.0,
                            GeeFamily::Binomial => (mu * (1.0 - mu)).max(1e-12),
                            GeeFamily::Poisson => mu.max(1e-12),
                            GeeFamily::Gamma => (mu * mu).max(1e-12),
                            GeeFamily::IGaussian => (mu * mu * mu).max(1e-12),
                            GeeFamily::NBinomial(k) => (mu + k * mu * mu).max(1e-12),
                        };
                        let y_eff = if fam == GeeFamily::Binomial {
                            if yv != 0.0 { 1.0 } else { 0.0 }
                        } else {
                            yv
                        };
                        Cell::Number((y_eff - mu) * dm / var)
                    })
                    .collect()
            }
            "pr_arg" => {
                if fam != GeeFamily::Poisson || link != GeeLink::Log {
                    return Err(rc_err(
                        198,
                        "pr() is only allowed after family(poisson) link(log)",
                    ));
                }
                let raw = pr_args.unwrap_or_default();
                let parts: Vec<&str> = raw.split(',').map(str::trim).collect();
                let parse_nonneg_int = |s: &str| -> Result<i64, String> {
                    if s.is_empty() || s == "." {
                        return Err(rc_err(198, format!("invalid pr({raw})")));
                    }
                    let v = s
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid pr({raw})")))?;
                    if !v.is_finite() || v < 0.0 || (v - v.round()).abs() > 1e-9 {
                        return Err(rc_err(
                            198,
                            "argument to pr() must be a nonnegative integer",
                        ));
                    }
                    Ok(v.round() as i64)
                };
                let (a, b_opt) = match parts.as_slice() {
                    [only] => {
                        let k = parse_nonneg_int(only)?;
                        (k, Some(k))
                    }
                    [lo, hi] => {
                        let k1 = parse_nonneg_int(lo)?;
                        let k2 = if *hi == "." || hi.is_empty() {
                            None
                        } else {
                            let hi_k = parse_nonneg_int(hi)?;
                            if hi_k < k1 {
                                return Err(rc_err(
                                    198,
                                    "upper bound of pr() must be >= lower bound",
                                ));
                            }
                            Some(hi_k)
                        };
                        (k1, k2)
                    }
                    _ => return Err(rc_err(198, format!("invalid pr({raw})"))),
                };
                let pois_range = |mu: f64| -> f64 {
                    if mu <= 0.0 || !mu.is_finite() {
                        return 0.0;
                    }
                    let pmf = |k: i64| -> f64 {
                        if k < 0 {
                            return 0.0;
                        }
                        let mut lg = 0.0;
                        for j in 2..=k {
                            lg += (j as f64).ln();
                        }
                        (-mu + (k as f64) * mu.ln() - lg).exp()
                    };
                    match b_opt {
                        Some(b) => {
                            let mut s = 0.0;
                            for k in a.max(0)..=b {
                                s += pmf(k);
                            }
                            s.clamp(0.0, 1.0)
                        }
                        None => {
                            let mut below = 0.0;
                            for k in 0..a.max(0) {
                                below += pmf(k);
                            }
                            (1.0 - below).clamp(0.0, 1.0)
                        }
                    }
                };
                (0..n)
                    .map(|r| {
                        if mask[r] {
                            eval_xb(r, !nooffset)
                                .map(|eta| Cell::Number(pois_range(link.inv_link(eta))))
                                .unwrap_or(Cell::Missing)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect()
            }
            other => return Err(rc_err(198, format!("predict option {other} not implemented"))),
        };
        let ds_m = self.dataset.as_mut().unwrap();
        if ds_m.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        ds_m.add_variable(newvar, vtype, vals)?;
        Ok(true)
    }

    // -----------------------------------------------------------------------
    // 6. Postestimation `margins` hook for Wave 5A nonlinear XT commands
    // -----------------------------------------------------------------------
    pub(in crate::interpreter) fn exec_xt_nonlinear_margins(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let cmd2 = self
            .e_results
            .get("cmd2")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_default();
        let is_nl = matches!(cmd.as_str(), "xtgee" | "xtprobit" | "xtcloglog" | "xtlogit")
            || (cmd == "clogit" && cmd2 == "xtlogit")
            || (cmd == "meglm" && matches!(cmd2.as_str(), "xtologit" | "xtoprobit"));
        if !is_nl {
            return Ok(false);
        }
        let Some(meta) = self.last_xt_nonlinear.clone() else {
            return Ok(false);
        };

        let (main_raw, options) = split_comma(rest.trim());
        let (main_s, qualifiers) = split_qualifiers(main_raw)?;
        let main_vars = split_names(main_s.trim());
        let opts = super::parse_xt_margins_opts(options, true, true)?;
        let eff_level = opts.level.unwrap_or(self.level);
        let dydx_raw = opts.dydx_raw;
        let predict_raw = opts.predict_raw;
        let at_clauses = opts.at_clauses;

        // Parse predict(...) statistic and optional outcome(...)
        let (pred_stat, pred_outcome) = if let Some(ref pr) = predict_raw {
            let mut st = "default".to_string();
            let mut oc: Option<String> = opts.outcome_raw.clone();
            for tok in split_option_tokens(pr) {
                let low = tok.to_ascii_lowercase();
                if let Some(inner) = parse_paren_option(&tok, &["outcome", "out"]) {
                    oc = Some(inner);
                } else {
                    st = low;
                }
            }
            (st, oc)
        } else {
            ("default".to_string(), opts.outcome_raw.clone())
        };

        // Check disallowed margins predict() options
        let disp_cmd = if !cmd2.is_empty() { cmd2.as_str() } else { cmd.as_str() };
        let is_fe_logit = (cmd == "clogit" && cmd2 == "xtlogit")
            || (meta.cmd == "xtlogit" && meta.model == "fe");
        if pred_stat == "stdp" || pred_stat == "score" {
            return Err(rc_err(
                198,
                format!("option predict({pred_stat}) not allowed with margins after {disp_cmd}"),
            ));
        }
        if is_fe_logit {
            if matches!(pred_stat.as_str(), "default" | "pc1") {
                return Err(rc_err(
                    198,
                    "option predict(pc1) not allowed with margins after xtlogit, fe; specify predict(pu0) or predict(xb)",
                ));
            }
            if !matches!(pred_stat.as_str(), "pu0" | "xb") {
                return Err(rc_err(
                    198,
                    format!("option predict({pred_stat}) not allowed with margins after xtlogit, fe"),
                ));
            }
        } else if meta.ord_link.is_some() || meta.model == "re" {
            if !matches!(pred_stat.as_str(), "default" | "pr" | "pu0" | "xb") {
                return Err(rc_err(
                    198,
                    format!("option predict({pred_stat}) not allowed with margins after {disp_cmd}"),
                ));
            }
        } else if !matches!(pred_stat.as_str(), "default" | "mu" | "rate" | "pr" | "xb") {
            return Err(rc_err(
                198,
                format!("option predict({pred_stat}) not allowed with margins after {disp_cmd}"),
            ));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let at_grid = super::expand_at_clauses(ds, &at_clauses)?;
        let rows = self.select_xt_margins_rows(ds, &qualifiers, &meta.sample_mask, opts.noesample)?;
        let n_obs = rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }

        let z_crit = crate::xt::gee_binary::inv_normal_cdf(0.5 + eff_level / 200.0);
        let rule = gh_rule(meta.n_quad.max(12));
        let atm_ctx = if opts.atmeans {
            Some(super::AtmeansCtx::build(ds, &meta.terms, &rows))
        } else {
            None
        };
        let off_mean = if opts.atmeans && !opts.nooffset && pred_stat != "rate" {
            meta.offset_col
                .map(|oc| {
                    let mut s = 0.0;
                    let mut c = 0usize;
                    for &r in &rows {
                        if let Some(ov) = ds.rows[r][oc].as_number() {
                            s += if meta.offset_is_log { ov.ln() } else { ov };
                            c += 1;
                        }
                    }
                    if c > 0 { s / (c as f64) } else { 0.0 }
                })
                .unwrap_or(0.0)
        } else {
            0.0
        };

        // --- Case A: Ordered RE (`xtologit`, `xtoprobit`) ---
        if let Some(olink) = meta.ord_link {
            let k_x = meta.terms.len();
            let n_cuts = meta.cuts.len();
            let n_cats = meta.categories.len();
            let use_gh = matches!(pred_stat.as_str(), "default" | "pr");
            let use_xb = pred_stat == "xb";

            // Build margin scenarios for each outcome, at() cell, & main var level
            let eval_ord_xb = |cuts: &[f64], sigu: f64, xb: f64, cat_idx: usize| -> f64 {
                if use_xb {
                    xb
                } else if use_gh {
                    let mut pr = 0.0_f64;
                    for q in 0..rule.z.len() {
                        let lp = xb + sigu * rule.z[q];
                        let hi = if cat_idx < n_cuts {
                            olink.cdf(cuts[cat_idx] - lp)
                        } else {
                            1.0
                        };
                        let lo = if cat_idx > 0 {
                            olink.cdf(cuts[cat_idx - 1] - lp)
                        } else {
                            0.0
                        };
                        pr += rule.log_w[q].exp() * (hi - lo);
                    }
                    pr
                } else {
                    let hi = if cat_idx < n_cuts {
                        olink.cdf(cuts[cat_idx] - xb)
                    } else {
                        1.0
                    };
                    let lo = if cat_idx > 0 {
                        olink.cdf(cuts[cat_idx - 1] - xb)
                    } else {
                        0.0
                    };
                    hi - lo
                }
            };
            let eval_mean = |theta: &[f64], ovs: &[(usize, f64)], cat_idx: usize| -> f64 {
                let beta = &theta[..k_x];
                let cuts = &theta[k_x..k_x + n_cuts];
                let sigu = theta[k_x + n_cuts].max(0.0).sqrt();
                if let Some(ref ctx) = atm_ctx {
                    let mut xb = off_mean;
                    for (j, t) in meta.terms.iter().enumerate() {
                        xb += ctx.eval_term(j, t, ovs) * beta[j];
                    }
                    return eval_ord_xb(cuts, sigu, xb, cat_idx);
                }
                let mut total = 0.0_f64;
                for &r in &rows {
                    let cells = &ds.rows[r];
                    let mut xb = 0.0_f64;
                    for (j, t) in meta.terms.iter().enumerate() {
                        let xv = super::eval_term_with_ovs(t, cells, ovs).unwrap_or(0.0);
                        xb += xv * beta[j];
                    }
                    if !opts.nooffset {
                        if let Some(oc) = meta.offset_col {
                            xb += cells[oc].as_number().unwrap_or(0.0);
                        }
                    }
                    total += eval_ord_xb(cuts, sigu, xb, cat_idx);
                }
                total / (n_obs as f64)
            };

            let cat_list: Vec<usize> = if use_xb {
                vec![0]
            } else if let Some(ref oc) = pred_outcome {
                vec![parse_outcome_spec(oc, &meta.categories)?]
            } else {
                (0..n_cats).collect()
            };

            let ml_cells = super::expand_marginlist_levels(ds, &main_vars, &rows)?;
            if let Some(ref dr) = dydx_raw {
                let req_vars = if dr.trim() == "*" || dr.trim().eq_ignore_ascii_case("_all") {
                    collect_model_base_vars(ds, &meta.term_names)
                } else {
                    split_names(dr)
                        .into_iter()
                        .map(|t| {
                            let mut s = t.as_str();
                            while let Some((pfx, rest)) = s.split_once('.') {
                                let p = pfx.to_ascii_lowercase();
                                if p == "i" || p == "c" || p == "o" || (p.starts_with("ib") && p[2..].chars().all(|ch| ch.is_ascii_digit())) {
                                    s = rest;
                                } else {
                                    break;
                                }
                            }
                            s.to_string()
                        })
                        .collect::<Vec<String>>()
                };
                let ctx_cells: Vec<(Vec<(usize, f64)>, String)> =
                    match (at_grid.is_empty(), ml_cells.is_empty()) {
                        (true, true) => vec![(Vec::new(), String::new())],
                        (false, true) => (0..at_grid.len())
                            .map(|si| {
                                let lbl = if at_grid.len() == 1 {
                                    String::new()
                                } else {
                                    format!("{}", si + 1)
                                };
                                (at_grid[si].0.clone(), lbl)
                            })
                            .collect(),
                        (true, false) => ml_cells.clone(),
                        (false, false) => {
                            let mut out = Vec::with_capacity(at_grid.len() * ml_cells.len());
                            for (si, (ov_a, _)) in at_grid.iter().enumerate() {
                                for (ov_m, lm) in &ml_cells {
                                    let mut ov = ov_a.clone();
                                    ov.extend_from_slice(ov_m);
                                    out.push((ov, format!("{}._at#{lm}", si + 1)));
                                }
                            }
                            out
                        }
                    };
                let pred_obs = |theta: &[f64], r: usize, ovs: &[(usize, f64)], ci: usize| -> f64 {
                    let cells = &ds.rows[r];
                    let mut xb = 0.0_f64;
                    for (j, t) in meta.terms.iter().enumerate() {
                        let xv = super::eval_term_with_ovs(t, cells, ovs).unwrap_or(0.0);
                        xb += xv * theta[j];
                    }
                    if !opts.nooffset {
                        if let Some(oc) = meta.offset_col {
                            xb += cells[oc].as_number().unwrap_or(0.0);
                        }
                    }
                    let cuts = &theta[k_x..k_x + n_cuts];
                    let sigu = theta[k_x + n_cuts].max(0.0).sqrt();
                    eval_ord_xb(cuts, sigu, xb, ci)
                };
                let pred_atm = |ctx: &super::AtmeansCtx, theta: &[f64], ovs: &[(usize, f64)], ci: usize| -> f64 {
                    let mut xb = off_mean;
                    for (j, t) in meta.terms.iter().enumerate() {
                        xb += ctx.eval_term(j, t, ovs) * theta[j];
                    }
                    let cuts = &theta[k_x..k_x + n_cuts];
                    let sigu = theta[k_x + n_cuts].max(0.0).sqrt();
                    eval_ord_xb(cuts, sigu, xb, ci)
                };
                let eval_me = |th: &[f64],
                               at_ovs: &[(usize, f64)],
                               vc: usize,
                               is_fac: bool,
                               base_lv: f64,
                               lv: f64,
                               ci: usize|
                 -> f64 {
                    if is_fac && (lv - base_lv).abs() < 1e-9 {
                        return 0.0;
                    }
                    if let Some(ref ctx) = atm_ctx {
                        if is_fac {
                            let mut ov1 = at_ovs.to_vec();
                            ov1.push((vc, lv));
                            let mut ov0 = at_ovs.to_vec();
                            ov0.push((vc, base_lv));
                            return pred_atm(ctx, th, &ov1, ci) - pred_atm(ctx, th, &ov0, ci);
                        }
                        let v0 = at_ovs
                            .iter()
                            .rev()
                            .find(|&&(c, _)| c == vc)
                            .map(|&(_, v)| v)
                            .unwrap_or_else(|| ctx.col_mean(vc));
                        let h = 1e-6 * (1.0 + v0.abs());
                        let mut ov_p = at_ovs.to_vec();
                        ov_p.push((vc, v0 + h));
                        let mut ov_m = at_ovs.to_vec();
                        ov_m.push((vc, v0 - h));
                        return (pred_atm(ctx, th, &ov_p, ci) - pred_atm(ctx, th, &ov_m, ci)) / (2.0 * h);
                    }
                    let mut sum = 0.0_f64;
                    for &r in &rows {
                        if is_fac {
                            let mut ov1 = at_ovs.to_vec();
                            ov1.push((vc, lv));
                            let mut ov0 = at_ovs.to_vec();
                            ov0.push((vc, base_lv));
                            sum += pred_obs(th, r, &ov1, ci) - pred_obs(th, r, &ov0, ci);
                        } else {
                            let v0 = at_ovs
                                .iter()
                                .rev()
                                .find(|&&(c, _)| c == vc)
                                .map(|&(_, v)| v)
                                .or_else(|| ds.rows[r][vc].as_number())
                                .unwrap_or(0.0);
                            let h = 1e-6 * (1.0 + v0.abs());
                            let mut ov_p = at_ovs.to_vec();
                            ov_p.push((vc, v0 + h));
                            let mut ov_m = at_ovs.to_vec();
                            ov_m.push((vc, v0 - h));
                            sum += (pred_obs(th, r, &ov_p, ci) - pred_obs(th, r, &ov_m, ci)) / (2.0 * h);
                        }
                    }
                    sum / (n_obs as f64)
                };

                let q_p = meta.full_coefs.len();
                let mut m_names: Vec<String> = Vec::new();
                let mut wrt_names: Vec<String> = Vec::new();
                let mut m_vals: Vec<f64> = Vec::new();
                let mut j_rows: Vec<Vec<f64>> = Vec::new();
                let mut has_factor = false;
                // (display name, column, is_factor, base, level)
                let mut specs: Vec<(String, usize, bool, f64, f64)> = Vec::new();
                for vn in &req_vars {
                    let vc = ds.column_index(vn)?;
                    if var_is_factor_in_model(&meta.term_names, vn) {
                        has_factor = true;
                        let (base, non_base) =
                            super::factor_levels_for_dydx(ds, vc, &rows, &meta.term_names, vn);
                        let mut lvls = vec![base];
                        lvls.extend(non_base);
                        lvls.sort_by(|a, b| a.total_cmp(b));
                        for &lv in &lvls {
                            let ls = if lv.fract() == 0.0 {
                                format!("{lv:.0}")
                            } else {
                                format!("{lv}")
                            };
                            let is_base = (lv - base).abs() < 1e-9;
                            let nm = if is_base {
                                format!("{ls}b.{vn}")
                            } else {
                                format!("{ls}.{vn}")
                            };
                            if !is_base {
                                wrt_names.push(nm.clone());
                            }
                            specs.push((nm, vc, true, base, lv));
                        }
                    } else {
                        wrt_names.push(vn.clone());
                        specs.push((vn.clone(), vc, false, 0.0, 0.0));
                    }
                }
                for &ci in &cat_list {
                    for (nm, vc, is_fac, base, lv) in &specs {
                        let is_base = *is_fac && (*lv - *base).abs() < 1e-9;
                        for (at_ovs, ctx_lbl) in &ctx_cells {
                            let mut col_nm = if ctx_lbl.is_empty() {
                                nm.clone()
                            } else {
                                format!("{ctx_lbl}#{nm}")
                            };
                            if cat_list.len() > 1 {
                                col_nm = format!("{}._predict#{col_nm}", ci + 1);
                            }
                            let val = eval_me(&meta.full_coefs, at_ovs, *vc, *is_fac, *base, *lv, ci);
                            let mut grad = vec![0.0_f64; q_p];
                            if !is_base && !opts.nose {
                                let mut th = meta.full_coefs.clone();
                                for j in 0..q_p {
                                    let h = 1e-6 * (1.0 + th[j].abs());
                                    let o = th[j];
                                    th[j] = o + h;
                                    let fp = eval_me(&th, at_ovs, *vc, *is_fac, *base, *lv, ci);
                                    let hm = if j == q_p - 1 && o - h <= 0.0 { o * 0.5 } else { h };
                                    th[j] = o - hm;
                                    let fm = eval_me(&th, at_ovs, *vc, *is_fac, *base, *lv, ci);
                                    th[j] = o;
                                    grad[j] = (fp - fm) / (h + hm);
                                }
                            }
                            m_names.push(col_nm);
                            m_vals.push(val);
                            j_rows.push(grad);
                        }
                    }
                }
                let m_len = m_vals.len();
                let (v_out, ses) = if opts.nose {
                    (vec![vec![0.0_f64; m_len]; m_len], vec![0.0_f64; m_len])
                } else {
                    let mut v_out = vec![vec![0.0_f64; m_len]; m_len];
                    for a in 0..m_len {
                        for b in 0..m_len {
                            let mut s = 0.0;
                            for i in 0..q_p {
                                for j in 0..q_p {
                                    s += j_rows[a][i] * meta.full_vcov[i][j] * j_rows[b][j];
                                }
                            }
                            v_out[a][b] = s;
                        }
                    }
                    let ses: Vec<f64> = (0..m_len).map(|i| v_out[i][i].max(0.0).sqrt()).collect();
                    (v_out, ses)
                };
                let expr = if use_xb {
                    "Linear prediction, predict(xb)".to_string()
                } else if use_gh {
                    "Marginal predicted probabilities, predict(pr)".to_string()
                } else {
                    "Predicted probabilities, predict(pu0)".to_string()
                };
                self.store_and_print_margins(
                    if atm_ctx.is_some() { "Conditional marginal effects" } else { "Average marginal effects" },
                    if meta.vcetype.is_empty() { "OIM" } else { &meta.vcetype },
                    &expr,
                    Some(&wrt_names.join(" ")),
                    n_obs,
                    &m_names,
                    &m_vals,
                    &ses,
                    &v_out,
                    z_crit,
                    eff_level,
                    has_factor,
                    opts.post,
                    quiet,
                );
                return Ok(true);
            }
            let level_specs: Vec<(String, Vec<(usize, f64)>)> = match (at_grid.is_empty(), ml_cells.is_empty()) {
                (true, true) => vec![("_cons".to_string(), Vec::new())],
                (true, false) => ml_cells.into_iter().map(|(ov, l)| (l, ov)).collect(),
                (false, true) => at_grid
                    .iter()
                    .enumerate()
                    .map(|(idx, (ov, _))| {
                        let lbl = if at_grid.len() == 1 {
                            "_cons".to_string()
                        } else {
                            format!("{}._at", idx + 1)
                        };
                        (lbl, ov.clone())
                    })
                    .collect(),
                (false, false) => {
                    let mut out = Vec::with_capacity(at_grid.len() * ml_cells.len());
                    for (idx, (ov_a, _)) in at_grid.iter().enumerate() {
                        for (ov_m, lm) in &ml_cells {
                            let mut ov = ov_a.clone();
                            ov.extend_from_slice(ov_m);
                            out.push((format!("{}._at#{lm}", idx + 1), ov));
                        }
                    }
                    out
                }
            };

            let q_p = meta.full_coefs.len();
            let mut m_names = Vec::new();
            let mut m_vals = Vec::new();
            let mut j_rows: Vec<Vec<f64>> = Vec::new();
            for &ci in &cat_list {
                for (lnm, ovs) in &level_specs {
                    let lbl = if cat_list.len() > 1 {
                        format!("{}._predict#{lnm}", ci + 1)
                    } else {
                        lnm.clone()
                    };
                    let val = eval_mean(&meta.full_coefs, ovs, ci);
                    let mut grad = vec![0.0_f64; q_p];
                    let mut th = meta.full_coefs.clone();
                    for j in 0..q_p {
                        let h = 1e-6 * (1.0 + th[j].abs());
                        let orig = th[j];
                        th[j] = orig + h;
                        let fp = eval_mean(&th, ovs, ci);
                        let hm = if j == q_p - 1 && orig - h <= 0.0 {
                            orig * 0.5
                        } else {
                            h
                        };
                        th[j] = orig - hm;
                        let fm = eval_mean(&th, ovs, ci);
                        th[j] = orig;
                        grad[j] = (fp - fm) / (h + hm);
                    }
                    m_names.push(lbl);
                    m_vals.push(val);
                    j_rows.push(grad);
                }
            }
            let m_len = m_vals.len();
            let (v_out, ses) = if opts.nose {
                (vec![vec![0.0_f64; m_len]; m_len], vec![0.0_f64; m_len])
            } else {
                let mut v_out = vec![vec![0.0_f64; m_len]; m_len];
                for a in 0..m_len {
                    for b in 0..m_len {
                        let mut s = 0.0;
                        for i in 0..q_p {
                            for j in 0..q_p {
                                s += j_rows[a][i] * meta.full_vcov[i][j] * j_rows[b][j];
                            }
                        }
                        v_out[a][b] = s;
                    }
                }
                let ses: Vec<f64> = (0..m_len).map(|i| v_out[i][i].max(0.0).sqrt()).collect();
                (v_out, ses)
            };
            self.store_and_print_margins(
                "Predictive margins",
                if meta.vcetype.is_empty() { "OIM" } else { &meta.vcetype },
                &if use_xb {
                    "Linear prediction, predict(xb)".to_string()
                } else if use_gh {
                    "Marginal predicted probabilities, predict(pr)".to_string()
                } else {
                    "Predicted probabilities, predict(pu0)".to_string()
                },
                None,
                n_obs,
                &m_names,
                &m_vals,
                &ses,
                &v_out,
                z_crit,
                eff_level,
                false,
                opts.post,
                quiet,
            );
            return Ok(true);
        }

        // --- Case B: GEE/PA & RE/FE Binary (`xtgee`, `xtprobit`, `xtcloglog`, `xtlogit`) ---
        let is_re = meta.model == "re";
        let full_dim = if is_re {
            meta.full_coefs.len()
        } else {
            meta.beta.len()
        };
        let eval_eta_pred = |theta: &[f64], eta: f64| -> f64 {
            let p = meta.beta.len();
            if pred_stat == "xb" {
                return eta;
            }
            if is_fe_logit || (is_re && pred_stat == "pu0") {
                return meta.bin_link.unwrap_or(ReBinaryLink::Logit).prob(eta);
            }
            if is_re {
                let blink = meta.bin_link.unwrap_or(ReBinaryLink::Logit);
                let sigu = (0.5 * theta[p]).exp();
                let mut s = 0.0;
                for q in 0..rule.z.len() {
                    s += rule.log_w[q].exp() * blink.prob(eta + sigu * rule.z[q]);
                }
                s
            } else {
                let link = meta.gee_link.unwrap_or(GeeLink::Identity);
                link.inv_link(eta)
            }
        };
        let eval_obs_pred = |theta: &[f64], r: usize, ovs: &[(usize, f64)]| -> f64 {
            let cells = &ds.rows[r];
            let p = meta.beta.len();
            let mut eta = 0.0_f64;
            for (j, t) in meta.terms.iter().enumerate() {
                let xv = super::eval_term_with_ovs(t, cells, ovs).unwrap_or(0.0);
                eta += xv * theta[j];
            }
            if !meta.noconstant {
                eta += theta[p - 1];
            }
            if !opts.nooffset {
                if let Some(oc) = meta.offset_col {
                    if pred_stat != "rate" {
                        if let Some(ov) = cells[oc].as_number() {
                            eta += if meta.offset_is_log { ov.ln() } else { ov };
                        }
                    }
                }
            }
            eval_eta_pred(theta, eta)
        };
        let eval_atmeans_pred = |ctx: &super::AtmeansCtx, theta: &[f64], ovs: &[(usize, f64)]| -> f64 {
            let p = meta.beta.len();
            let mut eta = off_mean;
            for (j, t) in meta.terms.iter().enumerate() {
                eta += ctx.eval_term(j, t, ovs) * theta[j];
            }
            if !meta.noconstant {
                eta += theta[p - 1];
            }
            eval_eta_pred(theta, eta)
        };

        let theta_base = if is_re {
            &meta.full_coefs
        } else {
            &meta.beta
        };
        let vcov_base = if is_re {
            &meta.full_vcov
        } else {
            &meta.vcov_beta
        };

        let expr_str = if pred_stat == "xb" {
            "Linear prediction, predict(xb)".to_string()
        } else if pred_stat == "pu0" {
            "Pr(y=1|u=0), predict(pu0)".to_string()
        } else if meta.gee_family == Some(GeeFamily::Binomial) || is_re {
            format!("Pr({} != 0), predict()", meta.depvar)
        } else {
            "Predicted mean, predict()".to_string()
        };
        let vce_lbl = if !meta.vcetype.is_empty() {
            meta.vcetype.as_str()
        } else if is_re {
            "OIM"
        } else {
            "Conventional"
        };

        let ml_cells = super::expand_marginlist_levels(ds, &main_vars, &rows)?;
        if let Some(ref dr) = dydx_raw {
            let req_vars = if dr.trim() == "*" || dr.trim().eq_ignore_ascii_case("_all") {
                collect_model_base_vars(ds, &meta.term_names)
            } else {
                split_names(dr)
            };
            let ctx_cells: Vec<(Vec<(usize, f64)>, String)> = match (at_grid.is_empty(), ml_cells.is_empty()) {
                (true, true) => vec![(Vec::new(), String::new())],
                (false, true) => (0..at_grid.len())
                    .map(|si| {
                        let lbl = if at_grid.len() == 1 {
                            String::new()
                        } else {
                            format!("{}", si + 1)
                        };
                        (at_grid[si].0.clone(), lbl)
                    })
                    .collect(),
                (true, false) => ml_cells.clone(),
                (false, false) => {
                    let mut out = Vec::with_capacity(at_grid.len() * ml_cells.len());
                    for (si, (ov_a, _)) in at_grid.iter().enumerate() {
                        for (ov_m, lm) in &ml_cells {
                            let mut ov = ov_a.clone();
                            ov.extend_from_slice(ov_m);
                            out.push((ov, format!("{}._at#{lm}", si + 1)));
                        }
                    }
                    out
                }
            };
            let mut m_names: Vec<String> = Vec::new();
            let mut wrt_names: Vec<String> = Vec::new();
            let mut m_vals: Vec<f64> = Vec::new();
            let mut j_rows: Vec<Vec<f64>> = Vec::new();
            let mut has_factor = false;

            let eval_me = |th: &[f64],
                           at_ovs: &[(usize, f64)],
                           vc: usize,
                           is_fac: bool,
                           base_lv: f64,
                           lv: f64|
             -> f64 {
                if is_fac && (lv - base_lv).abs() < 1e-9 {
                    return 0.0;
                }
                if let Some(ref ctx) = atm_ctx {
                    if is_fac {
                        let mut ov1 = at_ovs.to_vec();
                        ov1.push((vc, lv));
                        let mut ov0 = at_ovs.to_vec();
                        ov0.push((vc, base_lv));
                        return eval_atmeans_pred(ctx, th, &ov1) - eval_atmeans_pred(ctx, th, &ov0);
                    }
                    let v0 = at_ovs
                        .iter()
                        .rev()
                        .find(|&&(c, _)| c == vc)
                        .map(|&(_, v)| v)
                        .unwrap_or_else(|| ctx.col_mean(vc));
                    let h = 1e-6 * (1.0 + v0.abs());
                    let mut ov_p = at_ovs.to_vec();
                    ov_p.push((vc, v0 + h));
                    let mut ov_m = at_ovs.to_vec();
                    ov_m.push((vc, v0 - h));
                    return (eval_atmeans_pred(ctx, th, &ov_p) - eval_atmeans_pred(ctx, th, &ov_m)) / (2.0 * h);
                }
                let mut sum = 0.0_f64;
                for &r in &rows {
                    if is_fac {
                        let mut ov1 = at_ovs.to_vec();
                        ov1.push((vc, lv));
                        let mut ov0 = at_ovs.to_vec();
                        ov0.push((vc, base_lv));
                        let p1 = eval_obs_pred(th, r, &ov1);
                        let p0 = eval_obs_pred(th, r, &ov0);
                        sum += p1 - p0;
                    } else {
                        let v0 = at_ovs
                            .iter()
                            .rev()
                            .find(|&&(c, _)| c == vc)
                            .map(|&(_, v)| v)
                            .or_else(|| ds.rows[r][vc].as_number())
                            .unwrap_or(0.0);
                        let h = 1e-6 * (1.0 + v0.abs());
                        let mut ov_p = at_ovs.to_vec();
                        ov_p.push((vc, v0 + h));
                        let mut ov_m = at_ovs.to_vec();
                        ov_m.push((vc, v0 - h));
                        let pp = eval_obs_pred(th, r, &ov_p);
                        let pm = eval_obs_pred(th, r, &ov_m);
                        sum += (pp - pm) / (2.0 * h);
                    }
                }
                sum / (n_obs as f64)
            };

            for vn in &req_vars {
                let vc = ds.column_index(vn)?;
                if !meta.terms.iter().any(|t| term_uses_col(t, vc)) {
                    continue;
                }
                if var_is_factor_in_model(&meta.term_names, vn) {
                    has_factor = true;
                    let (base, non_base) =
                        super::factor_levels_for_dydx(ds, vc, &rows, &meta.term_names, vn);
                    let mut lvls = vec![base];
                    lvls.extend(non_base);
                    lvls.sort_by(|a, b| a.total_cmp(b));
                    for &lv in &lvls {
                        let ls = if lv.fract() == 0.0 {
                            format!("{lv:.0}")
                        } else {
                            format!("{lv}")
                        };
                        let is_base = (lv - base).abs() < 1e-9;
                        let base_nm = if is_base {
                            format!("{ls}b.{vn}")
                        } else {
                            format!("{ls}.{vn}")
                        };
                        if !is_base {
                            wrt_names.push(base_nm.clone());
                        }
                        for (at_ovs, ctx_lbl) in &ctx_cells {
                            let col_nm = if ctx_lbl.is_empty() {
                                base_nm.clone()
                            } else {
                                format!("{ctx_lbl}#{base_nm}")
                            };
                            let val = eval_me(theta_base, at_ovs, vc, true, base, lv);
                            let mut grad = vec![0.0_f64; full_dim];
                            if !is_base && !opts.nose {
                                let mut th = theta_base.to_vec();
                                for j in 0..full_dim {
                                    let h = 1e-6 * (1.0 + th[j].abs());
                                    let o = th[j];
                                    th[j] = o + h;
                                    let fp = eval_me(&th, at_ovs, vc, true, base, lv);
                                    th[j] = o - h;
                                    let fm = eval_me(&th, at_ovs, vc, true, base, lv);
                                    th[j] = o;
                                    grad[j] = (fp - fm) / (2.0 * h);
                                }
                            }
                            m_names.push(col_nm);
                            m_vals.push(val);
                            j_rows.push(grad);
                        }
                    }
                } else {
                    wrt_names.push(vn.clone());
                    for (at_ovs, ctx_lbl) in &ctx_cells {
                        let col_nm = if ctx_lbl.is_empty() {
                            vn.clone()
                        } else {
                            format!("{ctx_lbl}#{vn}")
                        };
                        let val = eval_me(theta_base, at_ovs, vc, false, 0.0, 0.0);
                        let mut grad = vec![0.0_f64; full_dim];
                        if !opts.nose {
                            let mut th = theta_base.to_vec();
                            for j in 0..full_dim {
                                let h = 1e-6 * (1.0 + th[j].abs());
                                let o = th[j];
                                th[j] = o + h;
                                let fp = eval_me(&th, at_ovs, vc, false, 0.0, 0.0);
                                th[j] = o - h;
                                let fm = eval_me(&th, at_ovs, vc, false, 0.0, 0.0);
                                th[j] = o;
                                grad[j] = (fp - fm) / (2.0 * h);
                            }
                        }
                        m_names.push(col_nm);
                        m_vals.push(val);
                        j_rows.push(grad);
                    }
                }
            }
            let m_len = m_vals.len();
            let (v_out, ses) = if opts.nose {
                (vec![vec![0.0_f64; m_len]; m_len], vec![0.0_f64; m_len])
            } else {
                let mut v_out = vec![vec![0.0_f64; m_len]; m_len];
                for a in 0..m_len {
                    for b in 0..m_len {
                        let mut s = 0.0;
                        for i in 0..full_dim {
                            for j in 0..full_dim {
                                s += j_rows[a][i] * vcov_base[i][j] * j_rows[b][j];
                            }
                        }
                        v_out[a][b] = s;
                    }
                }
                let ses: Vec<f64> = (0..m_len).map(|i| v_out[i][i].max(0.0).sqrt()).collect();
                (v_out, ses)
            };
            self.store_and_print_margins(
                "Average marginal effects",
                vce_lbl,
                &expr_str,
                Some(&wrt_names.join(" ")),
                n_obs,
                &m_names,
                &m_vals,
                &ses,
                &v_out,
                z_crit,
                eff_level,
                has_factor,
                opts.post,
                quiet,
            );
            return Ok(true);
        }

        // `margins [marginlist], at(var=(v1 v2 ...))` predictive margins over grid
        if !at_grid.is_empty() || !ml_cells.is_empty() {
            let scenarios: Vec<(String, Vec<(usize, f64)>)> = match (at_grid.is_empty(), ml_cells.is_empty()) {
                (false, true) => at_grid
                    .iter()
                    .enumerate()
                    .map(|(idx, (ov, _))| {
                        let lbl = if at_grid.len() == 1 {
                            "_cons".to_string()
                        } else {
                            format!("{}._at", idx + 1)
                        };
                        (lbl, ov.clone())
                    })
                    .collect(),
                (true, false) => ml_cells.into_iter().map(|(ov, l)| (l, ov)).collect(),
                (false, false) => {
                    let mut out = Vec::with_capacity(at_grid.len() * ml_cells.len());
                    for (idx, (ov_a, _)) in at_grid.iter().enumerate() {
                        for (ov_m, lm) in &ml_cells {
                            let mut ov = ov_a.clone();
                            ov.extend_from_slice(ov_m);
                            out.push((format!("{}._at#{lm}", idx + 1), ov));
                        }
                    }
                    out
                }
                (true, true) => unreachable!(),
            };
            let eval_at = |th: &[f64], overrides: &[(usize, f64)]| -> f64 {
                if let Some(ref ctx) = atm_ctx {
                    return eval_atmeans_pred(ctx, th, overrides);
                }
                let mut s = 0.0_f64;
                for &r in &rows {
                    s += eval_obs_pred(th, r, overrides);
                }
                s / (n_obs as f64)
            };
            let mut m_names = Vec::new();
            let mut m_vals = Vec::new();
            let mut j_rows = Vec::new();
            for (lbl, overrides) in &scenarios {
                let val = eval_at(theta_base, overrides);
                let mut grad = vec![0.0_f64; full_dim];
                if !opts.nose {
                    let mut th = theta_base.to_vec();
                    for j in 0..full_dim {
                        let h = 1e-6 * (1.0 + th[j].abs());
                        let o = th[j];
                        th[j] = o + h;
                        let fp = eval_at(&th, overrides);
                        th[j] = o - h;
                        let fm = eval_at(&th, overrides);
                        th[j] = o;
                        grad[j] = (fp - fm) / (2.0 * h);
                    }
                }
                m_names.push(lbl.clone());
                m_vals.push(val);
                j_rows.push(grad);
            }
            let m_len = m_vals.len();
            let (v_out, ses) = if opts.nose {
                (vec![vec![0.0_f64; m_len]; m_len], vec![0.0_f64; m_len])
            } else {
                let mut v_out = vec![vec![0.0_f64; m_len]; m_len];
                for a in 0..m_len {
                    for b in 0..m_len {
                        let mut s = 0.0;
                        for i in 0..full_dim {
                            for j in 0..full_dim {
                                s += j_rows[a][i] * vcov_base[i][j] * j_rows[b][j];
                            }
                        }
                        v_out[a][b] = s;
                    }
                }
                let ses: Vec<f64> = (0..m_len).map(|i| v_out[i][i].max(0.0).sqrt()).collect();
                (v_out, ses)
            };
            self.store_and_print_margins(
                "Predictive margins",
                vce_lbl,
                &expr_str,
                None,
                n_obs,
                &m_names,
                &m_vals,
                &ses,
                &v_out,
                z_crit,
                eff_level,
                false,
                opts.post,
                quiet,
            );
            return Ok(true);
        }

        // Plain predictive margin (`margins, predict(pr|pu0|mu|xb)`)
        let eval_avg = |th: &[f64]| -> f64 {
            if let Some(ref ctx) = atm_ctx {
                return eval_atmeans_pred(ctx, th, &[]);
            }
            let mut s = 0.0_f64;
            for &r in &rows {
                s += eval_obs_pred(th, r, &[]);
            }
            s / (n_obs as f64)
        };
        let val = eval_avg(theta_base);
        let (var, se) = if opts.nose {
            (0.0, 0.0)
        } else {
            let mut grad = vec![0.0_f64; full_dim];
            let mut th = theta_base.to_vec();
            for j in 0..full_dim {
                let h = 1e-6 * (1.0 + th[j].abs());
                let o = th[j];
                th[j] = o + h;
                let fp = eval_avg(&th);
                th[j] = o - h;
                let fm = eval_avg(&th);
                th[j] = o;
                grad[j] = (fp - fm) / (2.0 * h);
            }
            let mut var = 0.0_f64;
            for i in 0..full_dim {
                for j in 0..full_dim {
                    var += grad[i] * vcov_base[i][j] * grad[j];
                }
            }
            (var.max(0.0), var.max(0.0).sqrt())
        };
        self.store_and_print_margins(
            "Predictive margins",
            vce_lbl,
            &expr_str,
            None,
            n_obs,
            &["_cons".to_string()],
            &[val],
            &[se],
            &[vec![var]],
            z_crit,
            eff_level,
            false,
            opts.post,
            quiet,
        );
        Ok(true)
    }

    #[allow(clippy::too_many_arguments)]
    fn store_and_print_margins(
        &mut self,
        title: &str,
        vce_lbl: &str,
        expr_str: &str,
        dydx_wrt: Option<&str>,
        n_obs: usize,
        names: &[String],
        vals: &[f64],
        ses: &[f64],
        vcov: &[Vec<f64>],
        z_crit: f64,
        eff_level: f64,
        has_factor_note: bool,
        post: bool,
        quiet: bool,
    ) {
        let k = names.len();
        let mut b_mat = StataMatrix::new(1, k, vals.to_vec());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = names.to_vec();
        let mut v_data = Vec::with_capacity(k * k);
        for row in vcov {
            v_data.extend_from_slice(row);
        }
        let mut v_mat = StataMatrix::new(k, k, v_data);
        v_mat.row_names = names.to_vec();
        v_mat.col_names = names.to_vec();

        self.r_results.clear();
        self.r_results
            .insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results
            .insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_results
            .insert("level".to_string(), Cell::Number(eff_level));
        self.r_matrices.insert("b".to_string(), b_mat);
        self.r_matrices.insert("V".to_string(), v_mat);
        self.r_matrices.insert(
            "table".to_string(),
            build_r_table_raw(names, vals, ses, eff_level, false),
        );

        if !quiet {
            let lvl_s = coef_table::fmt_level(eff_level);
            println!(
                "{title:<48}Number of obs = {:>10}",
                coef_table::fmt_int_commas(n_obs)
            );
            println!("Model VCE: {vce_lbl}");
            println!();
            println!("Expression: {expr_str}");
            if let Some(wrt) = dydx_wrt {
                println!("dy/dx wrt: {wrt}");
            }
            println!();
            let line = "-".repeat(78);
            println!("{line}");
            println!("{:>14} | {:>11}   Delta-method", "", "");
            println!(
                "{:>14} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
                "",
                if dydx_wrt.is_some() { "dy/dx" } else { "Margin" },
                "std. err.",
                "z",
                "P>|z|"
            );
            println!("{:-<15}+{:-<62}", "", "");
            for j in 0..k {
                if names[j].contains("b.") && dydx_wrt.is_some() {
                    continue;
                }
                let est = vals[j];
                let se = ses[j];
                let z = if se > 0.0 && se.is_finite() {
                    est / se
                } else {
                    f64::NAN
                };
                let p = if z.is_finite() {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                } else {
                    f64::NAN
                };
                let lo = est - z_crit * se;
                let hi = est + z_crit * se;
                println!(
                    "{:>14} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                    names[j],
                    fmt_coef_val(est),
                    fmt_coef_val(se),
                    if z.is_finite() { format!("{z:.2}") } else { ".".to_string() },
                    fmt_p3(p),
                    fmt_coef_val(lo),
                    fmt_coef_val(hi)
                );
            }
            println!("{line}");
            if has_factor_note {
                println!(
                    "Note: dy/dx for factor levels is the discrete change from the base level."
                );
            }
        }
        if post {
            self.post_xt_margins_to_eclass(names, vals, ses, vcov, n_obs, eff_level);
        }
    }
}
