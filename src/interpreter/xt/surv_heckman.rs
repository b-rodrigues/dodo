#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for Wave 6 survival & sample-selection `[XT]` commands:
//! - `xtstreg` (RE parametric survival: exponential, weibull, lognormal, loglogistic)
//! - `stcurve` (marginal/conditional survival/failure/hazard/cumhaz SVG plot)
//! - `xtheckman` (2D RE linear regression with endogenous sample selection)
//! - `predict` and `margins` hooks for `xtstreg` and `xtheckman`

use std::collections::{BTreeMap, HashMap};

use super::*;
use crate::output::println;
use crate::bma::ln_gamma;
use crate::dataset::{Cell, Dataset};
use crate::regression::{
    expand_rhs_design, normal_cdf, normal_inv_cdf, DesignTerm, FittedRegression,
    ModelKind, VceMode,
};
use crate::xt::count_cens_surv::{fit_xtheckman, fit_xtstreg, SurvDist};
use crate::xt::gee_binary::normal_log_pdf;
use crate::xt::{gh_rule, IntMethod, PanelKey, QuadchkSpec};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(in crate::interpreter) struct XtstregMeta {
    pub dist: SurvDist,
    pub aft: bool,
    pub ivar: String,
    pub fail_var: String,
    pub time_var: String,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub noconstant: bool,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub theta_full: Vec<f64>,
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub aux_name: Option<String>,
    pub aux_val: Option<f64>,
    pub sigma2_u: f64,
    pub sigma2_u_se: f64,
    pub sigma_u: f64,
    pub sample_mask: Vec<bool>,
    pub max_t: f64,
    pub n_obs: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub intmethod: IntMethod,
    pub n_quad: usize,
    pub converged: bool,
    #[serde(default)]
    pub vcetype: String,
    #[serde(default)]
    pub clustvar: Option<String>,
    #[serde(default)]
    pub n_clust: Option<usize>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(in crate::interpreter) struct XtheckmanMeta {
    pub depvar: String,
    pub depvar_col: usize,
    pub selvar: String,
    pub ivar: String,
    pub w_term_names: Vec<String>,
    pub w_terms: Vec<DesignTerm>,
    pub s_term_names: Vec<String>,
    pub s_terms: Vec<DesignTerm>,
    pub has_cons_w: bool,
    pub has_cons_s: bool,
    pub norecorr: bool,
    pub full_param_names: Vec<String>,
    pub theta_full: Vec<f64>,
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub var_e: f64,
    pub corr_e: f64,
    pub var_u1: f64,
    pub var_u2: f64,
    pub corr_u: f64,
    #[serde(with = "crate::xt::serde_usize_vec_map")]
    pub row_scores: HashMap<usize, Vec<f64>>,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub n_selected: usize,
    pub n_nonselected: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub ll: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub intmethod: IntMethod,
    pub n_quad: usize,
    pub converged: bool,
}

fn fmt_sh(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v.abs() >= 1e7 || (v != 0.0 && v.abs() < 1e-4) {
        return coef_table::fmt_g(v, 9);
    }
    let av = v.abs();
    let s = if av >= 1000.0 {
        format!("{v:.3}")
    } else if av >= 100.0 {
        format!("{v:.4}")
    } else if av >= 10.0 {
        format!("{v:.5}")
    } else if av >= 1.0 {
        format!("{v:.6}")
    } else {
        format!("{v:.7}")
    };
    let trimmed = s.trim_end_matches('0').trim_end_matches('.');
    if let Some(rest) = trimmed.strip_prefix("-0.") {
        format!("-.{rest}")
    } else if let Some(rest) = trimmed.strip_prefix("0.") {
        format!(".{rest}")
    } else if trimmed == "-0" || trimmed.is_empty() {
        "0".to_string()
    } else {
        trimmed.to_string()
    }
}

fn eval_x_sh(
    terms: &[DesignTerm],
    cells: &[Cell],
    has_cons: bool,
    ovs: &[(usize, f64)],
) -> Option<Vec<f64>> {
    let mut x = Vec::with_capacity(terms.len() + usize::from(has_cons));
    for t in terms {
        x.push(super::eval_term_with_ovs(t, cells, ovs)?);
    }
    if has_cons {
        x.push(1.0);
    }
    Some(x)
}

fn build_r_table_sh(names: &[String], vals: &[f64], ses: &[f64], level: f64, eform_p: usize) -> StataMatrix {
    let k = names.len();
    let zc = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
    let mut data = vec![0.0_f64; 9 * k];
    for j in 0..k {
        let b = vals[j];
        let se = ses[j];
        let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
        let (eo, so, lo, hi) = if j < eform_p {
            let eb = b.exp();
            (eb, eb * se, (b - zc * se).exp(), (b + zc * se).exp())
        } else {
            (b, se, b - zc * se, b + zc * se)
        };
        data[j] = eo;
        data[k + j] = so;
        data[2 * k + j] = z;
        data[3 * k + j] = p;
        data[4 * k + j] = lo;
        data[5 * k + j] = hi;
        data[6 * k + j] = f64::NAN;
        data[7 * k + j] = zc;
        data[8 * k + j] = if j < eform_p { 1.0 } else { 0.0 };
    }
    let mut m = StataMatrix::new(9, k, data);
    m.row_names = vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
        .into_iter()
        .map(String::from)
        .collect();
    m.col_names = names.to_vec();
    m
}

fn print_xtheckman_output(
    meta: &XtheckmanMeta,
    eff_level: f64,
    vcetype: Option<&str>,
    n_clust_opt: Option<usize>,
    clust_var_opt: Option<&str>,
) {
    let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level / 100.0));
    let lvl_s = coef_table::fmt_level(eff_level);
    println!("{:<48}Number of obs     = {:>10}", "Random-effects regression with selection", coef_table::fmt_int_commas(meta.n_obs));
    println!("{:<48}        Selected  = {:>10}", "", coef_table::fmt_int_commas(meta.n_selected));
    println!("{:<48}     Nonselected  = {:>10}", "", coef_table::fmt_int_commas(meta.n_nonselected));
    println!("{:<48}Number of groups  = {:>10}", format!("Group variable: {}", meta.ivar), coef_table::fmt_int_commas(meta.n_groups));
    println!("{:<48}Obs per group:", "");
    println!("{:<48}              min = {:>10}", "", meta.g_min);
    println!("{:<48}              avg = {:>10.1}", "", meta.g_avg);
    println!("{:<48}              max = {:>10}", "", meta.g_max);
    println!("{:<48}Integration pts.  = {:>10}", format!("Integration method: {}", meta.intmethod.as_str()), meta.n_quad);
    println!("{:<48}Wald chi2({})      = {:>10.2}", "", meta.df_m, meta.chi2);
    println!("{:<48}Prob > chi2       = {:>10.4}", format!("Log likelihood = {}", coef_table::fmt_g(meta.ll, 10)), meta.p_val);
    if let (Some(nc), Some(cv)) = (n_clust_opt, clust_var_opt) {
        println!("(Std. err. adjusted for {} clusters in {cv})", coef_table::fmt_int_commas(nc));
    }
    let line = "-".repeat(78);
    println!("{line}");
    if let Some(vt) = vcetype.filter(|s| !s.is_empty()) {
        println!("{:>24} | {:>11} {:>10}", "", "", vt);
    }
    println!("{:>24} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]", "", "Coefficient", "Std. err.", "z", "P>|z|");
    println!("{:-<25}+{:-<52}", "", "");
    println!("{}", meta.depvar);
    let p_w = meta.w_term_names.len();
    let p_s = meta.s_term_names.len();
    for (j, tn) in meta.w_term_names.iter().enumerate() {
        let b = meta.theta_full[j]; let se = meta.ses_full[j];
        let z = b / se.max(1e-30); let p = 2.0 * (1.0 - normal_cdf(z.abs()));
        println!("{tn:>24} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>11} {:>11}", fmt_sh(b), fmt_sh(se), z, p, fmt_sh(b - zc * se), fmt_sh(b + zc * se));
    }
    println!("{:-<25}+{:-<52}", "", "");
    println!("{}", meta.selvar);
    for (j, tn) in meta.s_term_names.iter().enumerate() {
        let idx = p_w + j;
        let b = meta.theta_full[idx]; let se = meta.ses_full[idx];
        let z = b / se.max(1e-30); let p = 2.0 * (1.0 - normal_cdf(z.abs()));
        println!("{tn:>24} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>11} {:>11}", fmt_sh(b), fmt_sh(se), z, p, fmt_sh(b - zc * se), fmt_sh(b + zc * se));
    }
    println!("{:-<25}+{:-<52}", "", "");
    let aux_off = p_w + p_s;
    let print_aux = |lbl: String, val: f64, se: f64, is_corr: bool| {
        if is_corr {
            let z = val / se.max(1e-30);
            let p = 2.0 * (1.0 - normal_cdf(z.abs()));
            let at = val.clamp(-0.999999, 0.999999).atanh();
            let seat = se / (1.0 - val * val).max(1e-6);
            println!("{lbl:>24} | {:>11} {:>10} {:>7.2} {:>7.3}   {:>11} {:>11}", fmt_sh(val), fmt_sh(se), z, p, fmt_sh((at - zc * seat).tanh()), fmt_sh((at + zc * seat).tanh()));
        } else {
            let lv = val.max(1e-30).ln(); let slv = se / val.max(1e-30);
            println!("{lbl:>24} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}", fmt_sh(val), fmt_sh(se), "", "", fmt_sh((lv - zc * slv).exp()), fmt_sh((lv + zc * slv).exp()));
        }
    };
    print_aux(format!("var(e.{})", meta.depvar), meta.theta_full[aux_off], meta.ses_full[aux_off], false);
    print_aux(format!("corr(e.{},e.{})", meta.selvar, meta.depvar), meta.theta_full[aux_off + 1], meta.ses_full[aux_off + 1], true);
    print_aux(format!("var({}[{}])", meta.depvar, meta.ivar), meta.theta_full[aux_off + 2], meta.ses_full[aux_off + 2], false);
    print_aux(format!("var({}[{}])", meta.selvar, meta.ivar), meta.theta_full[aux_off + 3], meta.ses_full[aux_off + 3], false);
    if !meta.norecorr {
        print_aux(format!("corr({}[{}],{}[{}])", meta.selvar, meta.ivar, meta.depvar, meta.ivar), meta.theta_full[aux_off + 4], meta.ses_full[aux_off + 4], true);
    }
    println!("{line}");
}

#[allow(clippy::too_many_arguments)]
fn print_sh_margins_table(
    title: &str,
    vce_lbl: &str,
    expr_str: &str,
    dydx_wrt: Option<&str>,
    n_obs: usize,
    names: &[String],
    vals: &[f64],
    ses: &[f64],
    eff_level: f64,
    nose: bool,
    has_factor_note: bool,
) {
    let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level / 100.0));
    let lvl_s = coef_table::fmt_level(eff_level);
    println!("{title:<48}Number of obs = {:>10}", coef_table::fmt_int_commas(n_obs));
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
    for j in 0..names.len() {
        let est = vals[j];
        let se = ses[j];
        let z = if !nose && se > 0.0 && se.is_finite() {
            est / se
        } else {
            f64::NAN
        };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        let se_s = if !nose && se.is_finite() { fmt_sh(se) } else { ".".to_string() };
        let z_s = if z.is_finite() { format!("{z:.2}") } else { ".".to_string() };
        let p_s = if p.is_finite() { format!("{p:.3}") } else { ".".to_string() };
        let lo_s = if !nose && se.is_finite() { fmt_sh(est - zc * se) } else { ".".to_string() };
        let hi_s = if !nose && se.is_finite() { fmt_sh(est + zc * se) } else { ".".to_string() };
        println!(
            "{:>14} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
            names[j], fmt_sh(est), se_s, z_s, p_s, lo_s, hi_s
        );
    }
    println!("{line}");
    if has_factor_note {
        println!("Note: dy/dx for factor levels is the discrete change from the base level.");
    }
}

fn surv_s_at(dist: SurvDist, aft: bool, t: f64, eta: f64, aux: f64) -> f64 {
    if t <= 0.0 {
        return 1.0;
    }
    let lt = t.ln();
    match (dist, aft) {
        (SurvDist::Exponential, false) => (-eta.exp() * t).exp(),
        (SurvDist::Exponential, true) => (-(-eta).exp() * t).exp(),
        (SurvDist::Weibull, false) => {
            let p = aux.exp();
            (-(eta + p * lt).clamp(-50.0, 50.0).exp()).exp()
        }
        (SurvDist::Weibull, true) => {
            let p = aux.exp();
            (-(-p * eta + p * lt).clamp(-50.0, 50.0).exp()).exp()
        }
        (SurvDist::Lognormal, _) => 1.0 - normal_cdf((lt - eta) / aux.exp()),
        (SurvDist::Loglogistic, _) => {
            let z = (lt - eta) / aux.exp();
            1.0 / (1.0 + z.clamp(-50.0, 50.0).exp())
        }
    }
}

fn surv_h_at(dist: SurvDist, aft: bool, t: f64, eta: f64, aux: f64) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    let lt = t.ln();
    match (dist, aft) {
        (SurvDist::Exponential, false) => eta.exp(),
        (SurvDist::Exponential, true) => (-eta).exp(),
        (SurvDist::Weibull, false) => {
            let p = aux.exp();
            p * (eta + (p - 1.0) * lt).clamp(-50.0, 50.0).exp()
        }
        (SurvDist::Weibull, true) => {
            let p = aux.exp();
            p * (-p * eta + (p - 1.0) * lt).clamp(-50.0, 50.0).exp()
        }
        (SurvDist::Lognormal, _) => {
            let sig = aux.exp();
            let z = (lt - eta) / sig;
            let s = (1.0 - normal_cdf(z)).max(1e-300);
            (normal_log_pdf(z) - aux - lt).exp() / s
        }
        (SurvDist::Loglogistic, _) => {
            let gam = aux.exp();
            let z = (lt - eta) / gam;
            let ez = z.clamp(-50.0, 50.0).exp();
            (ez / (1.0 + ez)) / (gam * t)
        }
    }
}

fn parse_bounds_sh(inner: &str) -> Result<(f64, f64), String> {
    let s = inner.trim();
    if let Some((a_s, b_s)) = s.split_once(',') {
        let a = if a_s.trim() == "." || a_s.trim().is_empty() {
            f64::NEG_INFINITY
        } else {
            a_s.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid bound '{a_s}'")))?
        };
        let b = if b_s.trim() == "." || b_s.trim().is_empty() {
            f64::INFINITY
        } else {
            b_s.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid bound '{b_s}'")))?
        };
        Ok((a, b))
    } else {
        Err(rc_err(198, format!("expected (a,b) in '{inner}'")))
    }
}

fn trunc_cens_sh(stat: &str, xb: f64, sigma: f64, a: f64, b: f64) -> f64 {
    let pa = if a.is_finite() { normal_cdf((a - xb) / sigma) } else { 0.0 };
    let pb = if b.is_finite() { normal_cdf((b - xb) / sigma) } else { 1.0 };
    let p_in = (pb - pa).max(0.0);
    match stat {
        "pr" => p_in,
        "e" => {
            if p_in < 1e-15 {
                return if a.is_finite() && b.is_finite() { 0.5 * (a + b) } else { xb };
            }
            let pha = if a.is_finite() { (-0.5 * ((a - xb) / sigma).powi(2)).exp() / (2.0 * std::f64::consts::PI).sqrt() } else { 0.0 };
            let phb = if b.is_finite() { (-0.5 * ((b - xb) / sigma).powi(2)).exp() / (2.0 * std::f64::consts::PI).sqrt() } else { 0.0 };
            xb - sigma * (phb - pha) / p_in
        }
        "ystar" => {
            let e_in = trunc_cens_sh("e", xb, sigma, a, b);
            let mut val = p_in * e_in;
            if a.is_finite() { val += pa * a; }
            if b.is_finite() { val += (1.0 - pb) * b; }
            val
        }
        _ => xb,
    }
}

fn infer_st_var_names(ds: &Dataset) -> (String, String) {
    let mut fail_bt = String::new();
    let mut time_bt = String::new();
    let mut fail_v = String::new();
    let mut time_v = String::new();
    for ch in &ds.characteristics {
        let nm = ch.name();
        let val = ch.value().trim();
        if val.is_empty() {
            continue;
        }
        if nm == "st_bd" {
            fail_bt = val.to_string();
        } else if nm == "st_bt" {
            time_bt = val.to_string();
        } else if nm == "st_d" {
            fail_v = val.to_string();
        } else if nm == "st_t" {
            time_v = val.to_string();
        }
    }
    let fail_out = if !fail_bt.is_empty() {
        fail_bt
    } else if !fail_v.is_empty() {
        fail_v
    } else {
        "_d".to_string()
    };
    let time_out = if !time_bt.is_empty() {
        time_bt
    } else if !time_v.is_empty() {
        time_v
    } else {
        "_t".to_string()
    };
    (fail_out, time_out)
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // 1. `stset` no-arg display (used by `[XT] xtstreg` Example 1)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stset_display(&self, quiet: bool) -> Result<(), String> {
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
        let st_col = ds.variable_index("_st");
        let d_col = ds.variable_index("_d").ok_or_else(|| rc_err(119, "data not st"))?;
        let t_col = ds.variable_index("_t").ok_or_else(|| rc_err(119, "data not st"))?;
        let t0_col = ds.variable_index("_t0");
        let (fail_var, time_var) = infer_st_var_names(ds);
        let n_tot = ds.row_count();
        let mut n_rem = 0usize;
        let mut n_fail = 0usize;
        let mut risk = 0.0_f64;
        let mut min_t0 = f64::INFINITY;
        let mut max_t = f64::NEG_INFINITY;
        for row in &ds.rows {
            let used = st_col.and_then(|c| row[c].as_number()).unwrap_or(1.0) != 0.0;
            if !used { continue; }
            let Some(t) = row[t_col].as_number() else { continue; };
            let t0 = t0_col.and_then(|c| row[c].as_number()).unwrap_or(0.0);
            let d = row[d_col].as_number().unwrap_or(0.0);
            n_rem += 1;
            if d != 0.0 { n_fail += 1; }
            risk += (t - t0).max(0.0);
            if t0 < min_t0 { min_t0 = t0; }
            if t > max_t { max_t = t; }
        }
        if !quiet {
            let excl = n_tot.saturating_sub(n_rem);
            println!("-> stset {time_var}, failure({fail_var})");
            println!("Survival-time data settings");
            println!("         Failure event: {fail_var}!=0 & {fail_var}<.");
            println!("Observed time interval: (0, {time_var}]");
            println!("     Exit on or before: failure");
            println!();
            println!("{:>10}  total observations", coef_table::fmt_int_commas(n_tot));
            println!("{:>10}  exclusions", coef_table::fmt_int_commas(excl));
            println!();
            println!("{:>10}  observations remaining, representing", coef_table::fmt_int_commas(n_rem));
            println!("{:>10}  failures in single-record/single-failure data", coef_table::fmt_int_commas(n_fail));
            println!("{:>10}  total analysis time at risk and under observation", coef_table::fmt_int_commas(risk.round() as usize));
            println!("                                                At risk from t = {:>10}", fmt_sh(if min_t0.is_finite() { min_t0 } else { 0.0 }));
            println!("                                     Earliest observed entry t = {:>10}", fmt_sh(if min_t0.is_finite() { min_t0 } else { 0.0 }));
            println!("                                          Last observed exit t = {:>10}", fmt_sh(if max_t.is_finite() { max_t } else { 0.0 }));
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 2. `xtstreg`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtstreg(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("xtstreg", options);
        let dist_raw = opts.value(&["distribution", "dist", "d"]);
        let aft_flag = opts.flag(&["time", "aft"]);
        let nohr = opts.flag(&["nohr"]);
        let tratio = opts.flag(&["tratio", "tr"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        opts.accept_flag(&["nolog", "log", "noshow", "lrmodel", "nocnsreport", "nodisplay", "collinear"]);
        let intm_raw = opts.value(&["intmethod", "intm"]);
        let intpts_raw = opts.value(&["intpoints", "intp"]);
        let off_raw = opts.value(&["offset", "off"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        opts.accept_value(&["startgrid", "i"]);
        opts.finish()?;
        match &vce {
            VceMode::Oim | VceMode::Robust | VceMode::Cluster(_) => {}
            _ => {
                return Err(rc_err(198, "specified vce() option not allowed with xtstreg"));
            }
        }

        let (main_no_w, w) = split_weight_clause(main_raw)?;
        super::check_xt_weights("xtstreg", false, &w)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let rhs_tokens = split_names(&varlist_s);

        if rhs_tokens.is_empty() && dist_raw.is_none() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd2 = self.e_results.get("cmd2").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            if active_cmd2 != "xtstreg" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if aft_flag
                || noconstant
                || intm_raw.is_some()
                || intpts_raw.is_some()
                || off_raw.is_some()
                || matches!(vce, VceMode::Robust | VceMode::Cluster(_))
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let meta = self.last_xtstreg.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let show_hr = !meta.aft && !nohr && matches!(meta.dist, SurvDist::Exponential | SurvDist::Weibull);
            let show_tr = tratio && meta.aft;
            let p_x = meta.term_names.len();
            let mut pnames = meta.term_names.clone();
            if let Some(ref an) = meta.aux_name { pnames.push(an.clone()); }
            pnames.push("/sigma2_u".to_string());
            let eform_p = if show_hr || show_tr { p_x } else { 0 };
            self.with_display_level(level_opt, |this| {
                this.r_results.insert("level".to_string(), Cell::Number(this.level));
                this.r_matrices.insert("table".to_string(), build_r_table_sh(&pnames, &meta.theta_full, &meta.ses_full, this.level, eform_p));
                if !quiet {
                    this.print_xtstreg_table(&meta, show_hr, show_tr);
                }
            });
            return Ok(());
        }

        let dist = match dist_raw {
            Some(ref s) => SurvDist::parse(s)?,
            None => return Err(rc_err(198, "option distribution() required")),
        };
        let aft = aft_flag || matches!(dist, SurvDist::Lognormal | SurvDist::Loglogistic);
        let show_hr = !aft && !nohr && matches!(dist, SurvDist::Exponential | SurvDist::Weibull);
        let show_tr = tratio && aft;
        let intmethod = match intm_raw {
            Some(ref s) => IntMethod::parse(s)?,
            None => IntMethod::Mvaghermite,
        };
        let n_quad = match intpts_raw {
            Some(ref s) => s.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({s})")))?.max(2),
            None => 12,
        };
        let ivar = self.resolve_xt_panel_var(None)?;

        let meta = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
            let t_col = ds.variable_index("_t").ok_or_else(|| rc_err(119, "data not stset"))?;
            let t0_col = ds.variable_index("_t0");
            let d_col = ds.variable_index("_d").ok_or_else(|| rc_err(119, "data not stset"))?;
            let st_col = ds.variable_index("_st");
            let st_id_col = ds.characteristics.iter().find_map(|c| {
                if matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset)
                    && c.name() == "st_id"
                {
                    let v = c.value().trim();
                    if !v.is_empty() { ds.variable_index(v) } else { None }
                } else {
                    None
                }
            });
            let pcol = ds.column_index(&ivar)?;
            let use_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
            let cl_col = match &vce {
                VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let clustvar_opt = match &vce {
                VceMode::Cluster(cv) => Some(cv.clone()),
                VceMode::Robust => Some(ivar.clone()),
                _ => None,
            };
            let off_col = match off_raw {
                Some(ref ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let (fail_var, time_var) = infer_st_var_names(ds);
            let mask = self.selected_mask(ds, &qualifiers)?;
            let raw_rows: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let (bare_names, terms) = expand_rhs_design(ds, &rhs_tokens, &raw_rows)?;
            let has_cons = !noconstant;
            let mut term_names = bare_names;
            if has_cons { term_names.push("_cons".to_string()); }

            let mut pmap: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            #[allow(clippy::type_complexity)]
            let mut subj_spells: BTreeMap<(PanelKey, Option<PanelKey>), Vec<(f64, f64)>> = BTreeMap::new();
            let mut max_t = 0.0_f64;
            for &r in &raw_rows {
                let cells = &ds.rows[r];
                if st_col.and_then(|c| cells[c].as_number()).unwrap_or(1.0) == 0.0 { continue; }
                let Some(tv) = cells.get(t_col).and_then(Cell::as_number) else { continue; };
                if tv <= 0.0 { continue; }
                let t0v = t0_col.and_then(|c| cells.get(c)).and_then(Cell::as_number).unwrap_or(0.0);
                if cells.get(d_col).and_then(Cell::as_number).is_none() { continue; }
                let Some(pk) = cells.get(pcol).and_then(PanelKey::from_cell) else { continue; };
                if let Some(cc) = cl_col {
                    if cells.get(cc).and_then(PanelKey::from_cell).is_none() { continue; }
                }
                if eval_x_sh(&terms, cells, has_cons, &[]).is_none() { continue; }
                let sid = st_id_col.and_then(|c| cells.get(c)).and_then(PanelKey::from_cell);
                subj_spells.entry((pk.clone(), sid)).or_default().push((t0v, tv));
                if tv > max_t { max_t = tv; }
                pmap.entry(pk).or_default().push(r);
            }
            if pmap.is_empty() { return Err(rc_err(2000, "no observations")); }
            if t0_col.is_some() {
                for spells in subj_spells.values_mut() {
                    if st_id_col.is_some() {
                        spells.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));
                        if spells[0].0.abs() > 1e-9 {
                            return Err(rc_err(498, "delayed entry or gaps not allowed with xtstreg"));
                        }
                        for w in spells.windows(2) {
                            if (w[1].0 - w[0].1).abs() > 1e-9 {
                                return Err(rc_err(498, "delayed entry or gaps not allowed with xtstreg"));
                            }
                        }
                    } else if spells.iter().any(|&(t0, _)| t0.abs() > 1e-9) {
                        return Err(rc_err(498, "delayed entry or gaps not allowed with xtstreg"));
                    }
                }
            }
            let mut sample_mask = vec![false; ds.row_count()];
            let mut panels_loc = Vec::with_capacity(pmap.len());
            let mut t_vec = Vec::new();
            let mut t0_vec: Vec<f64> = Vec::new();
            let mut d_vec = Vec::new();
            let mut x_mat = Vec::new();
            let mut off_vec = Vec::new();
            for grp in pmap.values() {
                let mut pl = Vec::with_capacity(grp.len());
                for &r in grp {
                    sample_mask[r] = true;
                    pl.push(t_vec.len());
                    t_vec.push(ds.rows[r][t_col].as_number().unwrap());
                    t0_vec.push(t0_col.and_then(|c| ds.rows[r].get(c)).and_then(Cell::as_number).unwrap_or(0.0));
                    d_vec.push(ds.rows[r][d_col].as_number().unwrap());
                    x_mat.push(eval_x_sh(&terms, &ds.rows[r], has_cons, &[]).unwrap());
                    off_vec.push(off_col.and_then(|oc| ds.rows[r][oc].as_number()).unwrap_or(0.0));
                }
                panels_loc.push(pl);
            }
            let (cl_ids, n_cl_val) = if use_rob {
                Self::build_nested_panel_clusters(ds, &pmap, cl_col)?
            } else {
                (Vec::new(), 0)
            };
            let n_obs = t_vec.len();
            let n_groups = panels_loc.len();
            let g_min = panels_loc.iter().map(|g| g.len()).min().unwrap_or(0);
            let g_max = panels_loc.iter().map(|g| g.len()).max().unwrap_or(0);
            let g_avg = n_obs as f64 / n_groups as f64;
            let res = fit_xtstreg(
                &panels_loc,
                &t0_vec,
                &t_vec,
                &d_vec,
                &x_mat,
                &off_vec,
                has_cons,
                dist,
                aft,
                intmethod,
                n_quad,
                if use_rob { Some(&cl_ids) } else { None },
                n_cl_val,
            )?;
            XtstregMeta {
                dist, aft, ivar, fail_var, time_var, term_names, terms, noconstant,
                offset_col: off_col, offset_is_log: false,
                theta_full: res.theta_full, vcov_full: res.vcov_full, ses_full: res.ses_full,
                aux_name: res.aux_name, aux_val: res.aux_val,
                sigma2_u: res.sigma2_u, sigma2_u_se: res.sigma2_u_se, sigma_u: res.sigma_u,
                sample_mask, max_t, n_obs, n_groups, g_min, g_avg, g_max,
                ll: res.ll, ll_c: res.ll_c, chi2: res.chi2, df_m: res.df_m,
                p_val: res.p_val, chi2_c: res.chi2_c, p_c: res.p_c,
                intmethod, n_quad, converged: res.converged,
                vcetype: if use_rob { "Robust".to_string() } else { String::new() },
                clustvar: clustvar_opt,
                n_clust: if use_rob { Some(n_cl_val) } else { None },
            }
        };

        let p_x = meta.term_names.len();
        let mut pnames = meta.term_names.clone();
        if let Some(ref an) = meta.aux_name { pnames.push(an.clone()); }
        pnames.push("/sigma2_u".to_string());
        let k_tot = pnames.len();

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("gsem".to_string()));
        e_map.insert("cmd2".to_string(), Cell::String("xtstreg".to_string()));
        e_map.insert("depvar".to_string(), Cell::String("_t".to_string()));
        e_map.insert("ivar".to_string(), Cell::String(meta.ivar.clone()));
        e_map.insert("distribution".to_string(), Cell::String(meta.dist.as_str().to_string()));
        e_map.insert("intmethod".to_string(), Cell::String(meta.intmethod.as_str().to_string()));
        e_map.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        e_map.insert("frm2".to_string(), Cell::String(if meta.aft { "time".to_string() } else { "hazard".to_string() }));
        e_map.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        e_map.insert("N_g".to_string(), Cell::Number(meta.n_groups as f64));
        e_map.insert("g_min".to_string(), Cell::Number(meta.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(meta.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(meta.g_max as f64));
        e_map.insert("df_m".to_string(), Cell::Number(meta.df_m as f64));
        e_map.insert("n_quad".to_string(), Cell::Number(meta.n_quad as f64));
        e_map.insert("converged".to_string(), Cell::Number(if meta.converged { 1.0 } else { 0.0 }));
        if let (Some(nc), Some(ref cv)) = (meta.n_clust, &meta.clustvar) {
            e_map.insert(
                "vce".to_string(),
                Cell::String(if matches!(vce, VceMode::Cluster(_)) { "cluster" } else { "robust" }.to_string()),
            );
            e_map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            e_map.insert("clustvar".to_string(), Cell::String(cv.clone()));
            e_map.insert("N_clust".to_string(), Cell::Number(nc as f64));
        } else {
            e_map.insert("vce".to_string(), Cell::String("oim".to_string()));
        }
        e_map.insert("ll".to_string(), Cell::Number(meta.ll));
        e_map.insert("ll_c".to_string(), Cell::Number(meta.ll_c));
        e_map.insert("chi2".to_string(), Cell::Number(meta.chi2));
        e_map.insert("p".to_string(), Cell::Number(meta.p_val));
        e_map.insert("chi2_c".to_string(), Cell::Number(meta.chi2_c));
        e_map.insert("sigma_u".to_string(), Cell::Number(meta.sigma_u));

        let mut b_mat = StataMatrix::new(1, k_tot, meta.theta_full.clone());
        b_mat.col_names = pnames.clone();
        let mut v_flat = Vec::with_capacity(k_tot * k_tot);
        for r in &meta.vcov_full { v_flat.extend_from_slice(r); }
        let mut v_mat = StataMatrix::new(k_tot, k_tot, v_flat);
        v_mat.row_names = pnames.clone();
        v_mat.col_names = pnames.clone();
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, pn) in pnames.iter().enumerate() {
            b_map.insert(pn.clone(), meta.theta_full[j]);
            se_map.insert(pn.clone(), meta.ses_full[j]);
        }
        let t_col_idx = self.dataset.as_ref().and_then(|d| d.variable_index("_t")).unwrap_or(0);
        let fitted = FittedRegression {
            kind: ModelKind::Stcox,
            depvar_col: t_col_idx,
            depvar_name: "_t".to_string(),
            term_names: pnames.clone(),
            terms: meta.terms.clone(),
            coefs: meta.theta_full.clone(),
            ses: meta.ses_full.clone(),
            vcov: meta.vcov_full.clone(),
            noconstant: meta.noconstant,
            sample_mask: meta.sample_mask.clone(),
            n_obs: meta.n_obs,
            df_m: meta.df_m,
            df_r: 0, df_a: None, absvar: None,
            mss: 0.0, rss: 0.0, r2: 0.0, r2_a: 0.0, rmse: 0.0, f_stat: None,
            ll: Some(meta.ll), ll_0: Some(meta.ll_c), chi2: Some(meta.chi2), r2_p: None,
            rank: k_tot, vce: vce.clone(), n_clust: meta.n_clust,
            offset_col: meta.offset_col, offset_is_log: meta.offset_is_log,
            categories: Vec::new(), base_outcome: None, extra_e: e_map.clone(),
        };
        self.clear_xt_est_state();
        self.e_results = e_map;
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(meta.sample_mask.clone());
        self.last_regression = Some(fitted);
        let eform_p = if show_hr || show_tr { p_x } else { 0 };
        self.last_xtstreg = Some(meta.clone());
        {
            let mut extra_opts: HashMap<String, String> = HashMap::new();
            extra_opts.insert("distribution".to_string(), meta.dist.as_str().to_ascii_lowercase());
            if aft_flag {
                extra_opts.insert("time".to_string(), String::new());
            }
            self.last_quadchk = Some(QuadchkSpec {
                cmd: "xtstreg".to_string(),
                depvar: String::new(),
                rhs_tokens: rhs_tokens.to_vec(),
                panel_var: meta.ivar.clone(),
                time_var: None,
                mask: meta.sample_mask.clone(),
                offset_var: off_raw.clone(),
                offset_is_log: false,
                noconstant: meta.noconstant,
                intmethod: meta.intmethod,
                intpoints: meta.n_quad,
                vce: vce.clone(),
                extra_opts,
                orig_ll: meta.ll,
                orig_param_names: pnames.clone(),
                orig_coefs: meta.theta_full.clone(),
                orig_raw_theta: Vec::new(),
            });
        }
        self.with_display_level(level_opt, |this| {
            this.r_results.insert("level".to_string(), Cell::Number(this.level));
            this.r_matrices.insert("table".to_string(), build_r_table_sh(&pnames, &meta.theta_full, &meta.ses_full, this.level, eform_p));
            if !quiet {
                this.print_xtstreg_table(&meta, show_hr, show_tr);
            }
        });
        Ok(())
    }

    fn print_xtstreg_table(&self, meta: &XtstregMeta, show_hr: bool, show_tr: bool) {
        let p_x = meta.term_names.len();
        let zc = normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
        let lvl_s = coef_table::fmt_level(self.level);
        println!("        Failure _d: {}", meta.fail_var);
        println!("  Analysis time _t: {}", meta.time_var);
        println!();
        let metric = if meta.aft { "AFT" } else { "PH" };
        let title = format!("Random-effects {} {metric} regression", meta.dist.display_name());
        println!("{title:<48}Number of obs     = {:>10}", coef_table::fmt_int_commas(meta.n_obs));
        println!("{:<48}Number of groups  = {:>10}", format!("Group variable: {}", meta.ivar), coef_table::fmt_int_commas(meta.n_groups));
        println!("{:<48}Obs per group:", "");
        println!("{:<48}              min = {:>10}", "", meta.g_min);
        println!("{:<48}              avg = {:>10.1}", "", meta.g_avg);
        println!("{:<48}              max = {:>10}", "", meta.g_max);
        println!("{:<48}Integration pts.  = {:>10}", format!("Integration method: {}", meta.intmethod.as_str()), meta.n_quad);
        println!("{:<48}Wald chi2({})      = {:>10.2}", "", meta.df_m, meta.chi2);
        let ll_lbl = if meta.vcetype.is_empty() { "Log likelihood" } else { "Log pseudolikelihood" };
        println!("{:<48}Prob > chi2       = {:>10.4}", format!("{ll_lbl} = {}", coef_table::fmt_g(meta.ll, 10)), meta.p_val);
        if let (Some(nc), Some(ref cv)) = (meta.n_clust, &meta.clustvar) {
            println!("{:>78}", format!("(Std. err. adjusted for {nc} clusters in {cv})"));
        }
        let line = "-".repeat(78);
        println!("{line}");
        if !meta.vcetype.is_empty() {
            println!("{:>12} | {:>11} {:>10}", "", "", meta.vcetype);
        }
        let est_hdr = if show_hr { "Haz. ratio" } else if show_tr { "Time ratio" } else { "Coefficient" };
        println!("{:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]", "_t", est_hdr, "Std. err.", "z", "P>|z|");
        println!("{:-<13}+{:-<64}", "", "");
        for (j, tn) in meta.term_names.iter().enumerate() {
            let b = meta.theta_full[j];
            let se = meta.ses_full[j];
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
            let (eo, so, lo, hi) = if show_hr || show_tr {
                let eb = b.exp();
                (eb, eb * se, (b - zc * se).exp(), (b + zc * se).exp())
            } else {
                (b, se, b - zc * se, b + zc * se)
            };
            println!(
                "{tn:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                fmt_sh(eo), fmt_sh(so), format!("{z:.2}"), format!("{p:.3}"), fmt_sh(lo), fmt_sh(hi)
            );
        }
        println!("{:-<13}+{:-<64}", "", "");
        if let Some(ref an) = meta.aux_name {
            let av = meta.theta_full[p_x];
            let ase = meta.ses_full[p_x];
            println!("{an:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}", fmt_sh(av), fmt_sh(ase), "", "", fmt_sh(av - zc * ase), fmt_sh(av + zc * ase));
        }
        let s2 = meta.sigma2_u;
        let s2se = meta.sigma2_u_se;
        let (s2lo, s2hi) = if s2 > 0.0 {
            let ls = s2.ln();
            let sls = s2se / s2;
            ((ls - zc * sls).exp(), (ls + zc * sls).exp())
        } else { (0.0, 0.0) };
        println!("{:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}", "/sigma2_u", fmt_sh(s2), fmt_sh(s2se), "", "", fmt_sh(s2lo), fmt_sh(s2hi));
        println!("{line}");
        if show_hr {
            println!("Note: Estimates are transformed only in the first equation to hazard ratios.");
            println!("Note: _cons estimates baseline hazard (conditional on zero random effects).");
        }
        if meta.vcetype.is_empty() {
            println!(
                "LR test vs. {} model: chibar2(01) = {:.2}   Prob >= chibar2 = {:.4}",
                meta.dist.display_name(), meta.chi2_c, meta.p_c
            );
        }
    }

    pub(in crate::interpreter) fn exec_xtstreg_predict(&mut self, rest: &str) -> Result<bool, String> {
        let cmd2 = self.e_results.get("cmd2").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        if cmd2 != "xtstreg" { return Ok(false); }
        let Some(meta) = self.last_xtstreg.clone() else { return Ok(false); };
        let (main_raw, options) = split_comma(rest.trim());
        let (vars_raw, qualifiers) = split_qualifiers(main_raw)?;
        let mut stat = "xb".to_string();
        let mut nooffset = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "xb" | "mean" | "mean0" | "median" | "median0" | "surv" | "surv0" | "hazard" | "hazard0" | "stdp") {
                stat = low;
            } else if low == "nooffset" || low == "nooff" {
                nooffset = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (vtype, newvar) = super::parse_xt_single_predict_var(&vars_raw)?;
        let p_x = meta.term_names.len();
        let has_cons = !meta.noconstant;
        let aux = meta.aux_val.unwrap_or(0.0);
        let p_w = aux.exp();
        let rule = gh_rule(meta.n_quad);

        let vals = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let t_col = ds.variable_index("_t");
            let mut out = vec![Cell::Missing; ds.row_count()];
            for r in 0..ds.row_count() {
                if !mask[r] { continue; }
                let cells = &ds.rows[r];
                let Some(x) = eval_x_sh(&meta.terms, cells, has_cons, &[]) else { continue; };
                let mut xb: f64 = 0.0;
                for j in 0..p_x { xb += x[j] * meta.theta_full[j]; }
                if !nooffset {
                    if let Some(oc) = meta.offset_col {
                        let Some(ov) = cells.get(oc).and_then(Cell::as_number) else { continue; };
                        xb += ov;
                    }
                }
                let t_obs = t_col.and_then(|c| cells[c].as_number()).unwrap_or(1.0);
                let v = match stat.as_str() {
                    "xb" => xb,
                    "stdp" => {
                        let mut vv = 0.0;
                        for a in 0..p_x { for b in 0..p_x { vv += x[a] * meta.vcov_full[a][b] * x[b]; } }
                        vv.max(0.0).sqrt()
                    }
                    "mean0" => match (meta.dist, meta.aft) {
                        (SurvDist::Exponential, false) => (-xb).exp(),
                        (SurvDist::Exponential, true) => xb.exp(),
                        (SurvDist::Weibull, false) => (-xb / p_w).exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                        (SurvDist::Weibull, true) => xb.exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                        (SurvDist::Lognormal, _) => (xb + 0.5 * p_w * p_w).exp(),
                        (SurvDist::Loglogistic, _) if p_w < 1.0 => xb.exp() * (std::f64::consts::PI * p_w) / (std::f64::consts::PI * p_w).sin(),
                        _ => f64::NAN,
                    },
                    "mean" => {
                        // Verified Stata 19 `xtstreg, predict(mean)` scaling: mean0 * exp(sigma2_u / 2).
                        let m0 = match (meta.dist, meta.aft) {
                            (SurvDist::Exponential, false) => (-xb).exp(),
                            (SurvDist::Exponential, true) => xb.exp(),
                            (SurvDist::Weibull, false) => (-xb / p_w).exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                            (SurvDist::Weibull, true) => xb.exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                            (SurvDist::Lognormal, _) => (xb + 0.5 * p_w * p_w).exp(),
                            (SurvDist::Loglogistic, _) if p_w < 1.0 => {
                                xb.exp() * (std::f64::consts::PI * p_w) / (std::f64::consts::PI * p_w).sin()
                            }
                            _ => f64::NAN,
                        };
                        let fr = if meta.dist == SurvDist::Weibull && !meta.aft { 0.5 * meta.sigma2_u / (p_w * p_w) } else { 0.5 * meta.sigma2_u };
                        m0 * fr.exp()
                    }
                    "median" => {
                        let med0 = match (meta.dist, meta.aft) {
                            (SurvDist::Exponential, false) => 2.0_f64.ln() * (-xb).exp(),
                            (SurvDist::Exponential, true) => 2.0_f64.ln() * xb.exp(),
                            (SurvDist::Weibull, false) => (2.0_f64.ln() * (-xb).exp()).powf(1.0 / p_w),
                            (SurvDist::Weibull, true) => (2.0_f64.ln()).powf(1.0 / p_w) * xb.exp(),
                            (SurvDist::Lognormal | SurvDist::Loglogistic, _) => xb.exp(),
                        };
                        let s_marg = |t: f64| -> f64 {
                            (0..rule.z.len())
                                .map(|m| rule.log_w[m].exp() * surv_s_at(meta.dist, meta.aft, t, xb + meta.sigma_u * rule.z[m], aux))
                                .sum()
                        };
                        let mut lo = 0.0_f64;
                        let mut hi = med0.max(1e-6);
                        while s_marg(hi) > 0.5 && hi < 1e15 {
                            hi *= 2.0;
                        }
                        for _ in 0..60 {
                            let mid = 0.5 * (lo + hi);
                            if s_marg(mid) > 0.5 { lo = mid; } else { hi = mid; }
                        }
                        0.5 * (lo + hi)
                    }
                    "median0" => match (meta.dist, meta.aft) {
                        (SurvDist::Exponential, false) => 2.0_f64.ln() * (-xb).exp(),
                        (SurvDist::Exponential, true) => 2.0_f64.ln() * xb.exp(),
                        (SurvDist::Weibull, false) => (2.0_f64.ln() * (-xb).exp()).powf(1.0 / p_w),
                        (SurvDist::Weibull, true) => (2.0_f64.ln()).powf(1.0 / p_w) * xb.exp(),
                        (SurvDist::Lognormal | SurvDist::Loglogistic, _) => xb.exp(),
                    },
                    "surv0" => surv_s_at(meta.dist, meta.aft, t_obs, xb, aux),
                    "hazard0" => surv_h_at(meta.dist, meta.aft, t_obs, xb, aux),
                    "surv" => {
                        let mut s = 0.0;
                        for m in 0..rule.z.len() {
                            s += rule.log_w[m].exp() * surv_s_at(meta.dist, meta.aft, t_obs, xb + meta.sigma_u * rule.z[m], aux);
                        }
                        s
                    }
                    "hazard" => {
                        let mut s = 0.0;
                        for m in 0..rule.z.len() {
                            s += rule.log_w[m].exp() * surv_h_at(meta.dist, meta.aft, t_obs, xb + meta.sigma_u * rule.z[m], aux);
                        }
                        s
                    }
                    _ => xb,
                };
                if v.is_finite() { out[r] = Cell::Number(v); }
            }
            out
        };
        let ds_mut = self.dataset.as_mut().unwrap();
        if ds_mut.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        ds_mut.add_variable(newvar, vtype, vals)?;
        Ok(true)
    }

    // -----------------------------------------------------------------------
    // 3. `stcurve`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stcurve(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(meta) = self.last_xtstreg.clone() else {
            return Err(rc_err(301, "stcurve requires prior xtstreg estimates"));
        };
        let (_, options) = split_comma(rest.trim());
        let mut kind = "survival".to_string();
        let mut marginal = true;
        let mut at_specs: Vec<(String, String)> = Vec::new();
        let mut range_opt: Option<(f64, f64)> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "survival" | "surv" | "failure" | "fail" | "hazard" | "haz" | "cumhaz") {
                kind = if low.starts_with("surv") { "survival".to_string() }
                    else if low.starts_with("fail") { "failure".to_string() }
                    else if low.starts_with("haz") { "hazard".to_string() }
                    else { "cumhaz".to_string() };
            } else if low == "marginal" || low == "unconditional" {
                marginal = true;
            } else if low == "conditional" || low == "fixedonly" {
                marginal = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["range"]) {
                let parts: Vec<&str> = inner.split_whitespace().collect();
                if parts.len() != 2 {
                    return Err(rc_err(198, format!("invalid range({inner})")));
                }
                let lo = parts[0].parse::<f64>().map_err(|_| rc_err(198, format!("invalid range({inner})")))?;
                let hi = parts[1].parse::<f64>().map_err(|_| rc_err(198, format!("invalid range({inner})")))?;
                if !lo.is_finite() || !hi.is_finite() || hi <= lo {
                    return Err(rc_err(198, format!("invalid range({inner})")));
                }
                range_opt = Some((lo, hi));
            } else if low.starts_with("at") && opt.contains('(') && opt.ends_with(')') {
                let open = opt.find('(').unwrap();
                let inner = opt[open + 1..opt.len() - 1].to_string();
                at_specs.push((opt[..open].trim().to_string(), inner));
            } else if matches!(low.as_str(), "nodraw" | "replace")
                || parse_paren_option(
                    &opt,
                    &[
                        "saving", "title", "ytitle", "xtitle", "name", "scheme",
                        "legend", "outfile", "width", "lcolor", "lpattern",
                    ],
                )
                .is_some()
            {
                // accepted standard graph options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if at_specs.is_empty() {
            at_specs.push(("at".to_string(), String::new()));
        }
        if !quiet {
            if marginal {
                println!("(option marginal assumed)");
            }
            println!("note: function evaluated at specified values of selected covariates and");
            println!("      overall means of other covariates (if any).");
        }
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
        let p_x = meta.term_names.len();
        let has_cons = !meta.noconstant;
        let aux = meta.aux_val.unwrap_or(0.0);
        let rule = gh_rule(meta.n_quad);
        let (t_min, t_max) = range_opt.unwrap_or((0.0, meta.max_t.max(1.0)));
        let t_span = (t_max - t_min).max(1e-12);
        let n_grid = 100usize;
        let ts: Vec<f64> = (0..=n_grid).map(|i| t_min + t_span * (i as f64) / (n_grid as f64)).collect();

        // Compute overall means of covariates as defaults
        let mut x_mean = vec![0.0_f64; p_x];
        let mut off_mean = 0.0_f64;
        let mut cnt = 0usize;
        for r in 0..ds.row_count() {
            if !meta.sample_mask[r] { continue; }
            if let Some(x) = eval_x_sh(&meta.terms, &ds.rows[r], has_cons, &[]) {
                for j in 0..p_x { x_mean[j] += x[j]; }
                if let Some(oc) = meta.offset_col {
                    off_mean += ds.rows[r][oc].as_number().unwrap_or(0.0);
                }
                cnt += 1;
            }
        }
        if cnt > 0 {
            for v in &mut x_mean { *v /= cnt as f64; }
            off_mean /= cnt as f64;
        }

        let mut curves: Vec<(String, Vec<f64>)> = Vec::new();
        for (_tag, spec) in &at_specs {
            let mut ovs: Vec<(usize, f64)> = Vec::new();
            {
                let mut norm = String::new();
                for ch in spec.chars() {
                    match ch {
                        ',' => norm.push(' '),
                        '=' => norm.push_str(" = "),
                        c => norm.push(c),
                    }
                }
                let toks: Vec<&str> = norm.split_whitespace().collect();
                if toks.len() % 3 != 0 {
                    return Err(rc_err(198, format!("invalid at({spec})")));
                }
                for tri in toks.chunks(3) {
                    if tri[1] != "=" {
                        return Err(rc_err(198, format!("invalid at({spec})")));
                    }
                    let col = ds.column_index(tri[0])?;
                    if crate::interpreter::parser::is_string_type(ds.variables[col].storage_type) {
                        return Err(rc_err(109, "type mismatch"));
                    }
                    let val = tri[2]
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid at({spec})")))?;
                    if let Some(e) = ovs.iter_mut().find(|(c, _)| *c == col) {
                        e.1 = val;
                    } else {
                        ovs.push((col, val));
                    }
                }
            }
            let mut xb = 0.0_f64;
            if ovs.is_empty() {
                for j in 0..p_x { xb += x_mean[j] * meta.theta_full[j]; }
                xb += off_mean;
            } else {
                // Average xb over sample with specified overrides applied
                let mut sum_xb = 0.0;
                let mut nc = 0usize;
                for r in 0..ds.row_count() {
                    if !meta.sample_mask[r] { continue; }
                    if let Some(x) = eval_x_sh(&meta.terms, &ds.rows[r], has_cons, &ovs) {
                        let mut e: f64 = (0..p_x).map(|j| x[j] * meta.theta_full[j]).sum();
                        if let Some(oc) = meta.offset_col {
                            e += ds.rows[r][oc].as_number().unwrap_or(0.0);
                        }
                        sum_xb += e;
                        nc += 1;
                    }
                }
                if nc > 0 { xb = sum_xb / (nc as f64); }
            }
            let mut ys = Vec::with_capacity(ts.len());
            for &t in &ts {
                let val = if marginal {
                    let mut s = 0.0;
                    for m in 0..rule.z.len() {
                        let eta = xb + meta.sigma_u * rule.z[m];
                        let w = rule.log_w[m].exp();
                        let fx = match kind.as_str() {
                            "survival" => surv_s_at(meta.dist, meta.aft, t, eta, aux),
                            "failure" => 1.0 - surv_s_at(meta.dist, meta.aft, t, eta, aux),
                            "hazard" => surv_h_at(meta.dist, meta.aft, t, eta, aux),
                            _ => -surv_s_at(meta.dist, meta.aft, t, eta, aux).max(1e-300).ln(),
                        };
                        s += w * fx;
                    }
                    s
                } else {
                    match kind.as_str() {
                        "survival" => surv_s_at(meta.dist, meta.aft, t, xb, aux),
                        "failure" => 1.0 - surv_s_at(meta.dist, meta.aft, t, xb, aux),
                        "hazard" => surv_h_at(meta.dist, meta.aft, t, xb, aux),
                        _ => -surv_s_at(meta.dist, meta.aft, t, xb, aux).max(1e-300).ln(),
                    }
                };
                ys.push(val);
            }
            curves.push((spec.clone(), ys));
        }

        // Render clean Stata-styled multi-curve SVG into self.last_graph_svg
        let palette = ["#1a476f", "#90353b", "#55752f", "#e37e00"];
        let (w, h) = (720.0, 480.0);
        let (ml, mr, mt, mb) = (70.0, 30.0, 50.0, 75.0);
        let pw = w - ml - mr;
        let ph = h - mt - mb;
        let mut y_min = 0.0_f64;
        let mut y_max = 1.0_f64;
        if kind == "hazard" || kind == "cumhaz" {
            y_max = curves.iter().flat_map(|(_, ys)| ys.iter().copied()).fold(1e-6_f64, f64::max);
            y_min = 0.0;
        }
        let sx = |t: f64| ml + ((t - t_min) / t_span) * pw;
        let sy = |y: f64| mt + ph - ((y - y_min) / (y_max - y_min).max(1e-12)) * ph;
        let mut svg = String::new();
        svg.push_str(&format!("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\">\n"));
        svg.push_str(&format!("<rect width=\"{w}\" height=\"{h}\" fill=\"#ffffff\"/>\n"));
        svg.push_str(&format!("<rect x=\"{ml}\" y=\"{mt}\" width=\"{pw}\" height=\"{ph}\" fill=\"none\" stroke=\"#000000\" stroke-width=\"1\"/>\n"));
        let title_raw = format!("Random-effects {} {} regression", meta.dist.display_name(), if meta.aft { "AFT" } else { "PH" });
        let title = crate::xt::xml_escape(&title_raw);
        svg.push_str(&format!("<text x=\"{}\" y=\"28\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"15\">{title}</text>\n", w / 2.0));
        svg.push_str(&format!("<text x=\"{}\" y=\"{}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\">Analysis time</text>\n", ml + pw / 2.0, h - 18.0));
        let ylab_raw = if kind == "survival" {
            if marginal { "Marginal survival" } else { "Survival" }
        } else {
            kind.as_str()
        };
        let ylab = crate::xt::xml_escape(ylab_raw);
        svg.push_str(&format!("<text x=\"20\" y=\"{}\" text-anchor=\"middle\" transform=\"rotate(-90 20 {})\" font-family=\"sans-serif\" font-size=\"12\">{ylab}</text>\n", mt + ph / 2.0, mt + ph / 2.0));
        for (ci, (lbl, ys)) in curves.iter().enumerate() {
            let col = palette[ci % palette.len()];
            let pts: String = ts.iter().zip(ys.iter()).map(|(&t, &y)| format!("{:.2},{:.2}", sx(t), sy(y))).collect::<Vec<_>>().join(" ");
            svg.push_str(&format!("<polyline fill=\"none\" stroke=\"{col}\" stroke-width=\"2\" points=\"{pts}\"/>\n"));
            let lx = ml + pw - 160.0;
            let ly = mt + 20.0 + (ci as f64) * 18.0;
            let lbl_esc = crate::xt::xml_escape(lbl);
            svg.push_str(&format!("<line x1=\"{lx}\" y1=\"{ly}\" x2=\"{}\" y2=\"{ly}\" stroke=\"{col}\" stroke-width=\"2\"/>\n", lx + 20.0));
            svg.push_str(&format!("<text x=\"{}\" y=\"{}\" font-family=\"sans-serif\" font-size=\"11\">{lbl_esc}</text>\n", lx + 26.0, ly + 4.0));
        }
        svg.push_str("</svg>\n");
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 4. `xtheckman`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtheckman(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("xtheckman", options);
        let select_raw = opts.value(&["select", "sel"]);
        let norecorr = opts.flag(&["norecorrelation", "norecorr"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        opts.accept_flag(&["nolog", "log", "noheader", "notable", "collinear", "coeflegend"]);
        let intm_raw = opts.value(&["intmethod", "intm"]);
        let intpts_raw = opts.value(&["intpoints", "intp"]);
        let vce_opt = opts.parse_vce(VcePolicy::MLE)?;
        let vce_specified = vce_opt.is_some();
        let vce = vce_opt.unwrap_or(VceMode::Oim);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        let tech_raw = opts.value(&["technique"]);
        opts.finish()?;

        let (main_no_w, w) = split_weight_clause(main_raw)?;
        super::check_xt_weights("xtheckman", false, &w)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_s);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self
                .e_results
                .get("cmd")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .unwrap_or("");
            if active_cmd != "xtheckman" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if select_raw.is_some()
                || norecorr
                || noconstant
                || intm_raw.is_some()
                || intpts_raw.is_some()
                || vce_specified
                || tech_raw.is_some()
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let meta = self
                .last_xtheckman
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let eff_level_hk = level_opt.unwrap_or(self.level);
            self.r_results.insert("level".to_string(), Cell::Number(eff_level_hk));
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_sh(&meta.full_param_names, &meta.theta_full, &meta.ses_full, eff_level_hk, 0),
            );
            if !quiet {
                let vt = self
                    .e_results
                    .get("vcetype")
                    .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None });
                let nc = self.e_results.get("N_clust").and_then(Cell::as_number).map(|v| v as usize);
                let cv = self
                    .e_results
                    .get("clustvar")
                    .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None });
                print_xtheckman_output(&meta, eff_level_hk, vt, nc, cv);
            }
            return Ok(());
        }

        let sel_spec = select_raw.ok_or_else(|| rc_err(198, "option select() required"))?;
        let (sel_lhs, sel_rhs_raw) = sel_spec
            .split_once('=')
            .ok_or_else(|| rc_err(198, "select() must have form select(depvar_s = varlist_s)"))?;
        let sel_dep_in = sel_lhs.trim().to_string();
        let (sel_rhs_main, sel_opts) = split_comma(sel_rhs_raw);
        let has_cons_s = !split_option_tokens(sel_opts).iter().any(|o| is_noconstant_opt(o));
        let sel_rhs_toks = split_names(sel_rhs_main.trim());

        if tokens.is_empty() {
            return Err(rc_err(198, "xtheckman requires depvar"));
        }
        let depvar_in = tokens[0].clone();
        let w_rhs_toks = &tokens[1..];
        let ivar = self.resolve_xt_panel_var(None)?;
        let intmethod = match intm_raw {
            Some(ref s) => IntMethod::parse(s)?,
            None => IntMethod::Mvaghermite,
        };
        let n_quad = match intpts_raw {
            Some(ref s) => s.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({s})")))?.max(2),
            None => 7,
        };

        let (meta, n_clust_opt, clust_var_opt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
            let dep_col = ds.column_index(&depvar_in)?;
            let depvar = ds.variables[dep_col].name.clone();
            let sel_col = ds.column_index(&sel_dep_in)?;
            let selvar = ds.variables[sel_col].name.clone();
            let pcol = ds.column_index(&ivar)?;
            let use_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
            let cl_col = match &vce {
                VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let clust_var_opt = match &vce {
                VceMode::Cluster(cv) => Some(cv.clone()),
                VceMode::Robust => Some(ivar.clone()),
                _ => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let raw_rows: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let (w_bare, w_terms) = expand_rhs_design(ds, w_rhs_toks, &raw_rows)?;
            let (s_bare, s_terms) = expand_rhs_design(ds, &sel_rhs_toks, &raw_rows)?;
            let has_cons_w = !noconstant;
            let mut w_term_names = w_bare;
            if has_cons_w { w_term_names.push("_cons".to_string()); }
            let mut s_term_names = s_bare;
            if has_cons_s { s_term_names.push("_cons".to_string()); }

            let mut pmap: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            for &r in &raw_rows {
                let cells = &ds.rows[r];
                let Some(pk) = cells.get(pcol).and_then(PanelKey::from_cell) else { continue; };
                if let Some(cc) = cl_col {
                    if cells.get(cc).and_then(PanelKey::from_cell).is_none() { continue; }
                }
                let Some(sv) = cells.get(sel_col).and_then(Cell::as_number) else { continue; };
                let is_sel = sv != 0.0;
                if is_sel && cells.get(dep_col).and_then(Cell::as_number).is_none() { continue; }
                if eval_x_sh(&w_terms, cells, has_cons_w, &[]).is_none() { continue; }
                if eval_x_sh(&s_terms, cells, has_cons_s, &[]).is_none() { continue; }
                pmap.entry(pk).or_default().push(r);
            }
            if pmap.is_empty() { return Err(rc_err(2000, "no observations")); }
            let (cl_ids, n_cl_val) = if use_rob {
                Self::build_nested_panel_clusters(ds, &pmap, cl_col)?
            } else {
                (Vec::new(), 0)
            };
            let mut sample_mask = vec![false; ds.row_count()];
            let mut panels_loc = Vec::with_capacity(pmap.len());
            let mut orig_rows = Vec::new();
            let mut y_vec = Vec::new();
            let mut sel_vec = Vec::new();
            let mut x_mat = Vec::new();
            let mut z_mat = Vec::new();
            let mut n_sel = 0usize;
            for grp in pmap.values() {
                let mut pl = Vec::with_capacity(grp.len());
                for &r in grp {
                    sample_mask[r] = true;
                    pl.push(orig_rows.len());
                    orig_rows.push(r);
                    let s_flag = ds.rows[r][sel_col].as_number().unwrap() != 0.0;
                    if s_flag { n_sel += 1; }
                    sel_vec.push(s_flag);
                    y_vec.push(if s_flag { ds.rows[r][dep_col].as_number() } else { None });
                    x_mat.push(eval_x_sh(&w_terms, &ds.rows[r], has_cons_w, &[]).unwrap());
                    z_mat.push(eval_x_sh(&s_terms, &ds.rows[r], has_cons_s, &[]).unwrap());
                }
                panels_loc.push(pl);
            }
            let n_obs = orig_rows.len();
            let n_groups = panels_loc.len();
            let g_min = panels_loc.iter().map(|g| g.len()).min().unwrap_or(0);
            let g_max = panels_loc.iter().map(|g| g.len()).max().unwrap_or(0);
            let g_avg = n_obs as f64 / n_groups as f64;
            let n_clust_opt = if use_rob { Some(n_cl_val) } else { None };
            let res = fit_xtheckman(
                &panels_loc, &y_vec, &sel_vec, &x_mat, &z_mat,
                has_cons_w, has_cons_s, norecorr, intmethod, n_quad,
                if use_rob { Some(&cl_ids) } else { None }, n_cl_val,
            )?;
            let mut full_param_names = Vec::new();
            for tn in &w_term_names { full_param_names.push(format!("{depvar}:{tn}")); }
            for tn in &s_term_names { full_param_names.push(format!("{selvar}:{tn}")); }
            full_param_names.push(format!("/:var(e.{depvar})"));
            full_param_names.push(format!("/:corr(e.{selvar},e.{depvar})"));
            full_param_names.push(format!("/:var({depvar}[{ivar}])"));
            full_param_names.push(format!("/:var({selvar}[{ivar}])"));
            if !norecorr {
                full_param_names.push(format!("/:corr({selvar}[{ivar}],{depvar}[{ivar}])"));
            }
            let mut row_scores = HashMap::with_capacity(n_obs);
            for (loc, &or) in orig_rows.iter().enumerate() {
                row_scores.insert(or, res.obs_scores[loc].clone());
            }
            let meta = XtheckmanMeta {
                depvar, depvar_col: dep_col, selvar, ivar,
                w_term_names, w_terms, s_term_names, s_terms,
                has_cons_w, has_cons_s, norecorr, full_param_names,
                theta_full: res.theta_full, vcov_full: res.vcov_full, ses_full: res.ses_full,
                var_e: res.var_e, corr_e: res.corr_e, var_u1: res.var_u1, var_u2: res.var_u2, corr_u: res.corr_u,
                row_scores, sample_mask, n_obs,
                n_selected: n_sel, n_nonselected: n_obs - n_sel,
                n_groups, g_min, g_avg, g_max,
                ll: res.ll, chi2: res.chi2, df_m: res.df_m, p_val: res.p_val,
                intmethod, n_quad, converged: res.converged,
            };
            (meta, n_clust_opt, clust_var_opt)
        };

        let k_tot = meta.full_param_names.len();
        let k_aux = if meta.norecorr { 4 } else { 5 };
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("xtheckman".to_string()));
        e_map.insert("ivar".to_string(), Cell::String(meta.ivar.clone()));
        e_map.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        e_map.insert("reintmethod".to_string(), Cell::String(meta.intmethod.as_str().to_string()));
        e_map.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        e_map.insert("N_g".to_string(), Cell::Number(meta.n_groups as f64));
        e_map.insert("N_selected".to_string(), Cell::Number(meta.n_selected as f64));
        e_map.insert("N_nonselected".to_string(), Cell::Number(meta.n_nonselected as f64));
        e_map.insert("df_m".to_string(), Cell::Number(meta.df_m as f64));
        e_map.insert("k_aux".to_string(), Cell::Number(k_aux as f64));
        e_map.insert("k_dv".to_string(), Cell::Number(2.0));
        e_map.insert("n_requad".to_string(), Cell::Number(meta.n_quad as f64));
        e_map.insert("g_min".to_string(), Cell::Number(meta.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(meta.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(meta.g_max as f64));
        e_map.insert("ll".to_string(), Cell::Number(meta.ll));
        e_map.insert("chi2".to_string(), Cell::Number(meta.chi2));
        e_map.insert("p".to_string(), Cell::Number(meta.p_val));
        e_map.insert("k".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("rank".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("converged".to_string(), Cell::Number(if meta.converged { 1.0 } else { 0.0 }));
        match &vce {
            VceMode::Robust => {
                e_map.insert("vce".to_string(), Cell::String("robust".to_string()));
                e_map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            VceMode::Cluster(_) => {
                e_map.insert("vce".to_string(), Cell::String("cluster".to_string()));
                e_map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            _ => {
                e_map.insert("vce".to_string(), Cell::String("oim".to_string()));
            }
        }
        if let Some(nc) = n_clust_opt {
            e_map.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if let Some(ref cv) = clust_var_opt {
            e_map.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }

        let mut b_mat = StataMatrix::new(1, k_tot, meta.theta_full.clone());
        let mut col_eqs = Vec::with_capacity(k_tot);
        let mut col_names = Vec::with_capacity(k_tot);
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, pn) in meta.full_param_names.iter().enumerate() {
            b_map.insert(pn.clone(), meta.theta_full[j]);
            se_map.insert(pn.clone(), meta.ses_full[j]);
            if let Some((eq, nm)) = pn.split_once(':') {
                col_eqs.push(eq.to_string());
                col_names.push(nm.to_string());
            } else {
                col_eqs.push("_".to_string());
                col_names.push(pn.clone());
            }
        }
        b_mat.col_eqs = col_eqs.clone();
        b_mat.col_names = col_names.clone();
        let mut v_flat = Vec::with_capacity(k_tot * k_tot);
        for r in &meta.vcov_full { v_flat.extend_from_slice(r); }
        let mut v_mat = StataMatrix::new(k_tot, k_tot, v_flat);
        v_mat.row_eqs = col_eqs.clone();
        v_mat.row_names = col_names.clone();
        v_mat.col_eqs = col_eqs;
        v_mat.col_names = col_names;

        let fitted = FittedRegression {
            kind: ModelKind::Heckman,
            depvar_col: meta.depvar_col,
            depvar_name: meta.depvar.clone(),
            term_names: meta.full_param_names.clone(),
            terms: meta.w_terms.clone(),
            coefs: meta.theta_full.clone(),
            ses: meta.ses_full.clone(),
            vcov: meta.vcov_full.clone(),
            noconstant: !meta.has_cons_w,
            sample_mask: meta.sample_mask.clone(),
            n_obs: meta.n_obs,
            df_m: meta.df_m,
            df_r: 0, df_a: None, absvar: None,
            mss: 0.0, rss: 0.0, r2: 0.0, r2_a: 0.0, rmse: 0.0, f_stat: None,
            ll: Some(meta.ll), ll_0: None, chi2: Some(meta.chi2), r2_p: None,
            rank: k_tot, vce, n_clust: n_clust_opt,
            offset_col: None, offset_is_log: false,
            categories: Vec::new(), base_outcome: None, extra_e: e_map.clone(),
        };
        self.clear_xt_est_state();
        self.e_results = e_map;
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(meta.sample_mask.clone());
        self.last_regression = Some(fitted);
        let eff_level_hk = level_opt.unwrap_or(self.level);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_hk));
        self.r_matrices.insert("table".to_string(), build_r_table_sh(&meta.full_param_names, &meta.theta_full, &meta.ses_full, eff_level_hk, 0));
        self.last_xtheckman = Some(meta.clone());

        if !quiet {
            let vt = self
                .e_results
                .get("vcetype")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None });
            print_xtheckman_output(&meta, eff_level_hk, vt, n_clust_opt, clust_var_opt.as_deref());
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xtheckman_predict(&mut self, rest: &str) -> Result<bool, String> {
        let cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        if cmd != "xtheckman" { return Ok(false); }
        let Some(meta) = self.last_xtheckman.clone() else { return Ok(false); };
        let (main_raw, options) = split_comma(rest.trim());
        let (vars_raw, qualifiers) = split_qualifiers(main_raw)?;
        let mut stat = "xb".to_string();
        let mut b_lo = f64::NEG_INFINITY;
        let mut b_hi = f64::INFINITY;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["pr"]) {
                let (a, b) = parse_bounds_sh(&inner)?;
                b_lo = a; b_hi = b; stat = "pr".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["e"]) {
                let (a, b) = parse_bounds_sh(&inner)?;
                b_lo = a; b_hi = b; stat = "e".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["ystar"]) {
                let (a, b) = parse_bounds_sh(&inner)?;
                b_lo = a; b_hi = b; stat = "ystar".to_string();
            } else if matches!(low.as_str(), "xb" | "xbsel" | "psel" | "ycond" | "scores" | "score") {
                stat = if low == "score" { "scores".to_string() } else { low };
            } else if matches!(low.as_str(), "nooffset" | "nooff") {
                // accepted per [XT] xtheckman postestimation
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (vtype, toks) = super::parse_xt_predict_vars(&vars_raw)?;
        if stat != "scores" && toks.len() > 1 {
            return Err(rc_err(103, "too many variables specified"));
        }
        let out_names: Vec<String> = if stat == "scores" {
            if toks.len() == 1 && toks[0].ends_with('*') {
                let stub = toks[0].trim_end_matches('*');
                if stub.is_empty() {
                    return Err(rc_err(198, "invalid stub* in predict ..., scores"));
                }
                vec![format!("{stub}1"), format!("{stub}2")]
            } else if toks.len() < 2 {
                return Err(rc_err(102, "too few variables specified (scores requires 2 newvars or stub*)"));
            } else if toks.len() > 2 {
                return Err(rc_err(103, "too many variables specified (scores produces 2 variables)"));
            } else {
                toks
            }
        } else {
            if toks.len() != 1 {
                return Err(rc_err(103, "too many variables specified"));
            }
            toks
        };

        let p_w = meta.w_term_names.len();
        let p_s = meta.s_term_names.len();
        let sd_y = (meta.var_u1 + meta.var_e).sqrt();
        let sd_s = (meta.var_u2 + 1.0).sqrt();
        let cov_ys = meta.corr_u * meta.var_u1.sqrt() * meta.var_u2.sqrt() + meta.corr_e * meta.var_e.sqrt();

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let n_rows = ds.row_count();
        let mut cols = vec![vec![Cell::Missing; n_rows]; out_names.len()];
        for r in 0..n_rows {
            if !mask[r] { continue; }
            if stat == "scores" {
                if let Some(sc) = meta.row_scores.get(&r) {
                    for (j, col) in cols.iter_mut().enumerate() {
                        if let Some(&v) = sc.get(j) { col[r] = Cell::Number(v); }
                    }
                }
                continue;
            }
            let cells = &ds.rows[r];
            let (Some(x), Some(z)) = (eval_x_sh(&meta.w_terms, cells, meta.has_cons_w, &[]), eval_x_sh(&meta.s_terms, cells, meta.has_cons_s, &[])) else { continue; };
            let xb: f64 = (0..p_w).map(|j| x[j] * meta.theta_full[j]).sum();
            let zb: f64 = (0..p_s).map(|j| z[j] * meta.theta_full[p_w + j]).sum();
            let val = match stat.as_str() {
                "xb" => xb,
                "xbsel" => zb,
                "psel" => normal_cdf(zb / sd_s),
                "ycond" => {
                    let arg = zb / sd_s;
                    let mills = (normal_log_pdf(arg) - normal_cdf(arg).max(1e-300).ln()).exp();
                    xb + (cov_ys / sd_s) * mills
                }
                "pr" | "e" | "ystar" => trunc_cens_sh(&stat, xb, sd_y, b_lo, b_hi),
                _ => xb,
            };
            if val.is_finite() { cols[0][r] = Cell::Number(val); }
        }
        let ds_mut = self.dataset.as_mut().unwrap();
        for (nm, data) in out_names.iter().zip(cols.drain(..)) {
            if ds_mut.variable_index(nm).is_some() { return Err(rc_err(110, format!("variable {nm} already defined"))); }
            ds_mut.add_variable(nm.clone(), vtype, data)?;
        }
        Ok(true)
    }

    pub(in crate::interpreter) fn exec_xtheckman_margins(&mut self, rest: &str, quiet: bool) -> Result<bool, String> {
        let cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        if cmd != "xtheckman" { return Ok(false); }
        let Some(meta) = self.last_xtheckman.clone() else { return Ok(false); };
        let (main_raw, options) = split_comma(rest.trim());
        let (main_s, qualifiers) = split_qualifiers(main_raw)?;
        let main_vars = split_names(main_s.trim());
        let opts = super::parse_xt_margins_opts(options, false, false)?;
        let eff_level = opts.level.unwrap_or(self.level);
        let predict_raw = opts.predict_raw;
        let at_clauses = opts.at_clauses;
        let dydx_raw = opts.dydx_raw;
        let (stat, b_lo, b_hi) = if let Some(ref pr) = predict_raw {
            if let Some(inner) = parse_paren_option(pr, &["pr"]) {
                let (a, b) = parse_bounds_sh(&inner)?; ("pr".to_string(), a, b)
            } else if let Some(inner) = parse_paren_option(pr, &["e"]) {
                let (a, b) = parse_bounds_sh(&inner)?; ("e".to_string(), a, b)
            } else if let Some(inner) = parse_paren_option(pr, &["ystar"]) {
                let (a, b) = parse_bounds_sh(&inner)?; ("ystar".to_string(), a, b)
            } else {
                (pr.trim().to_ascii_lowercase(), f64::NEG_INFINITY, f64::INFINITY)
            }
        } else { ("xb".to_string(), f64::NEG_INFINITY, f64::INFINITY) };
        if !matches!(stat.as_str(), "xb" | "xbsel" | "psel" | "ycond" | "pr" | "e" | "ystar") {
            return Err(rc_err(
                198,
                format!("option predict({stat}) not allowed with margins after xtheckman"),
            ));
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
        let rows = self.select_xt_margins_rows(ds, &qualifiers, &meta.sample_mask, opts.noesample)?;
        let n_obs = rows.len();
        let p_w = meta.w_term_names.len();
        let p_s = meta.s_term_names.len();
        let aux_off = p_w + p_s;
        let full_dim = meta.theta_full.len();

        let is_fac_var = |vname: &str| -> bool {
            let vl = vname.to_ascii_lowercase();
            meta.w_term_names.iter().chain(meta.s_term_names.iter()).any(|tn| {
                tn.split('#').any(|pt| {
                    pt.split_once('.').is_some_and(|(pfx, vn)| {
                        !pfx.eq_ignore_ascii_case("c") && vn.eq_ignore_ascii_case(&vl)
                    })
                })
            })
        };

        let atm_w = if opts.atmeans {
            Some(super::AtmeansCtx::build(ds, &meta.w_terms, &rows))
        } else {
            None
        };
        let atm_s = if opts.atmeans {
            Some(super::AtmeansCtx::build(ds, &meta.s_terms, &rows))
        } else {
            None
        };
        let eval_xz = |th: &[f64], x: &[f64], z: &[f64]| -> f64 {
            let var_e = th[aux_off].max(1e-15);
            let corr_e = th[aux_off + 1].clamp(-0.999999, 0.999999);
            let var_u1 = th[aux_off + 2].max(0.0);
            let var_u2 = th[aux_off + 3].max(0.0);
            let corr_u = if meta.norecorr {
                0.0
            } else {
                th[aux_off + 4].clamp(-0.999999, 0.999999)
            };
            let sd_y = (var_u1 + var_e).sqrt();
            let sd_s = (var_u2 + 1.0).sqrt();
            let cov_ys = corr_u * var_u1.sqrt() * var_u2.sqrt() + corr_e * var_e.sqrt();
            let xb: f64 = (0..p_w).map(|j| x[j] * th[j]).sum();
            let zb: f64 = (0..p_s).map(|j| z[j] * th[p_w + j]).sum();
            match stat.as_str() {
                "xb" => xb,
                "xbsel" => zb,
                "psel" => normal_cdf(zb / sd_s),
                "ycond" => {
                    let arg = zb / sd_s;
                    let mills = (normal_log_pdf(arg) - normal_cdf(arg).max(1e-300).ln()).exp();
                    xb + (cov_ys / sd_s) * mills
                }
                "pr" | "e" | "ystar" => trunc_cens_sh(&stat, xb, sd_y, b_lo, b_hi),
                _ => xb,
            }
        };
        let eval_obs = |th: &[f64], r: usize, ovs: &[(usize, f64)]| -> Option<f64> {
            let cells = &ds.rows[r];
            let x = eval_x_sh(&meta.w_terms, cells, meta.has_cons_w, ovs)?;
            let z = eval_x_sh(&meta.s_terms, cells, meta.has_cons_s, ovs)?;
            Some(eval_xz(th, &x, &z))
        };

        let eval_avg = |th: &[f64], ovs: &[(usize, f64)]| -> f64 {
            if let (Some(cw), Some(cs)) = (&atm_w, &atm_s) {
                let x = super::eval_x_atmeans(cw, &meta.w_terms, meta.has_cons_w, ovs);
                let z = super::eval_x_atmeans(cs, &meta.s_terms, meta.has_cons_s, ovs);
                return eval_xz(th, &x, &z);
            }
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for &r in &rows {
                if let Some(v) = eval_obs(th, r, ovs) {
                    sum += v;
                    cnt += 1;
                }
            }
            sum / (cnt.max(1) as f64)
        };

        enum HkSpec {
            At(Vec<(usize, f64)>, String),
            DydxCont(Vec<(usize, f64)>, usize, String),
            DydxFac(Vec<(usize, f64)>, usize, f64, f64, String),
        }
        let at_scenarios = super::expand_at_clauses(ds, &at_clauses)?;
        let ml_levels = super::expand_marginlist_levels(ds, &main_vars, &rows)?;
        let ctx_scenarios: Vec<(Vec<(usize, f64)>, String)> =
            match (at_scenarios.is_empty(), ml_levels.is_empty()) {
                (true, true) => vec![(Vec::new(), "_cons".to_string())],
                (false, true) => at_scenarios,
                (true, false) => ml_levels,
                (false, false) => {
                    let mut out = Vec::with_capacity(at_scenarios.len() * ml_levels.len());
                    for (ov_a, la) in &at_scenarios {
                        for (ov_m, lm) in &ml_levels {
                            let mut ov = ov_a.clone();
                            ov.extend_from_slice(ov_m);
                            out.push((ov, format!("{la}#{lm}")));
                        }
                    }
                    out
                }
            };
        let mut specs: Vec<HkSpec> = Vec::new();
        if let Some(ref dv_raw) = dydx_raw {
            let rt = dv_raw.trim();
            let dvs = if rt == "*" || rt.eq_ignore_ascii_case("_all") {
                let mut seen: Vec<String> = Vec::new();
                for tn in meta.w_term_names.iter().chain(meta.s_term_names.iter()) {
                    if tn == "_cons" {
                        continue;
                    }
                    for pt in tn.split('#') {
                        let vn = pt.split_once('.').map(|(_, v)| v).unwrap_or(pt).trim();
                        if !vn.is_empty() && !seen.iter().any(|s| s.eq_ignore_ascii_case(vn)) {
                            seen.push(vn.to_string());
                        }
                    }
                }
                seen
            } else {
                split_names(rt)
            };
            for dv in dvs {
                let col = ds.column_index(&dv)?;
                if is_fac_var(&dv) {
                    let all_tn: Vec<String> = meta
                        .w_term_names
                        .iter()
                        .chain(meta.s_term_names.iter())
                        .cloned()
                        .collect();
                    let (base, non_base) =
                        super::factor_levels_for_dydx(ds, col, &rows, &all_tn, &dv);
                    for lv in non_base {
                        let ls = super::fmt_margin_num(lv);
                        for (si, (ctx_ov, ctx_l)) in ctx_scenarios.iter().enumerate() {
                            let lbl = if ctx_scenarios.len() == 1 && ctx_l == "_cons" {
                                format!("{ls}.{dv}")
                            } else {
                                format!("{}.{ls}.{dv}", si + 1)
                            };
                            specs.push(HkSpec::DydxFac(ctx_ov.clone(), col, base, lv, lbl));
                        }
                    }
                } else {
                    for (si, (ctx_ov, ctx_l)) in ctx_scenarios.iter().enumerate() {
                        let lbl = if ctx_scenarios.len() == 1 && ctx_l == "_cons" {
                            dv.clone()
                        } else {
                            format!("{}.{dv}", si + 1)
                        };
                        specs.push(HkSpec::DydxCont(ctx_ov.clone(), col, lbl));
                    }
                }
            }
        } else {
            for (ov, lbl) in ctx_scenarios {
                specs.push(HkSpec::At(ov, lbl));
            }
        }

        let eval_vec = |th: &[f64]| -> Vec<f64> {
            specs
                .iter()
                .map(|sp| match sp {
                    HkSpec::At(ov, _) => eval_avg(th, ov),
                    HkSpec::DydxFac(ctx_ov, col, b0, b1, _) => {
                        let mut ov1 = ctx_ov.clone();
                        ov1.push((*col, *b1));
                        let mut ov0 = ctx_ov.clone();
                        ov0.push((*col, *b0));
                        eval_avg(th, &ov1) - eval_avg(th, &ov0)
                    }
                    HkSpec::DydxCont(ctx_ov, col, _) => {
                        if let (Some(cw), Some(cs)) = (&atm_w, &atm_s) {
                            let cv = ctx_ov
                                .iter()
                                .rev()
                                .find(|&&(c, _)| c == *col)
                                .map(|&(_, v)| v)
                                .unwrap_or_else(|| {
                                    let wm = cw.col_mean(*col);
                                    if wm != 0.0 { wm } else { cs.col_mean(*col) }
                                });
                            let h = 1e-5 * (1.0 + cv.abs());
                            let mut ov_p = ctx_ov.clone();
                            ov_p.push((*col, cv + h));
                            let mut ov_m = ctx_ov.clone();
                            ov_m.push((*col, cv - h));
                            let xp = super::eval_x_atmeans(cw, &meta.w_terms, meta.has_cons_w, &ov_p);
                            let zp = super::eval_x_atmeans(cs, &meta.s_terms, meta.has_cons_s, &ov_p);
                            let xm = super::eval_x_atmeans(cw, &meta.w_terms, meta.has_cons_w, &ov_m);
                            let zm = super::eval_x_atmeans(cs, &meta.s_terms, meta.has_cons_s, &ov_m);
                            (eval_xz(th, &xp, &zp) - eval_xz(th, &xm, &zm)) / (2.0 * h)
                        } else {
                            let mut sum = 0.0;
                            let mut cnt = 0usize;
                            for &r in &rows {
                                let Some(cv) = ctx_ov
                                    .iter()
                                    .rev()
                                    .find(|&&(c, _)| c == *col)
                                    .map(|&(_, v)| v)
                                    .or_else(|| ds.rows[r][*col].as_number())
                                else {
                                    continue;
                                };
                                let h = 1e-5 * (1.0 + cv.abs());
                                let mut ov_p = ctx_ov.clone();
                                ov_p.push((*col, cv + h));
                                let mut ov_m = ctx_ov.clone();
                                ov_m.push((*col, cv - h));
                                if let (Some(fp), Some(fm)) = (
                                    eval_obs(th, r, &ov_p),
                                    eval_obs(th, r, &ov_m),
                                ) {
                                    sum += (fp - fm) / (2.0 * h);
                                    cnt += 1;
                                }
                            }
                            sum / (cnt.max(1) as f64)
                        }
                    }
                })
                .collect()
        };

        let names: Vec<String> = specs
            .iter()
            .map(|sp| match sp {
                HkSpec::At(_, l)
                | HkSpec::DydxCont(_, _, l)
                | HkSpec::DydxFac(_, _, _, _, l) => l.clone(),
            })
            .collect();
        let vals = eval_vec(&meta.theta_full);
        let m_len = vals.len();
        let (v_out, ses) = if opts.nose {
            (vec![vec![0.0; m_len]; m_len], vec![0.0; m_len])
        } else {
            let mut jac = vec![vec![0.0; full_dim]; m_len];
            let mut th = meta.theta_full.clone();
            for j in 0..full_dim {
                let o = th[j];
                let h = 1e-6 * (1.0 + o.abs());
                let hm = if j >= aux_off && !matches!(j - aux_off, 1 | 4) && o - h <= 1e-12 {
                    0.5 * o.max(1e-10)
                } else {
                    h
                };
                th[j] = o + h;
                let fp = eval_vec(&th);
                th[j] = o - hm;
                let fm = eval_vec(&th);
                th[j] = o;
                for a in 0..m_len {
                    jac[a][j] = (fp[a] - fm[a]) / (h + hm);
                }
            }
            let mut v_out = vec![vec![0.0; m_len]; m_len];
            for a in 0..m_len {
                for b in 0..m_len {
                    let mut s = 0.0;
                    for i in 0..full_dim {
                        for j in 0..full_dim {
                            s += jac[a][i] * meta.vcov_full[i][j] * jac[b][j];
                        }
                    }
                    v_out[a][b] = s;
                }
            }
            let ses: Vec<f64> = (0..m_len).map(|i| v_out[i][i].max(0.0).sqrt()).collect();
            (v_out, ses)
        };
        let mut b_mat = StataMatrix::new(1, m_len, vals.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = names.clone();
        let mut v_flat = Vec::with_capacity(m_len * m_len);
        for r in &v_out {
            v_flat.extend_from_slice(r);
        }
        let mut v_mat = StataMatrix::new(m_len, m_len, v_flat);
        v_mat.row_names = names.clone();
        v_mat.col_names = names.clone();
        self.r_results.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_results.insert("level".to_string(), Cell::Number(eff_level));
        self.r_matrices.insert("b".to_string(), b_mat);
        self.r_matrices.insert("V".to_string(), v_mat);
        self.r_matrices.insert("table".to_string(), build_r_table_sh(&names, &vals, &ses, eff_level, 0));
        if !quiet {
            let title = if dydx_raw.is_some() {
                "Average marginal effects"
            } else {
                "Predictive margins"
            };
            let vce_lbl = self
                .e_results
                .get("vcetype")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .filter(|s| !s.is_empty())
                .unwrap_or("OIM");
            let expr_str = if matches!(stat.as_str(), "pr" | "e" | "ystar") {
                let lo_s = if b_lo.is_finite() { fmt_sh(b_lo) } else { ".".to_string() };
                let hi_s = if b_hi.is_finite() { fmt_sh(b_hi) } else { ".".to_string() };
                format!("predict({stat}({lo_s},{hi_s}))")
            } else {
                format!("predict({stat})")
            };
            let has_fac = specs.iter().any(|sp| matches!(sp, HkSpec::DydxFac(..)));
            print_sh_margins_table(
                title,
                vce_lbl,
                &expr_str,
                dydx_raw.as_deref(),
                n_obs,
                &names,
                &vals,
                &ses,
                eff_level,
                opts.nose,
                has_fac,
            );
        }
        if opts.post {
            self.post_xt_margins_to_eclass(&names, &vals, &ses, &v_out, n_obs, eff_level);
        }
        Ok(true)
    }

    pub(in crate::interpreter) fn exec_xtstreg_margins(&mut self, rest: &str, quiet: bool) -> Result<bool, String> {
        let cmd2 = self.e_results.get("cmd2").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        if cmd2 != "xtstreg" { return Ok(false); }
        let Some(meta) = self.last_xtstreg.clone() else { return Ok(false); };
        let (main_raw, options) = split_comma(rest.trim());
        let (main_s, qualifiers) = split_qualifiers(main_raw)?;
        let opts = super::parse_xt_margins_opts(options, false, true)?;
        let eff_level = opts.level.unwrap_or(self.level);
        let predict_raw = opts.predict_raw;
        let at_clauses = opts.at_clauses;
        let dydx_raw = opts.dydx_raw;
        let nooffset = opts.nooffset;
        let stat = predict_raw
            .as_deref()
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_else(|| "mean".to_string());
        if matches!(stat.as_str(), "hazard0" | "surv0" | "stdp") {
            return Err(rc_err(198, format!("option predict({stat}) not allowed with margins after xtstreg")));
        }
        if !matches!(stat.as_str(), "mean" | "mean0" | "median" | "median0" | "xb" | "surv" | "hazard") {
            return Err(rc_err(198, format!("option predict({stat}) not allowed")));
        }

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
        let rows = self.select_xt_margins_rows(ds, &qualifiers, &meta.sample_mask, opts.noesample)?;
        let n_obs = rows.len();
        if n_obs == 0 { return Err(rc_err(2000, "no observations")); }
        let p_x = meta.term_names.len();
        let has_cons = !meta.noconstant;
        let has_aux = meta.aux_val.is_some();
        let s2_idx = p_x + usize::from(has_aux);
        let full_dim = meta.theta_full.len();
        let t_col = ds.variable_index("_t");
        let rule = gh_rule(meta.n_quad);

        let atm_ctx = if opts.atmeans {
            Some(super::AtmeansCtx::build(ds, &meta.terms, &rows))
        } else {
            None
        };
        let off_mean = if opts.atmeans && !nooffset {
            meta.offset_col
                .map(|oc| {
                    let mut s = 0.0;
                    let mut c = 0usize;
                    for &r in &rows {
                        if let Some(v) = ds.rows[r][oc].as_number() {
                            s += v;
                            c += 1;
                        }
                    }
                    if c > 0 { s / (c as f64) } else { 0.0 }
                })
                .unwrap_or(0.0)
        } else {
            0.0
        };
        let t_mean = if opts.atmeans {
            t_col
                .map(|tc| {
                    let mut s = 0.0;
                    let mut c = 0usize;
                    for &r in &rows {
                        if let Some(v) = ds.rows[r][tc].as_number() {
                            s += v;
                            c += 1;
                        }
                    }
                    if c > 0 { s / (c as f64) } else { 1.0 }
                })
                .unwrap_or(1.0)
        } else {
            1.0
        };
        let eval_st_x = |th: &[f64], x: &[f64], off: f64, t_obs: f64| -> f64 {
            let xb: f64 = (0..p_x).map(|j| x[j] * th[j]).sum::<f64>() + off;
            let aux = if has_aux { th[p_x] } else { 0.0 };
            let p_w = aux.exp();
            let s2u = if s2_idx < th.len() { th[s2_idx].max(0.0) } else { meta.sigma2_u };
            let su = s2u.sqrt();
            match stat.as_str() {
                "xb" => xb,
                "mean0" => match (meta.dist, meta.aft) {
                    (SurvDist::Exponential, false) => (-xb).exp(),
                    (SurvDist::Exponential, true) => xb.exp(),
                    (SurvDist::Weibull, false) => (-xb / p_w).exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                    (SurvDist::Weibull, true) => xb.exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                    (SurvDist::Lognormal, _) => (xb + 0.5 * p_w * p_w).exp(),
                    (SurvDist::Loglogistic, _) if p_w < 1.0 => {
                        xb.exp() * (std::f64::consts::PI * p_w) / (std::f64::consts::PI * p_w).sin()
                    }
                    _ => f64::NAN,
                },
                "mean" => {
                    let m0 = match (meta.dist, meta.aft) {
                        (SurvDist::Exponential, false) => (-xb).exp(),
                        (SurvDist::Exponential, true) => xb.exp(),
                        (SurvDist::Weibull, false) => (-xb / p_w).exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                        (SurvDist::Weibull, true) => xb.exp() * ln_gamma(1.0 + 1.0 / p_w).exp(),
                        (SurvDist::Lognormal, _) => (xb + 0.5 * p_w * p_w).exp(),
                        (SurvDist::Loglogistic, _) if p_w < 1.0 => {
                            xb.exp() * (std::f64::consts::PI * p_w) / (std::f64::consts::PI * p_w).sin()
                        }
                        _ => f64::NAN,
                    };
                    let fr = if meta.dist == SurvDist::Weibull && !meta.aft { 0.5 * s2u / (p_w * p_w) } else { 0.5 * s2u };
                    m0 * fr.exp()
                }
                "median0" => match (meta.dist, meta.aft) {
                    (SurvDist::Exponential, false) => 2.0_f64.ln() * (-xb).exp(),
                    (SurvDist::Exponential, true) => 2.0_f64.ln() * xb.exp(),
                    (SurvDist::Weibull, false) => (2.0_f64.ln() * (-xb).exp()).powf(1.0 / p_w),
                    (SurvDist::Weibull, true) => (2.0_f64.ln()).powf(1.0 / p_w) * xb.exp(),
                    (SurvDist::Lognormal | SurvDist::Loglogistic, _) => xb.exp(),
                },
                "median" => {
                    let med0 = match (meta.dist, meta.aft) {
                        (SurvDist::Exponential, false) => 2.0_f64.ln() * (-xb).exp(),
                        (SurvDist::Exponential, true) => 2.0_f64.ln() * xb.exp(),
                        (SurvDist::Weibull, false) => (2.0_f64.ln() * (-xb).exp()).powf(1.0 / p_w),
                        (SurvDist::Weibull, true) => (2.0_f64.ln()).powf(1.0 / p_w) * xb.exp(),
                        (SurvDist::Lognormal | SurvDist::Loglogistic, _) => xb.exp(),
                    };
                    let s_marg = |t: f64| -> f64 {
                        (0..rule.z.len())
                            .map(|m| rule.log_w[m].exp() * surv_s_at(meta.dist, meta.aft, t, xb + su * rule.z[m], aux))
                            .sum()
                    };
                    let mut lo = 0.0_f64;
                    let mut hi = med0.max(1e-6);
                    while s_marg(hi) > 0.5 && hi < 1e15 { hi *= 2.0; }
                    for _ in 0..60 {
                        let mid = 0.5 * (lo + hi);
                        if s_marg(mid) > 0.5 { lo = mid; } else { hi = mid; }
                    }
                    0.5 * (lo + hi)
                }
                "surv" => (0..rule.z.len()).map(|m| rule.log_w[m].exp() * surv_s_at(meta.dist, meta.aft, t_obs, xb + su * rule.z[m], aux)).sum(),
                "hazard" => (0..rule.z.len()).map(|m| rule.log_w[m].exp() * surv_h_at(meta.dist, meta.aft, t_obs, xb + su * rule.z[m], aux)).sum(),
                _ => xb,
            }
        };
        let eval_obs = |th: &[f64], r: usize, ovs: &[(usize, f64)]| -> Option<f64> {
            let cells = &ds.rows[r];
            let x = eval_x_sh(&meta.terms, cells, has_cons, ovs)?;
            let off = if !nooffset {
                if let Some(oc) = meta.offset_col {
                    cells.get(oc).and_then(Cell::as_number)?
                } else {
                    0.0
                }
            } else {
                0.0
            };
            let t_obs = t_col.and_then(|c| cells[c].as_number()).unwrap_or(1.0);
            Some(eval_st_x(th, &x, off, t_obs))
        };

        let eval_avg = |th: &[f64], ovs: &[(usize, f64)]| -> f64 {
            if let Some(ref ctx) = atm_ctx {
                let x = super::eval_x_atmeans(ctx, &meta.terms, has_cons, ovs);
                return eval_st_x(th, &x, off_mean, t_mean);
            }
            let mut s = 0.0;
            let mut c = 0usize;
            for &r in &rows {
                if let Some(v) = eval_obs(th, r, ovs) {
                    if v.is_finite() { s += v; c += 1; }
                }
            }
            if c > 0 { s / (c as f64) } else { f64::NAN }
        };

        let is_fac = |vn: &str| -> bool {
            let vl = vn.to_ascii_lowercase();
            meta.term_names.iter().any(|tn| {
                tn.split('#').any(|pt| {
                    pt.split_once('.').is_some_and(|(pfx, v)| !pfx.eq_ignore_ascii_case("c") && v.eq_ignore_ascii_case(&vl))
                })
            })
        };

        enum StSpec {
            At(Vec<(usize, f64)>, String),
            DydxCont(Vec<(usize, f64)>, usize, String),
            DydxFac(Vec<(usize, f64)>, usize, f64, f64, String),
        }
        let mlist = split_names(main_s.trim());
        let at_scenarios = super::expand_at_clauses(ds, &at_clauses)?;
        let ml_levels = super::expand_marginlist_levels(ds, &mlist, &rows)?;
        let ctx_scenarios: Vec<(Vec<(usize, f64)>, String)> =
            match (at_scenarios.is_empty(), ml_levels.is_empty()) {
                (true, true) => vec![(Vec::new(), "_cons".to_string())],
                (false, true) => at_scenarios,
                (true, false) => ml_levels,
                (false, false) => {
                    let mut out = Vec::with_capacity(at_scenarios.len() * ml_levels.len());
                    for (ov_a, la) in &at_scenarios {
                        for (ov_m, lm) in &ml_levels {
                            let mut ov = ov_a.clone();
                            ov.extend_from_slice(ov_m);
                            out.push((ov, format!("{la}#{lm}")));
                        }
                    }
                    out
                }
            };
        let mut specs: Vec<StSpec> = Vec::new();
        if let Some(ref dv_raw) = dydx_raw {
            let rt = dv_raw.trim();
            let dvs = if rt == "*" || rt.eq_ignore_ascii_case("_all") {
                let mut seen: Vec<String> = Vec::new();
                for tn in &meta.term_names {
                    if tn == "_cons" { continue; }
                    for pt in tn.split('#') {
                        let vn = pt.split_once('.').map(|(_, v)| v).unwrap_or(pt).trim();
                        if !vn.is_empty() && !seen.iter().any(|s| s.eq_ignore_ascii_case(vn)) {
                            seen.push(vn.to_string());
                        }
                    }
                }
                seen
            } else {
                split_names(rt)
            };
            for dv in dvs {
                let col = ds.column_index(&dv)?;
                if is_fac(&dv) {
                    let (b0, non_base) =
                        super::factor_levels_for_dydx(ds, col, &rows, &meta.term_names, &dv);
                    for lv in non_base {
                        let ls = super::fmt_margin_num(lv);
                        for (si, (ctx_ov, ctx_l)) in ctx_scenarios.iter().enumerate() {
                            let lbl = if ctx_scenarios.len() == 1 && ctx_l == "_cons" {
                                format!("{ls}.{dv}")
                            } else {
                                format!("{}.{ls}.{dv}", si + 1)
                            };
                            specs.push(StSpec::DydxFac(ctx_ov.clone(), col, b0, lv, lbl));
                        }
                    }
                } else {
                    for (si, (ctx_ov, ctx_l)) in ctx_scenarios.iter().enumerate() {
                        let lbl = if ctx_scenarios.len() == 1 && ctx_l == "_cons" {
                            dv.clone()
                        } else {
                            format!("{}.{dv}", si + 1)
                        };
                        specs.push(StSpec::DydxCont(ctx_ov.clone(), col, lbl));
                    }
                }
            }
        } else {
            for (ov, lbl) in ctx_scenarios {
                specs.push(StSpec::At(ov, lbl));
            }
        }

        let eval_vec = |th: &[f64]| -> Vec<f64> {
            specs.iter().map(|sp| match sp {
                StSpec::At(ov, _) => eval_avg(th, ov),
                StSpec::DydxFac(ctx_ov, col, b0, b1, _) => {
                    let mut ov1 = ctx_ov.clone();
                    ov1.push((*col, *b1));
                    let mut ov0 = ctx_ov.clone();
                    ov0.push((*col, *b0));
                    eval_avg(th, &ov1) - eval_avg(th, &ov0)
                }
                StSpec::DydxCont(ctx_ov, col, _) => {
                    if let Some(ref ctx) = atm_ctx {
                        let cv = ctx_ov
                            .iter()
                            .rev()
                            .find(|&&(c, _)| c == *col)
                            .map(|&(_, v)| v)
                            .unwrap_or_else(|| ctx.col_mean(*col));
                        let h = 1e-5 * (1.0 + cv.abs());
                        let mut ov_p = ctx_ov.clone();
                        ov_p.push((*col, cv + h));
                        let mut ov_m = ctx_ov.clone();
                        ov_m.push((*col, cv - h));
                        let xp = super::eval_x_atmeans(ctx, &meta.terms, has_cons, &ov_p);
                        let xm = super::eval_x_atmeans(ctx, &meta.terms, has_cons, &ov_m);
                        (eval_st_x(th, &xp, off_mean, t_mean) - eval_st_x(th, &xm, off_mean, t_mean)) / (2.0 * h)
                    } else {
                        let mut sum = 0.0;
                        let mut cnt = 0usize;
                        for &r in &rows {
                            let Some(cv) = ctx_ov
                                .iter()
                                .rev()
                                .find(|&&(c, _)| c == *col)
                                .map(|&(_, v)| v)
                                .or_else(|| ds.rows[r][*col].as_number())
                            else {
                                continue;
                            };
                            let h = 1e-5 * (1.0 + cv.abs());
                            let mut ov_p = ctx_ov.clone();
                            ov_p.push((*col, cv + h));
                            let mut ov_m = ctx_ov.clone();
                            ov_m.push((*col, cv - h));
                            if let (Some(fp), Some(fm)) = (
                                eval_obs(th, r, &ov_p),
                                eval_obs(th, r, &ov_m),
                            ) {
                                sum += (fp - fm) / (2.0 * h);
                                cnt += 1;
                            }
                        }
                        if cnt > 0 { sum / (cnt as f64) } else { f64::NAN }
                    }
                }
            }).collect()
        };

        let names: Vec<String> = specs.iter().map(|sp| match sp {
            StSpec::At(_, l) | StSpec::DydxCont(_, _, l) | StSpec::DydxFac(_, _, _, _, l) => l.clone(),
        }).collect();
        let vals = eval_vec(&meta.theta_full);
        let m_len = vals.len();
        let (v_out, ses) = if opts.nose {
            (vec![vec![0.0; m_len]; m_len], vec![0.0; m_len])
        } else {
            let mut jac = vec![vec![0.0; full_dim]; m_len];
            let mut th = meta.theta_full.clone();
            for j in 0..full_dim {
                let o = th[j];
                let h = 1e-6 * (1.0 + o.abs());
                let hm = if j == s2_idx && o - h <= 0.0 { 0.5 * o.max(1e-10) } else { h };
                th[j] = o + h; let fp = eval_vec(&th);
                th[j] = o - hm; let fm = eval_vec(&th);
                th[j] = o;
                for a in 0..m_len {
                    jac[a][j] = (fp[a] - fm[a]) / (h + hm);
                }
            }
            let mut v_out = vec![vec![0.0; m_len]; m_len];
            for a in 0..m_len {
                for b in 0..m_len {
                    let mut s = 0.0;
                    for i in 0..full_dim {
                        for j in 0..full_dim {
                            s += jac[a][i] * meta.vcov_full[i][j] * jac[b][j];
                        }
                    }
                    v_out[a][b] = s;
                }
            }
            let ses: Vec<f64> = (0..m_len).map(|i| v_out[i][i].max(0.0).sqrt()).collect();
            (v_out, ses)
        };
        let mut b_mat = StataMatrix::new(1, m_len, vals.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = names.clone();
        let mut v_flat = Vec::with_capacity(m_len * m_len);
        for r in &v_out { v_flat.extend_from_slice(r); }
        let mut v_mat = StataMatrix::new(m_len, m_len, v_flat);
        v_mat.row_names = names.clone();
        v_mat.col_names = names.clone();
        self.r_results.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_results.insert("level".to_string(), Cell::Number(eff_level));
        self.r_matrices.insert("b".to_string(), b_mat);
        self.r_matrices.insert("V".to_string(), v_mat);
        self.r_matrices.insert("table".to_string(), build_r_table_sh(&names, &vals, &ses, eff_level, 0));
        if !quiet {
            let title = if dydx_raw.is_some() { "Average marginal effects" } else { "Predictive margins" };
            let vce_lbl = self
                .e_results
                .get("vcetype")
                .and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None })
                .filter(|s| !s.is_empty())
                .unwrap_or("OIM");
            let has_fac = specs.iter().any(|sp| matches!(sp, StSpec::DydxFac(..)));
            print_sh_margins_table(
                title,
                vce_lbl,
                &format!("predict({stat})"),
                dydx_raw.as_deref(),
                n_obs,
                &names,
                &vals,
                &ses,
                eff_level,
                opts.nose,
                has_fac,
            );
        }
        if opts.post {
            self.post_xt_margins_to_eclass(&names, &vals, &ses, &v_out, n_obs, eff_level);
        }
        Ok(true)
    }
}
