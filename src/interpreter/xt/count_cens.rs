#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for Wave 6 count & censored `[XT]` commands:
//! - `xtnbreg` (RE Beta, FE conditional HHG, PA via `xtgee`) + `predict` + `margins`
//! - `xtpoisson` (RE Gamma, RE Gaussian `normal`, FE, PA via `xtgee`) + `predict`
//! - `xttobit` / `xtintreg` (unified Gaussian RE censored/interval) + `predict` + `margins`

use std::collections::{BTreeMap, HashMap};

use super::*;
use crate::output::println;
use crate::bma::ln_gamma;
use crate::dataset::{Cell, Dataset};
use crate::regression::{
    chi2_sf, expand_rhs_design, fit_xtpoisson_fe, fit_xtpoisson_re, normal_cdf, normal_inv_cdf,
    DesignTerm, FittedRegression, ModelKind, VceMode,
};
use crate::xt::count_cens_surv::{
    fit_xt_re_intreg, fit_xtnbreg_fe, fit_xtnbreg_re, fit_xtpoisson_re_normal, ObsCens,
};
use crate::xt::{IntMethod, PanelKey, QuadchkSpec};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(in crate::interpreter) struct XtCountCensMeta {
    pub cmd: String, // "xtnbreg", "xtpoisson", "xttobit", "xtintreg"
    pub model: String, // "re", "fe", "re_normal", "pa"
    pub depvar: String,
    pub depvar_col: usize,
    pub ivar: String,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub noconstant: bool,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub offset_name: Option<String>,
    pub theta_full: Vec<f64>,
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub sample_mask: Vec<bool>,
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
    // xtnbreg RE
    pub r_val: f64,
    pub s_val: f64,
    // xttobit / xtintreg
    pub sigma_u: f64,
    pub sigma_e: f64,
    pub rho: f64,
    pub rho_se: f64,
    pub n_unc: usize,
    pub n_lc: usize,
    pub n_rc: usize,
    pub n_int: usize,
    pub ll_lim: Option<f64>,
    pub ul_lim: Option<f64>,
    pub intmethod: IntMethod,
    pub n_quad: usize,
    pub converged: bool,
}

fn fmt_g_cc(v: f64) -> String {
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

fn eval_x_cc(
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

fn build_r_table_cc(
    names: &[String],
    vals: &[f64],
    ses: &[f64],
    level: f64,
    eform_p: usize, // number of leading params to exponentiate
) -> StataMatrix {
    let k = names.len();
    let zcrit = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
    let mut data = vec![0.0_f64; 9 * k];
    for j in 0..k {
        let b = vals[j];
        let se = ses[j];
        let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
        let (e_o, s_o, lo, hi) = if j < eform_p {
            let eb = b.exp();
            (eb, eb * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        } else {
            (b, se, b - zcrit * se, b + zcrit * se)
        };
        data[j] = e_o;
        data[k + j] = s_o;
        data[2 * k + j] = z;
        data[3 * k + j] = p;
        data[4 * k + j] = lo;
        data[5 * k + j] = hi;
        data[6 * k + j] = f64::NAN;
        data[7 * k + j] = zcrit;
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

fn pois_pmf(k: usize, mu: f64) -> f64 {
    if mu <= 0.0 || !mu.is_finite() {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    let kf = k as f64;
    (kf * mu.ln() - mu - ln_gamma(kf + 1.0)).exp()
}

fn nb_re_pmf(k: usize, mu: f64, delta: f64) -> f64 {
    if delta <= 0.0 || mu <= 0.0 || !mu.is_finite() {
        return 0.0;
    }
    let lp = -(1.0 + delta).ln();
    let lq = delta.ln() - (1.0 + delta).ln();
    let kf = k as f64;
    (ln_gamma(mu + kf) - ln_gamma(mu) - ln_gamma(kf + 1.0) + mu * lp + kf * lq).exp()
}

fn parse_two_bounds(inner: &str, require_comma: bool) -> Result<(f64, f64), String> {
    let toks: Vec<&str> = inner.split(',').map(str::trim).collect();
    let bad = |t: &str| rc_err(198, format!("invalid bound '{t}'"));
    let parse_num = |t: &str| -> Result<f64, String> {
        match t.parse::<f64>() {
            Ok(v) if v.is_finite() => Ok(v),
            _ => Err(bad(t)),
        }
    };
    let parse_one = |t: &str, missing: f64| -> Result<f64, String> {
        if t == "." {
            Ok(missing)
        } else {
            parse_num(t)
        }
    };
    match toks.len() {
        1 => {
            if require_comma {
                return Err(rc_err(198, "two bounds required"));
            }
            let n = parse_num(toks[0])?;
            Ok((n, n))
        }
        2 => {
            let a = parse_one(toks[0], f64::NEG_INFINITY)?;
            let b = parse_one(toks[1], f64::INFINITY)?;
            if require_comma && a > b {
                return Err(rc_err(198, "lower bound must not exceed upper bound"));
            }
            Ok((a, b))
        }
        _ => Err(rc_err(198, "too many arguments")),
    }
}

fn validate_pr0_bounds(a: f64, b: f64) -> Result<(), String> {
    if !a.is_finite() || a < 0.0 || (a - a.round()).abs() > 1e-9 {
        return Err(rc_err(198, "lower bound of pr0() must be a nonnegative integer"));
    }
    if b.is_finite() && (b < 0.0 || (b - b.round()).abs() > 1e-9) {
        return Err(rc_err(198, "upper bound of pr0() must be a nonnegative integer"));
    }
    if b.is_finite() && b < a - 1e-9 {
        return Err(rc_err(198, "upper bound of pr0() must be >= lower bound"));
    }
    Ok(())
}

fn trunc_cens_eval(stat: &str, xb: f64, sigma: f64, a: f64, b: f64) -> f64 {
    let pa = if a.is_finite() { normal_cdf((a - xb) / sigma) } else { 0.0 };
    let pb = if b.is_finite() { normal_cdf((b - xb) / sigma) } else { 1.0 };
    let p_in = (pb - pa).max(0.0);
    match stat {
        "pr" => p_in,
        "e" => {
            if p_in < 1e-15 {
                return if a.is_finite() && b.is_finite() {
                    0.5 * (a + b)
                } else {
                    xb
                };
            }
            let pha = if a.is_finite() {
                (-0.5 * ((a - xb) / sigma).powi(2)).exp() / (2.0 * std::f64::consts::PI).sqrt()
            } else {
                0.0
            };
            let phb = if b.is_finite() {
                (-0.5 * ((b - xb) / sigma).powi(2)).exp() / (2.0 * std::f64::consts::PI).sqrt()
            } else {
                0.0
            };
            xb - sigma * (phb - pha) / p_in
        }
        "ystar" => {
            let e_in = trunc_cens_eval("e", xb, sigma, a, b);
            let mut val = p_in * e_in;
            if a.is_finite() {
                val += pa * a;
            }
            if b.is_finite() {
                val += (1.0 - pb) * b;
            }
            val
        }
        _ => xb,
    }
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn print_cc_coef_rows(
    _ds: Option<&Dataset>,
    depvar: &str,
    term_names: &[String],
    theta: &[f64],
    ses: &[f64],
    eform_lbl: Option<&str>,
    level: f64,
    offset_name: Option<&str>,
    offset_is_log: bool,
    extra_rows: &[(&str, f64, f64, Option<f64>, Option<f64>, f64, f64)],
) {
    let z_crit = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
    let lvl_s = coef_table::fmt_level(level);
    let eform = eform_lbl.is_some();
    let est_hdr = eform_lbl.unwrap_or("Coefficient");
    let line = "-".repeat(78);
    println!("{line}");
    println!(
        "{depvar:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
        est_hdr, "Std. err.", "z", "P>|z|"
    );
    println!("{:-<13}+{:-<64}", "", "");
    let mut last_hdr: Option<String> = None;
    for (j, tn) in term_names.iter().enumerate() {
        let mut stub = tn.clone();
        if tn.contains('#') {
            let parts: Vec<&str> = tn.split('#').collect();
            let all_c = parts.iter().all(|p| p.starts_with("c.") || p.starts_with("C."));
            if !all_c {
                let mut hdr_p = Vec::new();
                let mut code_p = Vec::new();
                for pt in &parts {
                    if pt.starts_with("c.") || pt.starts_with("C.") {
                        hdr_p.push((*pt).to_string());
                    } else if let Some((lv, vn)) = pt.split_once('.') {
                        hdr_p.push(vn.to_string());
                        code_p.push(lv.trim_end_matches(['b', 'n', 'o']).to_string());
                    } else {
                        hdr_p.push((*pt).to_string());
                    }
                }
                let h = hdr_p.join("#");
                if last_hdr.as_deref() != Some(&h) {
                    println!("{h:>12} |");
                    last_hdr = Some(h);
                }
                stub = code_p.join("  ");
            } else {
                last_hdr = None;
            }
        } else {
            last_hdr = None;
        }
        let b = theta[j];
        let se = ses[j];
        let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
        let (e_o, s_o, lo, hi) = if eform {
            let eb = b.exp();
            (eb, eb * se, (b - z_crit * se).exp(), (b + z_crit * se).exp())
        } else {
            (b, se, b - z_crit * se, b + z_crit * se)
        };
        println!(
            "{stub:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
            fmt_g_cc(e_o),
            fmt_g_cc(s_o),
            if z.is_finite() { format!("{z:.2}") } else { ".".to_string() },
            if p.is_finite() { format!("{p:.3}") } else { ".".to_string() },
            fmt_g_cc(lo),
            fmt_g_cc(hi)
        );
    }
    if let Some(on) = offset_name {
        let tag = if offset_is_log { "(exposure)" } else { "(offset)" };
        println!("{on:>12} | {:>11}  {tag}", "1");
    }
    if !extra_rows.is_empty() {
        println!("{:-<13}+{:-<64}", "", "");
        for &(lbl, est, se, z_opt, p_opt, lo, hi) in extra_rows {
            let zs = z_opt.map(|z| format!("{z:.2}")).unwrap_or_default();
            let ps = p_opt.map(|p| format!("{p:.3}")).unwrap_or_default();
            println!(
                "{lbl:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                fmt_g_cc(est),
                fmt_g_cc(se),
                zs,
                ps,
                fmt_g_cc(lo),
                fmt_g_cc(hi)
            );
        }
    }
    println!("{line}");
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // 1. `xtnbreg`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtnbreg(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("xtnbreg", options);
        let is_fe = opts.flag(&["fe"]);
        let is_pa = opts.flag(&["pa"]);
        let is_re = opts.flag(&["re"]);
        let irr = opts.flag(&["irr", "eform"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let nmp = opts.flag(&["nmp"]);
        let rgf = opts.flag(&["rgf"]);
        let force = opts.flag(&["force"]);
        let nolog = opts.flag(&["nolog"]);
        opts.accept_flag(&["log", "coef", "noheader", "notable"]);
        let ivar_opt = opts.value(&["i", "group"]).map(|s| s.trim().to_string());
        let tvar_opt = opts.value(&["t"]).map(|s| s.trim().to_string());
        let exp_raw = opts.value(&["exposure", "exp"]);
        let off_raw = opts.value(&["offset", "off"]);
        let corr_opt = opts.value(&["corr", "correlation"]);
        let scale_opt = opts.value(&["scale"]);
        let iter_opt = opts.value(&["iterate", "iter"]);
        let tol_opt = opts.value(&["tolerance", "tol"]);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.finish()?;

        let (main_no_w, w) = split_weight_clause(main_raw)?;
        super::check_xt_weights("xtnbreg", false, &w)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_s);

        if tokens.is_empty() {
            let active_cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            let active_cmd2 = self.e_results.get("cmd2").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            if active_cmd != "xtnbreg" && active_cmd2 != "xtnbreg" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if is_fe || is_pa || is_re || noconstant || nmp || rgf || force
                || ivar_opt.is_some() || tvar_opt.is_some() || exp_raw.is_some()
                || off_raw.is_some() || corr_opt.is_some() || scale_opt.is_some()
                || iter_opt.is_some() || tol_opt.is_some()
                || matches!(vce, VceMode::Robust | VceMode::Cluster(_))
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let eff_level = level_opt.unwrap_or(self.level);
            let active_model = self.e_results.get("model").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            if active_model == "pa" {
                let mut gopts = vec![format!("level({eff_level})")];
                if irr { gopts.push("eform".to_string()); }
                return self.exec_xtgee_v2(&format!(", {}", gopts.join(" ")), quiet);
            }
            let meta = self.last_xt_count_cens.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let p_x = meta.term_names.len();
            let mut pnames = meta.term_names.clone();
            if meta.model == "re" {
                pnames.push("/ln_r".to_string());
                pnames.push("/ln_s".to_string());
            }
            self.r_results.insert("level".to_string(), Cell::Number(eff_level));
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_cc(&pnames, &meta.theta_full, &meta.ses_full, eff_level, if irr { p_x } else { 0 }),
            );
            if !quiet {
                self.print_xtnbreg_output(&meta, eff_level, irr);
            }
            return Ok(());
        }

        if !is_pa && matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
            return Err(rc_err(198, "vce(robust)/vce(cluster) with xtnbreg requires option pa"));
        }

        if is_pa {
            let mut gopts = vec![
                "family(nbinomial 1)".to_string(),
                "link(log)".to_string(),
                format!("corr({})", corr_opt.as_deref().unwrap_or("exchangeable")),
            ];
            if let Some(i) = ivar_opt { gopts.push(format!("i({i})")); }
            if let Some(t) = tvar_opt { gopts.push(format!("t({t})")); }
            if let Some(ref e) = exp_raw { gopts.push(format!("exposure({e})")); }
            if let Some(ref o) = off_raw { gopts.push(format!("offset({o})")); }
            if let Some(ref sc) = scale_opt { gopts.push(format!("scale({sc})")); }
            if let Some(ref it) = iter_opt { gopts.push(format!("iterate({it})")); }
            if let Some(ref tl) = tol_opt { gopts.push(format!("tolerance({tl})")); }
            if let Some(ref lv) = level_opt { gopts.push(format!("level({lv})")); }
            if noconstant { gopts.push("noconstant".to_string()); }
            if nmp { gopts.push("nmp".to_string()); }
            if rgf { gopts.push("rgf".to_string()); }
            if force { gopts.push("force".to_string()); }
            if nolog { gopts.push("nolog".to_string()); }
            if irr { gopts.push("eform".to_string()); }
            match &vce {
                VceMode::Robust => gopts.push("vce(robust)".to_string()),
                VceMode::Cluster(cv) => gopts.push(format!("vce(cluster {cv})")),
                _ => {}
            }
            let gee_rest = format!("{main_raw}, {}", gopts.join(" "));
            self.exec_xtgee_v2(&gee_rest, quiet)?;
            self.e_results.insert("cmd".to_string(), Cell::String("xtgee".to_string()));
            self.e_results.insert("cmd2".to_string(), Cell::String("xtnbreg".to_string()));
            self.e_results.insert("model".to_string(), Cell::String("pa".to_string()));
            self.e_results.insert("link".to_string(), Cell::String("log".to_string()));
            let off_s = exp_raw
                .as_ref()
                .map(|e| format!("ln({e})"))
                .or_else(|| off_raw.clone());
            if let Some(os) = off_s {
                self.e_results.insert("offset".to_string(), Cell::String(os));
            }
            self.e_results.insert("cmdline".to_string(), Cell::String(format!("xtnbreg {rest}")));
            return Ok(());
        }

        if tokens.is_empty() {
            return Err(rc_err(301, "last estimates not found"));
        }
        let depvar_in = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let ivar = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let (off_var, off_is_log) = match (&exp_raw, &off_raw) {
            (Some(e), _) => (Some(e.clone()), true),
            (None, Some(o)) => (Some(o.clone()), false),
            (None, None) => (None, false),
        };
        let off_label = off_var
            .as_ref()
            .map(|o| if off_is_log { format!("ln({o})") } else { o.clone() });

        let (meta, res_r, res_s, _res_ln_r, _res_ln_s, _res_ln_r_se, _res_ln_s_se) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let dep_col = ds.column_index(&depvar_in)?;
            let depvar = ds.variables[dep_col].name.clone();
            let pcol = ds.column_index(&ivar)?;
            let off_col = match off_var {
                Some(ref ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let raw_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let (bare_names, terms) = expand_rhs_design(ds, rhs_tokens, &raw_rows)?;
            let has_cons = !noconstant;
            let mut term_names = bare_names;
            if has_cons {
                term_names.push("_cons".to_string());
            }

            let mut pmap: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            for &r in &raw_rows {
                let cells = &ds.rows[r];
                let Some(yv) = cells.get(dep_col).and_then(Cell::as_number) else { continue; };
                if yv < 0.0 {
                    return Err(rc_err(459, format!("{depvar} must be nonnegative")));
                }
                let Some(pk) = cells.get(pcol).and_then(PanelKey::from_cell) else { continue; };
                if let Some(oc) = off_col {
                    let Some(ov) = cells.get(oc).and_then(Cell::as_number) else { continue; };
                    if off_is_log && ov <= 0.0 { continue; }
                }
                if eval_x_cc(&terms, cells, has_cons, &[]).is_none() { continue; }
                pmap.entry(pk).or_default().push(r);
            }
            if is_fe {
                pmap.retain(|_, grp| {
                    if grp.len() < 2 {
                        return false;
                    }
                    let ysum: f64 = grp
                        .iter()
                        .map(|&r| ds.rows[r][dep_col].as_number().unwrap_or(0.0))
                        .sum();
                    ysum > 0.0
                });
            }
            if pmap.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            let mut sample_mask = vec![false; ds.row_count()];
            let mut panels_loc = Vec::with_capacity(pmap.len());
            let mut y_vec = Vec::new();
            let mut x_mat = Vec::new();
            let mut off_vec = Vec::new();
            let mut cl_map: HashMap<PanelKey, usize> = HashMap::new();
            let mut cl_ids = Vec::new();
            let use_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
            for (pk, grp) in &pmap {
                let mut pl = Vec::with_capacity(grp.len());
                for &r in grp {
                    sample_mask[r] = true;
                    pl.push(y_vec.len());
                    y_vec.push(ds.rows[r][dep_col].as_number().unwrap());
                    x_mat.push(eval_x_cc(&terms, &ds.rows[r], has_cons, &[]).unwrap());
                    let ov = match off_col {
                        Some(oc) => {
                            let v = ds.rows[r][oc].as_number().unwrap();
                            if off_is_log { v.ln() } else { v }
                        }
                        None => 0.0,
                    };
                    off_vec.push(ov);
                }
                if use_rob {
                    let nid = cl_map.len();
                    cl_ids.push(*cl_map.entry(pk.clone()).or_insert(nid));
                }
                panels_loc.push(pl);
            }
            let n_obs = y_vec.len();
            let n_groups = panels_loc.len();
            let g_min = panels_loc.iter().map(|g| g.len()).min().unwrap_or(0);
            let g_max = panels_loc.iter().map(|g| g.len()).max().unwrap_or(0);
            let g_avg = n_obs as f64 / n_groups as f64;
            let n_cl = cl_map.len();

            let res = if is_fe {
                fit_xtnbreg_fe(
                    &panels_loc, &y_vec, &x_mat, &off_vec, has_cons,
                    if use_rob { Some(&cl_ids) } else { None }, n_cl,
                )?
            } else {
                fit_xtnbreg_re(
                    &panels_loc, &y_vec, &x_mat, &off_vec, has_cons,
                    if use_rob { Some(&cl_ids) } else { None }, n_cl,
                )?
            };
            let p_x = term_names.len();
            let (ln_r_se, ln_s_se) = if !is_fe {
                (res.ses[p_x], res.ses[p_x + 1])
            } else {
                (f64::NAN, f64::NAN)
            };
            let meta = XtCountCensMeta {
                cmd: "xtnbreg".to_string(),
                model: if is_fe { "fe".to_string() } else { "re".to_string() },
                depvar,
                depvar_col: dep_col,
                ivar,
                term_names,
                terms,
                noconstant,
                offset_col: off_col,
                offset_is_log: off_is_log,
                offset_name: off_label.clone(),
                theta_full: res.beta,
                vcov_full: res.vcov,
                ses_full: res.ses,
                sample_mask,
                n_obs,
                n_groups,
                g_min,
                g_avg,
                g_max,
                ll: res.ll,
                ll_c: res.ll_c,
                chi2: res.chi2,
                df_m: res.df_m,
                p_val: res.p_val,
                chi2_c: res.chi2_c,
                p_c: res.p_c,
                r_val: res.r,
                s_val: res.s,
                sigma_u: f64::NAN,
                sigma_e: f64::NAN,
                rho: f64::NAN,
                rho_se: f64::NAN,
                n_unc: 0, n_lc: 0, n_rc: 0, n_int: 0,
                ll_lim: None, ul_lim: None,
                intmethod: IntMethod::Mvaghermite,
                n_quad: 0,
                converged: res.converged,
            };
            (meta, res.r, res.s, res.ln_r, res.ln_s, ln_r_se, ln_s_se)
        };

        let p_x = meta.term_names.len();
        let mut pnames = meta.term_names.clone();
        if meta.model == "re" {
            pnames.push("/ln_r".to_string());
            pnames.push("/ln_s".to_string());
        }
        let k_tot = pnames.len();
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("xtnbreg".to_string()));
        e_map.insert("model".to_string(), Cell::String(meta.model.clone()));
        e_map.insert("depvar".to_string(), Cell::String(meta.depvar.clone()));
        e_map.insert("ivar".to_string(), Cell::String(meta.ivar.clone()));
        e_map.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        if let Some(ref on) = meta.offset_name {
            e_map.insert("offset".to_string(), Cell::String(on.clone()));
        }
        if meta.model == "re" {
            e_map.insert("distrib".to_string(), Cell::String("Beta".to_string()));
            e_map.insert("k_aux".to_string(), Cell::Number(2.0));
            e_map.insert("r".to_string(), Cell::Number(res_r));
            e_map.insert("s".to_string(), Cell::Number(res_s));
            e_map.insert("ll_c".to_string(), Cell::Number(meta.ll_c));
            e_map.insert("chi2_c".to_string(), Cell::Number(meta.chi2_c));
            e_map.insert("p_c".to_string(), Cell::Number(meta.p_c));
        }
        e_map.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        e_map.insert("N_g".to_string(), Cell::Number(meta.n_groups as f64));
        e_map.insert("g_min".to_string(), Cell::Number(meta.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(meta.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(meta.g_max as f64));
        e_map.insert("df_m".to_string(), Cell::Number(meta.df_m as f64));
        e_map.insert("k".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("rank".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("ll".to_string(), Cell::Number(meta.ll));
        e_map.insert("chi2".to_string(), Cell::Number(meta.chi2));
        e_map.insert("p".to_string(), Cell::Number(meta.p_val));
        e_map.insert("converged".to_string(), Cell::Number(if meta.converged { 1.0 } else { 0.0 }));

        let mut b_mat = StataMatrix::new(1, k_tot, meta.theta_full.clone());
        b_mat.col_names = pnames.clone();
        let mut v_flat = Vec::with_capacity(k_tot * k_tot);
        for row in &meta.vcov_full { v_flat.extend_from_slice(row); }
        let mut v_mat = StataMatrix::new(k_tot, k_tot, v_flat);
        v_mat.row_names = pnames.clone();
        v_mat.col_names = pnames.clone();
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, pn) in pnames.iter().enumerate() {
            b_map.insert(pn.clone(), meta.theta_full[j]);
            se_map.insert(pn.clone(), meta.ses_full[j]);
        }
        let fitted = FittedRegression {
            kind: ModelKind::Nbreg,
            depvar_col: meta.depvar_col,
            depvar_name: meta.depvar.clone(),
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
            ll: Some(meta.ll), ll_0: if meta.model == "re" { Some(meta.ll_c) } else { None },
            chi2: Some(meta.chi2), r2_p: None, rank: k_tot,
            vce: vce.clone(), n_clust: None,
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
        let eff_level_nb = level_opt.unwrap_or(self.level);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_nb));
        self.r_matrices.insert("table".to_string(), build_r_table_cc(&pnames, &meta.theta_full, &meta.ses_full, eff_level_nb, if irr { p_x } else { 0 }));
        self.last_xt_count_cens = Some(meta.clone());

        if !quiet {
            self.print_xtnbreg_output(&meta, eff_level_nb, irr);
        }
        Ok(())
    }

    fn print_xtnbreg_output(&self, meta: &XtCountCensMeta, eff_level: f64, irr: bool) {
        let p_x = meta.term_names.len();
        let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level / 100.0));
        let title = if meta.model == "fe" {
            "Conditional FE negative binomial regression"
        } else {
            "Random-effects negative binomial regression"
        };
        println!("{title:<48}Number of obs     = {:>10}", coef_table::fmt_int_commas(meta.n_obs));
        println!("{:<48}Number of groups  = {:>10}", format!("Group variable: {}", meta.ivar), coef_table::fmt_int_commas(meta.n_groups));
        if meta.model == "re" {
            println!("{:<48}Obs per group:", "Random effects u_i ~ Beta");
        } else {
            println!("{:<48}Obs per group:", "");
        }
        println!("{:<48}              min = {:>10}", "", meta.g_min);
        println!("{:<48}              avg = {:>10.1}", "", meta.g_avg);
        println!("{:<48}              max = {:>10}", "", meta.g_max);
        println!("{:<48}Wald chi2({})      = {:>10.2}", "", meta.df_m, meta.chi2);
        println!("{:<48}Prob > chi2       = {:>10.4}", format!("Log likelihood = {}", coef_table::fmt_g(meta.ll, 10)), meta.p_val);
        let mut extra = Vec::new();
        if meta.model == "re" {
            if let (Some(&ln_r), Some(&ln_s), Some(&ln_r_se), Some(&ln_s_se)) = (
                meta.theta_full.get(p_x),
                meta.theta_full.get(p_x + 1),
                meta.ses_full.get(p_x),
                meta.ses_full.get(p_x + 1),
            ) {
                let r = ln_r.exp();
                let s = ln_s.exp();
                extra.push(("/ln_r", ln_r, ln_r_se, None, None, ln_r - zc * ln_r_se, ln_r + zc * ln_r_se));
                extra.push(("/ln_s", ln_s, ln_s_se, None, None, ln_s - zc * ln_s_se, ln_s + zc * ln_s_se));
                extra.push(("r", r, r * ln_r_se, None, None, (ln_r - zc * ln_r_se).exp(), (ln_r + zc * ln_r_se).exp()));
                extra.push(("s", s, s * ln_s_se, None, None, (ln_s - zc * ln_s_se).exp(), (ln_s + zc * ln_s_se).exp()));
            }
        }
        print_cc_coef_rows(
            self.dataset.as_ref(),
            &meta.depvar,
            &meta.term_names,
            &meta.theta_full,
            &meta.ses_full,
            if irr { Some("IRR") } else { None },
            eff_level,
            meta.offset_name.as_deref(),
            meta.offset_is_log,
            &extra,
        );
        if meta.model == "re" {
            println!(
                "LR test vs. pooled: chibar2(01) = {:.2}   Prob >= chibar2 = {:.3}",
                meta.chi2_c, meta.p_c
            );
        }
    }

    // -----------------------------------------------------------------------
    // 2. `xtpoisson` (RE Gamma, FE, RE Gaussian `normal`, PA)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtpoisson_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("xtpoisson", options);
        let is_fe = opts.flag(&["fe"]);
        let is_pa = opts.flag(&["pa"]);
        let is_normal = opts.flag(&["normal"]);
        let is_re = opts.flag(&["re"]);
        let nmp = opts.flag(&["nmp"]);
        let rgf = opts.flag(&["rgf"]);
        let force = opts.flag(&["force"]);
        let nolog = opts.flag(&["nolog"]);
        opts.accept_flag(&["log", "coef", "noheader", "notable"]);
        let show_irr = opts.flag(&["irr", "eform"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let ivar_opt = opts.value(&["i", "group"]).map(|s| s.trim().to_string());
        let tvar_opt = opts.value(&["t"]).map(|s| s.trim().to_string());
        let exp_raw = opts.value(&["exposure", "exp"]);
        let off_raw = opts.value(&["offset", "off"]);
        let corr_opt = opts.value(&["corr", "correlation"]);
        let scale_opt = opts.value(&["scale"]);
        let iter_opt = opts.value(&["iterate", "iter"]);
        let tol_opt = opts.value(&["tolerance", "tol"]);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        let intm_raw = opts.value(&["intmethod", "intm"]);
        let intpts_raw = opts.value(&["intpoints", "intp"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.finish()?;

        let (main_no_w, w) = split_weight_clause(main_raw)?;
        super::check_xt_weights("xtpoisson", false, &w)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_s);

        if tokens.is_empty() {
            let active_cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            let active_cmd2 = self.e_results.get("cmd2").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            if active_cmd != "xtpoisson" && active_cmd2 != "xtpoisson" {
                return Err(rc_err(301, "last estimates not found"));
            }
            if is_fe || is_pa || is_re || is_normal || noconstant || nmp || rgf || force
                || ivar_opt.is_some() || tvar_opt.is_some() || exp_raw.is_some()
                || off_raw.is_some() || corr_opt.is_some() || scale_opt.is_some()
                || iter_opt.is_some() || tol_opt.is_some() || intm_raw.is_some()
                || intpts_raw.is_some()
                || matches!(vce, VceMode::Robust | VceMode::Cluster(_))
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let eff_level = level_opt.unwrap_or(self.level);
            let active_model = self.e_results.get("model").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            if active_model == "pa" {
                let mut gopts = vec![format!("level({eff_level})")];
                if show_irr { gopts.push("eform".to_string()); }
                return self.exec_xtgee_v2(&format!(", {}", gopts.join(" ")), quiet);
            }
            let meta = self.last_xt_count_cens.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let p_x = meta.term_names.len();
            let mut pnames = meta.term_names.clone();
            if meta.model == "re" && meta.n_quad > 0 {
                pnames.push("/lnsig2u".to_string());
            } else if meta.model == "re" {
                pnames.push("/lnalpha".to_string());
            }
            self.r_results.insert("level".to_string(), Cell::Number(eff_level));
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_cc(&pnames, &meta.theta_full, &meta.ses_full, eff_level, if show_irr { p_x } else { 0 }),
            );
            if !quiet {
                self.print_xtpoisson_output(&meta, eff_level, show_irr);
            }
            return Ok(());
        }

        if is_pa {
            let mut gopts = vec![
                "family(poisson)".to_string(),
                "link(log)".to_string(),
                format!("corr({})", corr_opt.as_deref().unwrap_or("exchangeable")),
            ];
            if let Some(i) = ivar_opt { gopts.push(format!("i({i})")); }
            if let Some(t) = tvar_opt { gopts.push(format!("t({t})")); }
            if let Some(ref e) = exp_raw { gopts.push(format!("exposure({e})")); }
            if let Some(ref o) = off_raw { gopts.push(format!("offset({o})")); }
            if let Some(ref sc) = scale_opt { gopts.push(format!("scale({sc})")); }
            if let Some(ref it) = iter_opt { gopts.push(format!("iterate({it})")); }
            if let Some(ref tl) = tol_opt { gopts.push(format!("tolerance({tl})")); }
            if let Some(ref lv) = level_opt { gopts.push(format!("level({lv})")); }
            if noconstant { gopts.push("noconstant".to_string()); }
            if nmp { gopts.push("nmp".to_string()); }
            if rgf { gopts.push("rgf".to_string()); }
            if force { gopts.push("force".to_string()); }
            if nolog { gopts.push("nolog".to_string()); }
            if show_irr { gopts.push("eform".to_string()); }
            match &vce {
                VceMode::Robust => gopts.push("vce(robust)".to_string()),
                VceMode::Cluster(cv) => gopts.push(format!("vce(cluster {cv})")),
                _ => {}
            }
            let gee_rest = format!("{main_raw}, {}", gopts.join(" "));
            self.exec_xtgee_v2(&gee_rest, quiet)?;
            self.e_results.insert("cmd".to_string(), Cell::String("xtgee".to_string()));
            self.e_results.insert("cmd2".to_string(), Cell::String("xtpoisson".to_string()));
            self.e_results.insert("model".to_string(), Cell::String("pa".to_string()));
            self.e_results.insert("family".to_string(), Cell::String("Poisson".to_string()));
            self.e_results.insert("link".to_string(), Cell::String("log".to_string()));
            let off_s = exp_raw
                .as_ref()
                .map(|e| format!("ln({e})"))
                .or_else(|| off_raw.clone());
            if let Some(os) = off_s {
                self.e_results.insert("offset".to_string(), Cell::String(os));
            }
            return Ok(());
        }

        let ivar = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let (off_var, off_is_log) = match (&exp_raw, &off_raw) {
            (Some(e), _) => (Some(e.clone()), true),
            (None, Some(o)) => (Some(o.clone()), false),
            (None, None) => (None, false),
        };
        let off_label = off_var
            .as_ref()
            .map(|o| if off_is_log { format!("ln({o})") } else { o.clone() });

        if is_normal && !is_fe {
            let intmethod = match intm_raw {
                Some(ref s) => IntMethod::parse(s)?,
                None => IntMethod::Mvaghermite,
            };
            let n_quad = match intpts_raw {
                Some(ref s) => s.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({s})")))?.max(2),
                None => 12,
            };
            let (meta, _lnsig2u, _lnsig2u_se, n_clust_opt, clust_var_opt) = {
                let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
                let dep_col = ds.column_index(&depvar_name)?;
                let depvar = ds.variables[dep_col].name.clone();
                let pcol = ds.column_index(&ivar)?;
                let off_col = match off_var {
                    Some(ref ov) => Some(ds.column_index(ov)?),
                    None => None,
                };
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
                let (bare_names, terms) = expand_rhs_design(ds, rhs_tokens, &raw_rows)?;
                let has_cons = !noconstant;
                let mut term_names = bare_names;
                if has_cons { term_names.push("_cons".to_string()); }
                let mut pmap: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
                for &r in &raw_rows {
                    let cells = &ds.rows[r];
                    let Some(yv0) = cells.get(dep_col).and_then(Cell::as_number) else { continue; };
                    if yv0 < 0.0 {
                        return Err(rc_err(459, format!("{depvar} must be nonnegative")));
                    }
                    let Some(pk) = cells.get(pcol).and_then(PanelKey::from_cell) else { continue; };
                    if let Some(cc) = cl_col {
                        if cells.get(cc).and_then(PanelKey::from_cell).is_none() { continue; }
                    }
                    if let Some(oc) = off_col {
                        let Some(ov) = cells.get(oc).and_then(Cell::as_number) else { continue; };
                        if off_is_log && ov <= 0.0 { continue; }
                    }
                    if eval_x_cc(&terms, cells, has_cons, &[]).is_none() { continue; }
                    pmap.entry(pk).or_default().push(r);
                }
                let (cl_ids, n_cl_val) = if use_rob {
                    Self::build_nested_panel_clusters(ds, &pmap, cl_col)?
                } else {
                    (Vec::new(), 0)
                };
                let mut sample_mask = vec![false; ds.row_count()];
                let mut panels_loc = Vec::with_capacity(pmap.len());
                let mut y_vec = Vec::new();
                let mut x_mat = Vec::new();
                let mut off_vec = Vec::new();
                for grp in pmap.values() {
                    let mut pl = Vec::with_capacity(grp.len());
                    for &r in grp {
                        sample_mask[r] = true;
                        pl.push(y_vec.len());
                        y_vec.push(ds.rows[r][dep_col].as_number().unwrap());
                        x_mat.push(eval_x_cc(&terms, &ds.rows[r], has_cons, &[]).unwrap());
                        let ov = match off_col {
                            Some(oc) => {
                                let v = ds.rows[r][oc].as_number().unwrap();
                                if off_is_log { v.ln() } else { v }
                            }
                            None => 0.0,
                        };
                        off_vec.push(ov);
                    }
                    panels_loc.push(pl);
                }
                let n_obs = y_vec.len();
                let n_groups = panels_loc.len();
                let g_min = panels_loc.iter().map(|g| g.len()).min().unwrap_or(0);
                let g_max = panels_loc.iter().map(|g| g.len()).max().unwrap_or(0);
                let g_avg = n_obs as f64 / n_groups as f64;
                let n_clust_opt = if use_rob { Some(n_cl_val) } else { None };
                let init_ov = self.quadchk_init_override.take();
                let res = fit_xtpoisson_re_normal(
                    &panels_loc, &y_vec, &x_mat, &off_vec, has_cons, intmethod, n_quad,
                    if use_rob { Some(&cl_ids) } else { None }, n_cl_val,
                    init_ov.as_deref(),
                )?;
                let lns_idx = term_names.len();
                let meta = XtCountCensMeta {
                    cmd: "xtpoisson".to_string(),
                    model: "re".to_string(),
                    depvar, depvar_col: dep_col, ivar, term_names, terms, noconstant,
                    offset_col: off_col, offset_is_log: off_is_log, offset_name: off_label.clone(),
                    theta_full: res.theta, vcov_full: res.vcov, ses_full: res.ses.clone(),
                    sample_mask, n_obs, n_groups, g_min, g_avg, g_max,
                    ll: res.ll, ll_c: res.ll_c, chi2: res.chi2, df_m: res.df_m,
                    p_val: res.p_val, chi2_c: res.chi2_c, p_c: res.p_c,
                    r_val: f64::NAN, s_val: f64::NAN,
                    sigma_u: res.sigma_u, sigma_e: f64::NAN, rho: f64::NAN, rho_se: f64::NAN,
                    n_unc: 0, n_lc: 0, n_rc: 0, n_int: 0, ll_lim: None, ul_lim: None,
                    intmethod, n_quad, converged: res.converged,
                };
                (meta, res.lnsig2u, res.ses[lns_idx], n_clust_opt, clust_var_opt)
            };
            let p_x = meta.term_names.len();
            let mut pnames = meta.term_names.clone();
            pnames.push("/lnsig2u".to_string());
            let k_tot = pnames.len();
            let mut e_map = HashMap::new();
            e_map.insert("cmd".to_string(), Cell::String("xtpoisson".to_string()));
            e_map.insert("model".to_string(), Cell::String("re".to_string()));
            e_map.insert("distrib".to_string(), Cell::String("Gaussian".to_string()));
            e_map.insert("intmethod".to_string(), Cell::String(meta.intmethod.as_str().to_string()));
            e_map.insert("n_quad".to_string(), Cell::Number(meta.n_quad as f64));
            e_map.insert("depvar".to_string(), Cell::String(meta.depvar.clone()));
            e_map.insert("ivar".to_string(), Cell::String(meta.ivar.clone()));
            e_map.insert("sigma_u".to_string(), Cell::Number(meta.sigma_u));
            e_map.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
            e_map.insert("N_g".to_string(), Cell::Number(meta.n_groups as f64));
            e_map.insert("g_min".to_string(), Cell::Number(meta.g_min as f64));
            e_map.insert("g_avg".to_string(), Cell::Number(meta.g_avg));
            e_map.insert("g_max".to_string(), Cell::Number(meta.g_max as f64));
            e_map.insert("df_m".to_string(), Cell::Number(meta.df_m as f64));
            e_map.insert("ll".to_string(), Cell::Number(meta.ll));
            e_map.insert("ll_c".to_string(), Cell::Number(meta.ll_c));
            e_map.insert("chi2".to_string(), Cell::Number(meta.chi2));
            e_map.insert("p".to_string(), Cell::Number(meta.p_val));
            e_map.insert("chi2_c".to_string(), Cell::Number(meta.chi2_c));
            e_map.insert("p_c".to_string(), Cell::Number(meta.p_c));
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
            self.e_results = e_map.clone();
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
            let fitted = FittedRegression {
                kind: ModelKind::Poisson,
                depvar_col: meta.depvar_col,
                depvar_name: meta.depvar.clone(),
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
                rank: k_tot, vce: vce.clone(), n_clust: n_clust_opt,
                offset_col: meta.offset_col, offset_is_log: meta.offset_is_log,
                categories: Vec::new(), base_outcome: None, extra_e: e_map,
            };
            self.clear_xt_est_state();
            self.e_matrices.clear();
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
            self.b_coefs = Some(b_map);
            self.se_coefs = Some(se_map);
            self.e_sample = Some(meta.sample_mask.clone());
            self.last_regression = Some(fitted);
            let eff_level_pn = level_opt.unwrap_or(self.level);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_pn));
        self.r_matrices.insert("table".to_string(), build_r_table_cc(&pnames, &meta.theta_full, &meta.ses_full, eff_level_pn, if show_irr { p_x } else { 0 }));
            self.last_quadchk = Some(QuadchkSpec {
                cmd: "xtpoisson".to_string(),
                depvar: meta.depvar.clone(),
                rhs_tokens: rhs_tokens.to_vec(),
                panel_var: meta.ivar.clone(),
                time_var: None,
                mask: meta.sample_mask.clone(),
                offset_var: off_var,
                offset_is_log: off_is_log,
                noconstant: meta.noconstant,
                intmethod,
                intpoints: n_quad,
                vce: vce.clone(),
                extra_opts: [("normal".to_string(), String::new())].into_iter().collect(),
                orig_ll: meta.ll,
                orig_param_names: pnames,
                orig_coefs: meta.theta_full.clone(),
                orig_raw_theta: meta.theta_full.clone(),
            });
            self.last_xt_count_cens = Some(meta.clone());
            if !quiet {
                self.print_xtpoisson_output(&meta, eff_level_pn, show_irr);
            }
            return Ok(());
        }

        // Default RE Gamma or FE using existing verified fit_xtpoisson_re / fit_xtpoisson_fe
        let (fitted, n_g, g_min, g_avg, g_max, p_val, ll_c, chi2_c, p_c, _alpha_v, _lna_v, _lna_se) = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let (offset_col, offset_is_log) = match off_var {
                Some(ref ov) => (Some(dataset.column_index(ov)?), off_is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let cl_col = match &vce {
                VceMode::Cluster(cv) => Some(dataset.column_index(cv)?),
                _ => None,
            };
            let mut fit = if is_fe {
                fit_xtpoisson_fe(dataset, depvar_col, depvar_name.clone(), group_col, ivar.clone(), term_names, terms, &row_indices, offset_col, offset_is_log, vce.clone())?
            } else {
                fit_xtpoisson_re(dataset, depvar_col, depvar_name.clone(), group_col, ivar.clone(), term_names, terms, &row_indices, noconstant, offset_col, offset_is_log, vce.clone(), cl_col)?
            };
            let (n_g, g_min, g_avg, g_max) = Self::compute_group_stats_from_mask(dataset, group_col, &fit.sample_mask);
            let chi2_v = fit.chi2.unwrap_or(0.0);
            let p_val = chi2_sf(chi2_v, fit.df_m as f64);
            let ll_c = fit.ll_0.unwrap_or(f64::NAN);
            let chi2_c = fit.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or_else(|| (2.0 * (fit.ll.unwrap_or(0.0) - ll_c)).max(0.0));
            let p_c = if chi2_c > 0.0 { 0.5 * chi2_sf(chi2_c, 1.0) } else { 0.5 };
            let alpha_v = fit.extra_e.get("alpha").and_then(Cell::as_number).unwrap_or(f64::NAN);
            let lna_v = if alpha_v > 0.0 { alpha_v.ln() } else { f64::NAN };
            let lna_se = if !is_fe {
                let idx = fit.term_names.iter().position(|n| n == "/lnalpha" || n == "lnalpha");
                idx.map(|i| fit.ses[i]).unwrap_or(f64::NAN)
            } else { f64::NAN };
            fit.extra_e.insert("model".to_string(), Cell::String(if is_fe { "fe".to_string() } else { "re".to_string() }));
            fit.extra_e.insert("g_min".to_string(), Cell::Number(g_min as f64));
            fit.extra_e.insert("g_avg".to_string(), Cell::Number(g_avg));
            fit.extra_e.insert("g_max".to_string(), Cell::Number(g_max as f64));
            fit.extra_e.insert("N_g".to_string(), Cell::Number(n_g as f64));
            fit.extra_e.insert("p".to_string(), Cell::Number(p_val));
            if !is_fe {
                fit.extra_e.insert("distrib".to_string(), Cell::String("Gamma".to_string()));
                fit.extra_e.insert("ll_c".to_string(), Cell::Number(ll_c));
                fit.extra_e.insert("chi2_c".to_string(), Cell::Number(chi2_c));
                fit.extra_e.insert("p_c".to_string(), Cell::Number(p_c));
            }
            (fit, n_g, g_min, g_avg, g_max, p_val, ll_c, chi2_c, p_c, alpha_v, lna_v, lna_se)
        };

        let bare_terms: Vec<String> = fitted.term_names.iter().filter(|n| !n.starts_with('/') && n.as_str() != "lnalpha").cloned().collect();
        let meta = XtCountCensMeta {
            cmd: "xtpoisson".to_string(),
            model: if is_fe { "fe".to_string() } else { "re".to_string() },
            depvar: fitted.depvar_name.clone(),
            depvar_col: fitted.depvar_col,
            ivar: ivar.clone(),
            term_names: bare_terms.clone(),
            terms: fitted.terms.clone(),
            noconstant: is_fe || noconstant,
            offset_col: fitted.offset_col,
            offset_is_log: fitted.offset_is_log,
            offset_name: off_label,
            theta_full: fitted.coefs.clone(),
            vcov_full: fitted.vcov.clone(),
            ses_full: fitted.ses.clone(),
            sample_mask: fitted.sample_mask.clone(),
            n_obs: fitted.n_obs,
            n_groups: n_g, g_min, g_avg, g_max,
            ll: fitted.ll.unwrap_or(0.0),
            ll_c,
            chi2: fitted.chi2.unwrap_or(0.0),
            df_m: fitted.df_m,
            p_val, chi2_c, p_c,
            r_val: f64::NAN, s_val: f64::NAN,
            sigma_u: f64::NAN, sigma_e: f64::NAN, rho: f64::NAN, rho_se: f64::NAN,
            n_unc: 0, n_lc: 0, n_rc: 0, n_int: 0, ll_lim: None, ul_lim: None,
            intmethod: IntMethod::Mvaghermite, n_quad: 0, converged: true,
        };
        let eff_level_pg = level_opt.unwrap_or(self.level);
        let e_res_saved = fitted.to_e_results();
        let b_map_saved = fitted.coef_map();
        let se_map_saved = fitted.se_map();
        let r_tab_saved = crate::interpreter::parser::build_r_table_with_level(&fitted, eff_level_pg);
        self.store_fitted_regression(fitted);
        self.e_results = e_res_saved;
        self.b_coefs = Some(b_map_saved);
        self.se_coefs = Some(se_map_saved);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_pg));
        self.r_matrices.insert("table".to_string(), r_tab_saved);
        self.last_xt_count_cens = Some(meta.clone());
        if !quiet {
            self.print_xtpoisson_output(&meta, eff_level_pg, show_irr);
        }
        Ok(())
    }

    fn print_xtpoisson_output(&self, meta: &XtCountCensMeta, eff_level: f64, show_irr: bool) {
        let p_x = meta.term_names.len();
        let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level / 100.0));
        let is_fe = meta.model == "fe";
        let is_normal = !is_fe && meta.n_quad > 0;
        let title = if is_fe {
            "Conditional fixed-effects Poisson regression"
        } else {
            "Random-effects Poisson regression"
        };
        println!("{title:<48}Number of obs     = {:>10}", coef_table::fmt_int_commas(meta.n_obs));
        println!("{:<48}Number of groups  = {:>10}", format!("Group variable: {}", meta.ivar), coef_table::fmt_int_commas(meta.n_groups));
        if is_normal {
            println!("{:<48}Obs per group:", "Random effects u_i ~ Gaussian");
        } else if !is_fe {
            println!("{:<48}Obs per group:", "Random effects u_i ~ Gamma");
        } else {
            println!("{:<48}Obs per group:", "");
        }
        println!("{:<48}              min = {:>10}", "", meta.g_min);
        println!("{:<48}              avg = {:>10.1}", "", meta.g_avg);
        println!("{:<48}              max = {:>10}", "", meta.g_max);
        if is_normal {
            println!("{:<48}Integration pts.  = {:>10}", format!("Integration method: {}", meta.intmethod.as_str()), meta.n_quad);
        }
        println!("{:<48}Wald chi2({})      = {:>10.2}", "", meta.df_m, meta.chi2);
        println!("{:<48}Prob > chi2       = {:>10.4}", format!("Log likelihood = {}", coef_table::fmt_g(meta.ll, 10)), meta.p_val);
        let n_clust_opt = self.e_results.get("N_clust").and_then(Cell::as_number).map(|v| v.round() as usize);
        let clust_var_opt = self.e_results.get("clustvar").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None });
        if let (Some(nc), Some(cv)) = (n_clust_opt, clust_var_opt) {
            println!("{:>78}", format!("(Std. err. adjusted for {nc} clusters in {cv})"));
        }
        let mut extra = Vec::new();
        if is_normal {
            if let (Some(&lnsig2u), Some(&lnsig2u_se)) = (meta.theta_full.get(p_x), meta.ses_full.get(p_x)) {
                if lnsig2u.is_finite() {
                    extra.push(("/lnsig2u", lnsig2u, lnsig2u_se, None, None, lnsig2u - zc * lnsig2u_se, lnsig2u + zc * lnsig2u_se));
                    extra.push(("sigma_u", meta.sigma_u, 0.5 * meta.sigma_u * lnsig2u_se, None, None, (0.5 * (lnsig2u - zc * lnsig2u_se)).exp(), (0.5 * (lnsig2u + zc * lnsig2u_se)).exp()));
                }
            }
        } else if !is_fe {
            if let (Some(&lna_v), Some(&lna_se)) = (meta.theta_full.get(p_x), meta.ses_full.get(p_x)) {
                if lna_v.is_finite() {
                    let alpha_v = lna_v.exp();
                    extra.push(("/lnalpha", lna_v, lna_se, None, None, lna_v - zc * lna_se, lna_v + zc * lna_se));
                    extra.push(("alpha", alpha_v, alpha_v * lna_se, None, None, (lna_v - zc * lna_se).exp(), (lna_v + zc * lna_se).exp()));
                }
            }
        }
        print_cc_coef_rows(
            self.dataset.as_ref(),
            &meta.depvar,
            &meta.term_names,
            &meta.theta_full,
            &meta.ses_full,
            if show_irr { Some("IRR") } else { None },
            eff_level,
            meta.offset_name.as_deref(),
            meta.offset_is_log,
            &extra,
        );
        if is_normal {
            println!("LR test of sigma_u=0: chibar2(01) = {:.2}   Prob >= chibar2 = {:.3}", meta.chi2_c, meta.p_c);
        } else if !is_fe {
            println!("LR test of alpha=0: chibar2(01) = {:.2}   Prob >= chibar2 = {:.3}", meta.chi2_c, meta.p_c);
        }
    }

    // -----------------------------------------------------------------------
    // 3. `xttobit` and `xtintreg`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xttobit(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        self.exec_xt_cens_intreg("xttobit", rest, quiet)
    }

    pub(in crate::interpreter) fn exec_xtintreg(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        self.exec_xt_cens_intreg("xtintreg", rest, quiet)
    }

    fn exec_xt_cens_intreg(
        &mut self,
        cmd_name: &str,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let is_intreg = cmd_name == "xtintreg";
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse(cmd_name, options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        opts.accept_flag(&["nolog", "log", "tobit", "intreg", "noheader", "notable"]);
        let ll_raw = opts.value(&["ll"]);
        let ul_raw = opts.value(&["ul"]);
        let ivar_opt = opts.value(&["i", "group"]).map(|s| s.trim().to_string());
        let off_raw = opts.value(&["offset", "off"]);
        let intm_raw = opts.value(&["intmethod", "intm"]);
        let intpts_raw = opts.value(&["intpoints", "intp"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        let level_opt = opts.value(&["level", "l"]).map(|s| parse_level_option(&s)).transpose()?;
        opts.finish()?;
        if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
            return Err(rc_err(198, format!("vcetype robust/cluster not allowed in {cmd_name}")));
        }

        let (main_no_w, w) = split_weight_clause(main_raw)?;
        super::check_xt_weights("xttobit", false, &w)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_s);

        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
            let active_cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
            if active_cmd != cmd_name {
                return Err(rc_err(301, "last estimates not found"));
            }
            if noconstant || ll_raw.is_some() || ul_raw.is_some() || ivar_opt.is_some()
                || off_raw.is_some() || intm_raw.is_some() || intpts_raw.is_some()
            {
                return Err(rc_err(198, "estimation options not allowed on replay"));
            }
            let meta = self.last_xt_count_cens.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if meta.cmd != cmd_name {
                return Err(rc_err(301, "last estimates not found"));
            }
            let mut pnames = meta.term_names.clone();
            pnames.push("/sigma_u".to_string());
            pnames.push("/sigma_e".to_string());
            let tbl_dep = meta.depvar.split_whitespace().next().unwrap_or(&meta.depvar).to_string();
            let su_se = meta.ses_full.get(meta.term_names.len()).copied().unwrap_or(0.0);
            let se_se = meta.ses_full.get(meta.term_names.len() + 1).copied().unwrap_or(0.0);
            self.with_display_level(level_opt, |this| {
                let eff_level = this.level;
                this.r_matrices.insert("table".to_string(), build_r_table_cc(&pnames, &meta.theta_full, &meta.ses_full, eff_level, 0));
                this.r_results.insert("level".to_string(), Cell::Number(eff_level));
                if !quiet {
                    let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level / 100.0));
                    let title = if is_intreg { "Random-effects interval regression" } else { "Random-effects tobit regression" };
                    println!("{title:<48}Number of obs     = {:>10}", coef_table::fmt_int_commas(meta.n_obs));
                    let (r_lo, r_hi) = if meta.rho > 0.0 && meta.rho < 1.0 && meta.rho_se.is_finite() {
                        let lg = (meta.rho / (1.0 - meta.rho)).ln();
                        let se_lg = meta.rho_se / (meta.rho * (1.0 - meta.rho));
                        (1.0 / (1.0 + (-(lg - zc * se_lg)).exp()), 1.0 / (1.0 + (-(lg + zc * se_lg)).exp()))
                    } else {
                        (0.0, 1.0)
                    };
                    let extra = vec![
                        ("/sigma_u", meta.sigma_u, su_se, None, None, meta.sigma_u - zc * su_se, meta.sigma_u + zc * su_se),
                        ("/sigma_e", meta.sigma_e, se_se, None, None, meta.sigma_e - zc * se_se, meta.sigma_e + zc * se_se),
                        ("rho", meta.rho, meta.rho_se, None, None, r_lo, r_hi),
                    ];
                    print_cc_coef_rows(this.dataset.as_ref(), &tbl_dep, &meta.term_names, &meta.theta_full, &meta.ses_full, None, eff_level, None, false, &extra);
                }
            });
            return Ok(());
        }
        let ivar = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let intmethod = match intm_raw {
            Some(ref s) => IntMethod::parse(s)?,
            None => IntMethod::Mvaghermite,
        };
        let n_quad = match intpts_raw {
            Some(ref s) => s.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid intpoints({s})")))?.max(2),
            None => 12,
        };
        let ll_lim = match ll_raw {
            Some(ref s) => Some(s.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid ll({s})")))?),
            None => None,
        };
        let ul_lim = match ul_raw {
            Some(ref s) => Some(s.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid ul({s})")))?),
            None => None,
        };

        let (dep_in, rhs_tokens) = if is_intreg {
            if tokens.len() < 2 {
                return Err(rc_err(198, "xtintreg requires depvar1 depvar2"));
            }
            (format!("{} {}", tokens[0], tokens[1]), &tokens[2..])
        } else {
            if tokens.is_empty() {
                return Err(rc_err(198, "xttobit requires depvar"));
            }
            (tokens[0].clone(), &tokens[1..])
        };

        let (meta, res_su_se, res_se_se, res_raw_theta) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
            let (dcol1, dcol2, depvar_lbl) = if is_intreg {
                let c1 = ds.column_index(&tokens[0])?;
                let c2 = ds.column_index(&tokens[1])?;
                (c1, Some(c2), format!("{} {}", ds.variables[c1].name, ds.variables[c2].name))
            } else {
                let c1 = ds.column_index(&tokens[0])?;
                (c1, None, ds.variables[c1].name.clone())
            };
            let pcol = ds.column_index(&ivar)?;
            let off_col = match off_raw {
                Some(ref ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let raw_rows: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let (bare_names, terms) = expand_rhs_design(ds, rhs_tokens, &raw_rows)?;
            let has_cons = !noconstant;
            let mut term_names = bare_names;
            if has_cons { term_names.push("_cons".to_string()); }

            let mut pmap: BTreeMap<PanelKey, Vec<(usize, ObsCens)>> = BTreeMap::new();
            for &r in &raw_rows {
                let cells = &ds.rows[r];
                let Some(pk) = cells.get(pcol).and_then(PanelKey::from_cell) else { continue; };
                if let Some(oc) = off_col {
                    if cells.get(oc).and_then(Cell::as_number).is_none() { continue; }
                }
                if eval_x_cc(&terms, cells, has_cons, &[]).is_none() { continue; }
                let cens = if is_intreg {
                    let y1 = cells.get(dcol1).and_then(Cell::as_number);
                    let y2 = cells.get(dcol2.unwrap()).and_then(Cell::as_number);
                    match (y1, y2) {
                        (Some(a), Some(b)) if (a - b).abs() < 1e-12 => ObsCens::Uncensored(a),
                        (None, Some(b)) => ObsCens::Left(b),
                        (Some(a), None) => ObsCens::Right(a),
                        (Some(a), Some(b)) if a < b => ObsCens::Interval(a, b),
                        (Some(_), Some(_)) => {
                            return Err(rc_err(459, "depvar1 > depvar2 in some observations"));
                        }
                        _ => continue,
                    }
                } else {
                    let Some(yv) = cells.get(dcol1).and_then(Cell::as_number) else { continue; };
                    if let Some(ll) = ll_lim {
                        if yv <= ll + 1e-12 {
                            pmap.entry(pk).or_default().push((r, ObsCens::Left(ll)));
                            continue;
                        }
                    }
                    if let Some(ul) = ul_lim {
                        if yv >= ul - 1e-12 {
                            pmap.entry(pk).or_default().push((r, ObsCens::Right(ul)));
                            continue;
                        }
                    }
                    ObsCens::Uncensored(yv)
                };
                pmap.entry(pk).or_default().push((r, cens));
            }
            if pmap.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let mut sample_mask = vec![false; ds.row_count()];
            let mut panels_loc = Vec::with_capacity(pmap.len());
            let mut cens_vec = Vec::new();
            let mut x_mat = Vec::new();
            let mut off_vec = Vec::new();
            for grp in pmap.values() {
                let mut pl = Vec::with_capacity(grp.len());
                for &(r, c) in grp {
                    sample_mask[r] = true;
                    pl.push(cens_vec.len());
                    cens_vec.push(c);
                    x_mat.push(eval_x_cc(&terms, &ds.rows[r], has_cons, &[]).unwrap());
                    off_vec.push(off_col.and_then(|oc| ds.rows[r][oc].as_number()).unwrap_or(0.0));
                }
                panels_loc.push(pl);
            }
            let n_obs = cens_vec.len();
            let n_groups = panels_loc.len();
            let g_min = panels_loc.iter().map(|g| g.len()).min().unwrap_or(0);
            let g_max = panels_loc.iter().map(|g| g.len()).max().unwrap_or(0);
            let g_avg = n_obs as f64 / n_groups as f64;
            let init_ov = self.quadchk_init_override.take();
            let res = fit_xt_re_intreg(&panels_loc, &cens_vec, &x_mat, &off_vec, has_cons, intmethod, n_quad, init_ov.as_deref())?;
            let meta = XtCountCensMeta {
                cmd: cmd_name.to_string(),
                model: "re".to_string(),
                depvar: depvar_lbl, depvar_col: dcol1, ivar, term_names, terms, noconstant,
                offset_col: off_col, offset_is_log: false, offset_name: off_raw.clone(),
                theta_full: res.theta_full, vcov_full: res.vcov_full, ses_full: res.ses_full,
                sample_mask, n_obs, n_groups, g_min, g_avg, g_max,
                ll: res.ll, ll_c: res.ll_c, chi2: res.chi2, df_m: res.df_m,
                p_val: res.p_val, chi2_c: res.chi2_c, p_c: res.p_c,
                r_val: f64::NAN, s_val: f64::NAN,
                sigma_u: res.sigma_u, sigma_e: res.sigma_e, rho: res.rho, rho_se: res.rho_se,
                n_unc: res.n_unc, n_lc: res.n_lc, n_rc: res.n_rc, n_int: res.n_int,
                ll_lim, ul_lim, intmethod, n_quad, converged: res.converged,
            };
            (meta, res.sigma_u_se, res.sigma_e_se, res.raw_theta)
        };

        let mut pnames = meta.term_names.clone();
        pnames.push("/sigma_u".to_string());
        pnames.push("/sigma_e".to_string());
        let k_tot = pnames.len();
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        e_map.insert("depvar".to_string(), Cell::String(meta.depvar.clone()));
        e_map.insert("ivar".to_string(), Cell::String(meta.ivar.clone()));
        e_map.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        e_map.insert("chi2_ct".to_string(), Cell::String("LR".to_string()));
        e_map.insert("vce".to_string(), Cell::String("oim".to_string()));
        e_map.insert("intmethod".to_string(), Cell::String(meta.intmethod.as_str().to_string()));
        e_map.insert("distrib".to_string(), Cell::String("Gaussian".to_string()));
        e_map.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        e_map.insert("N_g".to_string(), Cell::Number(meta.n_groups as f64));
        e_map.insert("N_unc".to_string(), Cell::Number(meta.n_unc as f64));
        e_map.insert("N_lc".to_string(), Cell::Number(meta.n_lc as f64));
        e_map.insert("N_rc".to_string(), Cell::Number(meta.n_rc as f64));
        if is_intreg {
            e_map.insert("N_int".to_string(), Cell::Number(meta.n_int as f64));
            e_map.insert("k_eq".to_string(), Cell::Number(3.0));
            e_map.insert("k_eq_model".to_string(), Cell::Number(1.0));
            e_map.insert("k_dv".to_string(), Cell::Number(2.0));
        }
        e_map.insert("k".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("k_aux".to_string(), Cell::Number(2.0));
        e_map.insert("rank".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("df_m".to_string(), Cell::Number(meta.df_m as f64));
        e_map.insert("g_min".to_string(), Cell::Number(meta.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(meta.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(meta.g_max as f64));
        e_map.insert("ll".to_string(), Cell::Number(meta.ll));
        e_map.insert("ll_c".to_string(), Cell::Number(meta.ll_c));
        e_map.insert("chi2".to_string(), Cell::Number(meta.chi2));
        e_map.insert("chi2_c".to_string(), Cell::Number(meta.chi2_c));
        e_map.insert("p".to_string(), Cell::Number(meta.p_val));
        e_map.insert("p_c".to_string(), Cell::Number(meta.p_c));
        e_map.insert("sigma_u".to_string(), Cell::Number(meta.sigma_u));
        e_map.insert("sigma_e".to_string(), Cell::Number(meta.sigma_e));
        e_map.insert("rho".to_string(), Cell::Number(meta.rho));
        e_map.insert("n_quad".to_string(), Cell::Number(meta.n_quad as f64));
        e_map.insert("converged".to_string(), Cell::Number(if meta.converged { 1.0 } else { 0.0 }));
        if let Some(ul) = meta.ul_lim { e_map.insert("ulopt".to_string(), Cell::String(format!("{ul}"))); }
        if let Some(ll) = meta.ll_lim { e_map.insert("llopt".to_string(), Cell::String(format!("{ll}"))); }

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
        let fitted = FittedRegression {
            kind: ModelKind::Tobit,
            depvar_col: meta.depvar_col,
            depvar_name: meta.depvar.split_whitespace().next().unwrap_or(&meta.depvar).to_string(),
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
            rank: k_tot, vce: vce.clone(), n_clust: None,
            offset_col: meta.offset_col, offset_is_log: meta.offset_is_log,
            categories: Vec::new(), base_outcome: None, extra_e: e_map.clone(),
        };
        self.clear_xt_est_state();
        self.e_results = e_map.clone();
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(meta.sample_mask.clone());
        self.last_regression = Some(fitted);
        let eff_level_cc = level_opt.unwrap_or(self.level);
        self.r_results.insert("level".to_string(), Cell::Number(eff_level_cc));
        self.r_matrices.insert("table".to_string(), build_r_table_cc(&pnames, &meta.theta_full, &meta.ses_full, eff_level_cc, 0));
        let mut quad_extra = HashMap::new();
        if let Some(ll) = meta.ll_lim {
            quad_extra.insert("ll".to_string(), format!("{ll}"));
        }
        if let Some(ul) = meta.ul_lim {
            quad_extra.insert("ul".to_string(), format!("{ul}"));
        }
        self.last_quadchk = Some(QuadchkSpec {
            cmd: cmd_name.to_string(),
            depvar: dep_in,
            rhs_tokens: rhs_tokens.to_vec(),
            panel_var: meta.ivar.clone(),
            time_var: None,
            mask: meta.sample_mask.clone(),
            offset_var: off_raw,
            offset_is_log: false,
            noconstant: meta.noconstant,
            intmethod,
            intpoints: n_quad,
            vce,
            extra_opts: quad_extra,
            orig_ll: meta.ll,
            orig_param_names: pnames,
            orig_coefs: meta.theta_full.clone(),
            orig_raw_theta: res_raw_theta,
        });
        self.last_xt_count_cens = Some(meta.clone());

        if !quiet {
            let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level_cc / 100.0));
            let title = if is_intreg {
                "Random-effects interval regression"
            } else {
                "Random-effects tobit regression"
            };
            println!("{title:<48}Number of obs     = {:>10}", coef_table::fmt_int_commas(meta.n_obs));
            println!("{:<48}Uncensored        = {:>10}", "", coef_table::fmt_int_commas(meta.n_unc));
            if !is_intreg {
                let ll_s = meta.ll_lim.map(|v| format!("{v:.2}")).unwrap_or_else(|| "-inf".to_string());
                let ul_s = meta.ul_lim.map(|v| format!("{v:.2}")).unwrap_or_else(|| "+inf".to_string());
                println!("{:<48}Left-censored     = {:>10}", format!("Limits: Lower = {ll_s}"), coef_table::fmt_int_commas(meta.n_lc));
                println!("{:<48}Right-censored    = {:>10}", format!("        Upper = {ul_s}"), coef_table::fmt_int_commas(meta.n_rc));
            } else {
                println!("{:<48}Left-censored     = {:>10}", "", coef_table::fmt_int_commas(meta.n_lc));
                println!("{:<48}Right-censored    = {:>10}", "", coef_table::fmt_int_commas(meta.n_rc));
                println!("{:<48}Interval-cens.    = {:>10}", "", coef_table::fmt_int_commas(meta.n_int));
            }
            println!("{:<48}Number of groups  = {:>10}", format!("Group variable: {}", meta.ivar), coef_table::fmt_int_commas(meta.n_groups));
            println!("{:<48}Obs per group:", "Random effects u_i ~ Gaussian");
            println!("{:<48}              min = {:>10}", "", meta.g_min);
            println!("{:<48}              avg = {:>10.1}", "", meta.g_avg);
            println!("{:<48}              max = {:>10}", "", meta.g_max);
            println!("{:<48}Integration pts.  = {:>10}", format!("Integration method: {}", meta.intmethod.as_str()), meta.n_quad);
            println!("{:<48}Wald chi2({})      = {:>10.2}", "", meta.df_m, meta.chi2);
            println!("{:<48}Prob > chi2       = {:>10.4}", format!("Log likelihood = {}", coef_table::fmt_g(meta.ll, 10)), meta.p_val);

            let zu = meta.sigma_u / res_su_se.max(1e-30);
            let ze = meta.sigma_e / res_se_se.max(1e-30);
            let pu = 2.0 * (1.0 - normal_cdf(zu.abs()));
            let pe = 2.0 * (1.0 - normal_cdf(ze.abs()));
            // Logit-scale CI for rho
            let (r_lo, r_hi) = if meta.rho > 0.0 && meta.rho < 1.0 && meta.rho_se.is_finite() {
                let lg = (meta.rho / (1.0 - meta.rho)).ln();
                let se_lg = meta.rho_se / (meta.rho * (1.0 - meta.rho));
                let lo = 1.0 / (1.0 + (-(lg - zc * se_lg)).exp());
                let hi = 1.0 / (1.0 + (-(lg + zc * se_lg)).exp());
                (lo, hi)
            } else {
                (0.0, 1.0)
            };
            let extra = vec![
                ("/sigma_u", meta.sigma_u, res_su_se, Some(zu), Some(pu), meta.sigma_u - zc * res_su_se, meta.sigma_u + zc * res_su_se),
                ("/sigma_e", meta.sigma_e, res_se_se, Some(ze), Some(pe), meta.sigma_e - zc * res_se_se, meta.sigma_e + zc * res_se_se),
                ("rho", meta.rho, meta.rho_se, None, None, r_lo, r_hi),
            ];
            let tbl_dep = meta.depvar.split_whitespace().next().unwrap_or(&meta.depvar);
            print_cc_coef_rows(self.dataset.as_ref(), tbl_dep, &meta.term_names, &meta.theta_full, &meta.ses_full, None, eff_level_cc, None, false, &extra);
            println!("LR test of sigma_u=0: chibar2(01) = {:.2}   Prob >= chibar2 = {:.3}", meta.chi2_c, meta.p_c);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // 4. `predict` hook for `xtnbreg`, `xtpoisson`, `xttobit`, `xtintreg`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xt_count_cens_predict(
        &mut self,
        rest: &str,
    ) -> Result<bool, String> {
        let cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        let cmd2 = self.e_results.get("cmd2").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        let is_pa_nb = cmd == "xtgee" && cmd2 == "xtnbreg";
        if is_pa_nb {
            return Ok(false); // handled by exec_xt_nonlinear_predict!
        }
        if !matches!(cmd, "xtnbreg" | "xtpoisson" | "xttobit" | "xtintreg") {
            return Ok(false);
        }
        let Some(meta) = self.last_xt_count_cens.clone() else {
            return Ok(false);
        };
        let (main_raw, options) = split_comma(rest.trim());
        let (vars_raw, qualifiers) = split_qualifiers(main_raw)?;
        let mut stat = "xb".to_string();
        let mut nooffset = false;
        let mut b_lo = f64::NEG_INFINITY;
        let mut b_hi = f64::INFINITY;
        let mut pr0_bounds: Option<(f64, f64)> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["pr0"]) {
                let pb = parse_two_bounds(&inner, false)?;
                validate_pr0_bounds(pb.0, pb.1)?;
                pr0_bounds = Some(pb);
                stat = "pr0".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["pr"]) {
                let (a, b) = parse_two_bounds(&inner, true)?;
                b_lo = a; b_hi = b;
                stat = "pr".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["e"]) {
                let (a, b) = parse_two_bounds(&inner, true)?;
                b_lo = a; b_hi = b;
                stat = "e".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["ystar"]) {
                let (a, b) = parse_two_bounds(&inner, true)?;
                b_lo = a; b_hi = b;
                stat = "ystar".to_string();
            } else if low == "nooffset" {
                nooffset = true;
            } else if matches!(low.as_str(), "xb" | "stdp" | "stdf" | "nu0" | "iru0" | "n") {
                stat = low;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed in predict")));
            }
        }
        let is_count = matches!(meta.cmd.as_str(), "xtnbreg" | "xtpoisson");
        let is_cens = matches!(meta.cmd.as_str(), "xttobit" | "xtintreg");
        if is_count && matches!(stat.as_str(), "pr" | "e" | "ystar" | "stdf") {
            return Err(rc_err(198, format!("option {stat} not allowed after {}", meta.cmd)));
        }
        if is_cens && matches!(stat.as_str(), "nu0" | "iru0" | "pr0" | "n") {
            return Err(rc_err(198, format!("option {stat} not allowed after {}", meta.cmd)));
        }
        if stat == "pr0" && (!is_count || meta.model != "re") {
            return Err(rc_err(198, format!("pr0() is only allowed after {}, re", meta.cmd)));
        }
        if stat == "pr0" {
            let (a, b) = pr0_bounds.unwrap();
            if a.is_finite() && (a < 0.0 || (a - a.round()).abs() > 1e-9) {
                return Err(rc_err(198, "argument to pr0() must be a nonnegative integer"));
            }
            if b.is_finite() && (b < 0.0 || (b - b.round()).abs() > 1e-9) {
                return Err(rc_err(198, "argument to pr0() must be a nonnegative integer"));
            }
            if a.is_finite() && b.is_finite() && b < a - 1e-9 {
                return Err(rc_err(198, "upper bound of pr0() must be >= lower bound"));
            }
        }
        if stat == "n" && !(meta.cmd == "xtpoisson" && meta.model == "re") {
            return Err(rc_err(198, "option n is only allowed after xtpoisson, re"));
        }
        let (vtype, newvar) = super::parse_xt_single_predict_var(&vars_raw)?;
        let has_cons = !meta.noconstant;
        let p_x = meta.term_names.len();
        let sigma_marg = if meta.sigma_u.is_finite() && meta.sigma_e.is_finite() {
            (meta.sigma_u * meta.sigma_u + meta.sigma_e * meta.sigma_e).sqrt()
        } else { 1.0 };

        let (out_vals, n_miss) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut vals = vec![Cell::Missing; ds.row_count()];
            let mut miss = 0usize;
            for r in 0..ds.row_count() {
                if !mask[r] { miss += 1; continue; }
                let cells = &ds.rows[r];
                let Some(x) = eval_x_cc(&meta.terms, cells, has_cons, &[]) else { miss += 1; continue; };
                let mut xb_no: f64 = 0.0;
                for j in 0..p_x { xb_no += x[j] * meta.theta_full[j]; }
                let off_val = if let Some(oc) = meta.offset_col {
                    match cells.get(oc).and_then(Cell::as_number) {
                        Some(ov) if meta.offset_is_log && ov > 0.0 => Some(ov.ln()),
                        Some(ov) if !meta.offset_is_log => Some(ov),
                        _ => None,
                    }
                } else { Some(0.0) };
                let eff_off = if nooffset { Some(0.0) } else { off_val };
                let val_opt = match stat.as_str() {
                    "xb" => eff_off.map(|o| xb_no + o),
                    "stdp" => {
                        let mut v = 0.0;
                        for a in 0..p_x {
                            for b in 0..p_x {
                                v += x[a] * meta.vcov_full[a][b] * x[b];
                            }
                        }
                        Some(v.max(0.0).sqrt())
                    }
                    "stdf" => {
                        let mut v = 0.0;
                        for a in 0..p_x {
                            for b in 0..p_x {
                                v += x[a] * meta.vcov_full[a][b] * x[b];
                            }
                        }
                        Some((v.max(0.0) + sigma_marg * sigma_marg).sqrt())
                    }
                    "nu0" => eff_off.map(|o| (xb_no + o).exp()),
                    "iru0" => Some(xb_no.exp()),
                    "n" => eff_off.map(|o| {
                        let fr = if meta.n_quad > 0 { 0.5 * meta.sigma_u * meta.sigma_u } else { 0.0 };
                        (xb_no + o + fr).exp()
                    }),
                    "pr0" => {
                        let (a, b) = pr0_bounds.unwrap();
                        let is_pois = meta.cmd == "xtpoisson";
                        let delta_opt = if is_pois {
                            Some(0.0)
                        } else if meta.r_val.is_finite()
                            && meta.r_val > 1.0
                            && meta.s_val.is_finite()
                            && meta.s_val > 0.0
                        {
                            Some(meta.s_val / (meta.r_val - 1.0))
                        } else {
                            None
                        };
                        match (eff_off, delta_opt) {
                            (Some(o), Some(delta)) => {
                                let mu = (xb_no + o).exp();
                                let pmf = |k: usize| if is_pois { pois_pmf(k, mu) } else { nb_re_pmf(k, mu, delta) };
                                let k0 = if a.is_finite() { a.max(0.0).round() as usize } else { 0 };
                                if b.is_infinite() {
                                    let mut cdf = 0.0;
                                    for k in 0..k0 { cdf += pmf(k); }
                                    Some((1.0 - cdf).clamp(0.0, 1.0))
                                } else {
                                    let k1 = b.max(0.0).round() as usize;
                                    let mut s = 0.0;
                                    for k in k0..=k1 { s += pmf(k); }
                                    Some(s.clamp(0.0, 1.0))
                                }
                            }
                            _ => None,
                        }
                    }
                    "pr" | "e" | "ystar" => {
                        let xb_use = eff_off.map(|o| xb_no + o);
                        xb_use.map(|xb| trunc_cens_eval(&stat, xb, sigma_marg, b_lo, b_hi))
                    }
                    _ => None,
                };
                match val_opt {
                    Some(v) if v.is_finite() => vals[r] = Cell::Number(v),
                    _ => miss += 1,
                }
            }
            (vals, miss)
        };
        if n_miss > 0 {
            println!("({n_miss} missing values generated)");
        }
        let ds_mut = self.dataset.as_mut().unwrap();
        if ds_mut.variable_index(&newvar).is_some() {
            return Err(rc_err(110, format!("variable {newvar} already defined")));
        }
        ds_mut.add_variable(newvar, vtype, out_vals)?;
        Ok(true)
    }

    // -----------------------------------------------------------------------
    // 5. `margins` hook for `xtnbreg`, `xttobit`, `xtintreg`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xt_count_cens_margins(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let cmd = self.e_results.get("cmd").and_then(|c| if let Cell::String(s) = c { Some(s.as_str()) } else { None }).unwrap_or("");
        if !matches!(cmd, "xtpoisson" | "xtnbreg" | "xttobit" | "xtintreg") {
            return Ok(false);
        }
        let Some(meta) = self.last_xt_count_cens.clone() else {
            return Ok(false);
        };
        if meta.model == "pa" {
            return Ok(false);
        }
        let is_pois_normal = meta.cmd == "xtpoisson" && meta.model == "re" && meta.n_quad > 0;

        let (main_raw, options) = split_comma(rest.trim());
        let (main_s, qualifiers) = split_qualifiers(main_raw)?;
        let main_vars = split_names(main_s.trim());
        let opts = super::parse_xt_margins_opts(options, false, true)?;
        let eff_level = opts.level.unwrap_or(self.level);
        let dydx_var = opts.dydx_raw;
        let predict_raw = opts.predict_raw;
        let at_clauses = opts.at_clauses;
        let (pred_stat, b_lo, b_hi) = if let Some(ref pr) = predict_raw {
            let low = pr.trim().to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(pr, &["pr0"]) {
                if !matches!(meta.cmd.as_str(), "xtnbreg" | "xtpoisson") || meta.model != "re" {
                    return Err(rc_err(198, format!("option predict(pr0) not allowed with margins after {}", meta.cmd)));
                }
                let (a, b) = parse_two_bounds(&inner, false)?;
                validate_pr0_bounds(a, b)?;
                ("pr0".to_string(), a, b)
            } else if let Some(inner) = parse_paren_option(pr, &["pr"]) {
                if !matches!(meta.cmd.as_str(), "xttobit" | "xtintreg") {
                    return Err(rc_err(198, format!("option predict(pr) not allowed with margins after {}", meta.cmd)));
                }
                let (a, b) = parse_two_bounds(&inner, true)?;
                ("pr".to_string(), a, b)
            } else if let Some(inner) = parse_paren_option(pr, &["e"]) {
                if !matches!(meta.cmd.as_str(), "xttobit" | "xtintreg") {
                    return Err(rc_err(198, format!("option predict(e) not allowed with margins after {}", meta.cmd)));
                }
                let (a, b) = parse_two_bounds(&inner, true)?;
                ("e".to_string(), a, b)
            } else if let Some(inner) = parse_paren_option(pr, &["ystar"]) {
                if !matches!(meta.cmd.as_str(), "xttobit" | "xtintreg") {
                    return Err(rc_err(198, format!("option predict(ystar) not allowed with margins after {}", meta.cmd)));
                }
                let (a, b) = parse_two_bounds(&inner, true)?;
                ("ystar".to_string(), a, b)
            } else if low == "xb" {
                ("xb".to_string(), f64::NEG_INFINITY, f64::INFINITY)
            } else if matches!(low.as_str(), "nu0" | "iru0") && matches!(meta.cmd.as_str(), "xtpoisson" | "xtnbreg") {
                (low, f64::NEG_INFINITY, f64::INFINITY)
            } else if low == "n" && meta.cmd == "xtpoisson" && meta.model == "re" {
                ("n".to_string(), f64::NEG_INFINITY, f64::INFINITY)
            } else {
                return Err(rc_err(
                    198,
                    format!("option predict({low}) not allowed with margins after {}", meta.cmd),
                ));
            }
        } else if is_pois_normal {
            ("n".to_string(), f64::NEG_INFINITY, f64::INFINITY)
        } else {
            ("xb".to_string(), f64::NEG_INFINITY, f64::INFINITY)
        };

        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no variables defined"))?;
        let rows = self.select_xt_margins_rows(ds, &qualifiers, &meta.sample_mask, opts.noesample)?;
        let n_obs = rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }
        let has_cons = !meta.noconstant;
        let p_x = meta.term_names.len();
        let full_dim = meta.theta_full.len();

        let at_scenarios = super::expand_at_clauses(ds, &at_clauses)?;
        let ml_levels = super::expand_marginlist_levels(ds, &main_vars, &rows)?;
        let scenarios: Vec<(Vec<(usize, f64)>, String)> = match (at_scenarios.is_empty(), ml_levels.is_empty()) {
            (true, true) => vec![(Vec::new(), String::new())],
            (false, true) => at_scenarios,
            (true, false) => ml_levels,
            (false, false) => {
                let mut crossed = Vec::with_capacity(at_scenarios.len() * ml_levels.len());
                for (ov_a, lbl_a) in &at_scenarios {
                    for (ov_m, lbl_m) in &ml_levels {
                        let mut ov = ov_a.clone();
                        ov.extend_from_slice(ov_m);
                        let lbl = if lbl_a.is_empty() {
                            lbl_m.clone()
                        } else {
                            format!("{lbl_a}#{lbl_m}")
                        };
                        crossed.push((ov, lbl));
                    }
                }
                crossed
            }
        };

        let is_pois_cmd = meta.cmd == "xtpoisson";
        let atm_ctx = if opts.atmeans {
            Some(super::AtmeansCtx::build(ds, &meta.terms, &rows))
        } else {
            None
        };
        let off_mean = if opts.atmeans && !opts.nooffset {
            meta.offset_col.map(|oc| {
                let mut s = 0.0;
                let mut c = 0usize;
                for &r in &rows {
                    if let Some(v) = ds.rows[r][oc].as_number() {
                        s += if meta.offset_is_log { v.ln() } else { v };
                        c += 1;
                    }
                }
                if c > 0 { s / (c as f64) } else { 0.0 }
            }).unwrap_or(0.0)
        } else {
            0.0
        };
        let eval_x_pred = |th: &[f64], x: &[f64], off: f64| -> f64 {
            let sig = if matches!(meta.cmd.as_str(), "xttobit" | "xtintreg") {
                (th[p_x] * th[p_x] + th[p_x + 1] * th[p_x + 1]).sqrt()
            } else {
                1.0
            };
            let (r_v, s_v) = if meta.cmd == "xtnbreg" && meta.model == "re" {
                (th[p_x].exp(), th[p_x + 1].exp())
            } else {
                (1.0, 1.0)
            };
            let delta = if is_pois_cmd {
                0.0
            } else if r_v.is_finite() && r_v > 1.0 && s_v.is_finite() && s_v > 0.0 {
                s_v / (r_v - 1.0)
            } else {
                f64::NAN
            };
            let mut xb_no = 0.0;
            for j in 0..p_x {
                xb_no += x[j] * th[j];
            }
            let xb = xb_no + off;
            match pred_stat.as_str() {
                "xb" => xb,
                "nu0" => xb.exp(),
                "iru0" => xb_no.exp(),
                "n" => (xb + if is_pois_normal { 0.5 * th[p_x].exp() } else { 0.0 }).exp(),
                "pr0" => {
                    if !is_pois_cmd && !delta.is_finite() {
                        return f64::NAN;
                    }
                    let mu = xb.exp();
                    let pmf = |k: usize| if is_pois_cmd { pois_pmf(k, mu) } else { nb_re_pmf(k, mu, delta) };
                    if b_hi.is_infinite() {
                        let k0 = b_lo.max(0.0).round() as usize;
                        let mut cdf = 0.0;
                        for k in 0..k0 {
                            cdf += pmf(k);
                        }
                        (1.0 - cdf).clamp(0.0, 1.0)
                    } else {
                        let k0 = b_lo.max(0.0).round() as usize;
                        let k1 = b_hi.max(0.0).round() as usize;
                        let mut s = 0.0;
                        for k in k0..=k1 {
                            s += pmf(k);
                        }
                        s.clamp(0.0, 1.0)
                    }
                }
                "pr" | "e" | "ystar" => trunc_cens_eval(&pred_stat, xb, sig, b_lo, b_hi),
                _ => unreachable!("validated predict statistic"),
            }
        };
        let eval_row_val = |th: &[f64], row: usize, ovs: &[(usize, f64)]| -> Option<f64> {
            let cells = &ds.rows[row];
            let x = eval_x_cc(&meta.terms, cells, has_cons, ovs)?;
            let off = if opts.nooffset {
                0.0
            } else {
                meta.offset_col
                    .and_then(|oc| cells[oc].as_number())
                    .map(|v| if meta.offset_is_log { v.ln() } else { v })
                    .unwrap_or(0.0)
            };
            Some(eval_x_pred(th, &x, off))
        };

        let eval_one = |th: &[f64], ovs: &[(usize, f64)]| -> f64 {
            if let Some(ref ctx) = atm_ctx {
                let x = super::eval_x_atmeans(ctx, &meta.terms, has_cons, ovs);
                return eval_x_pred(th, &x, off_mean);
            }
            let mut sum = 0.0;
            for &row in &rows {
                if let Some(val) = eval_row_val(th, row, ovs) {
                    sum += val;
                }
            }
            sum / (n_obs as f64)
        };

        let is_fac_cc = |dv: &str| -> bool {
            let vl = dv.to_ascii_lowercase();
            meta.term_names.iter().any(|tn| {
                tn.split('#').any(|pt| {
                    pt.split_once('.').is_some_and(|(pfx, vn)| {
                        !pfx.eq_ignore_ascii_case("c") && vn.eq_ignore_ascii_case(&vl)
                    })
                })
            })
        };

        let dydx_vars: Vec<String> = match &dydx_var {
            Some(dv_raw) => {
                let raw_t = dv_raw.trim();
                if raw_t == "*" || raw_t.eq_ignore_ascii_case("_all") {
                    let mut seen: Vec<String> = Vec::new();
                    for tn in &meta.term_names {
                        if tn == "_cons" {
                            continue;
                        }
                        for pt in tn.split('#') {
                            let vn = pt
                                .split_once('.')
                                .map(|(_, v)| v)
                                .unwrap_or(pt)
                                .trim();
                            if !vn.is_empty()
                                && !seen.iter().any(|s| s.eq_ignore_ascii_case(vn))
                            {
                                seen.push(vn.to_string());
                            }
                        }
                    }
                    seen
                } else {
                    split_names(raw_t)
                }
            }
            None => Vec::new(),
        };
        enum DydxItem {
            Cont { var: String, col: usize },
            Fac { var: String, col: usize, base: f64, level: f64, label: String },
        }
        impl DydxItem {
            fn label(&self) -> &str {
                match self {
                    Self::Cont { var, .. } => var.as_str(),
                    Self::Fac { label, .. } => label.as_str(),
                }
            }
            fn is_fac(&self) -> bool {
                matches!(self, Self::Fac { .. })
            }
        }
        let mut dydx_items: Vec<DydxItem> = Vec::new();
        for dv in &dydx_vars {
            let col = ds.column_index(dv)?;
            if is_fac_cc(dv) {
                let (base, non_base) =
                    super::factor_levels_for_dydx(ds, col, &rows, &meta.term_names, dv);
                for lv in non_base {
                    let ls = super::fmt_margin_num(lv);
                    dydx_items.push(DydxItem::Fac {
                        var: dv.clone(),
                        col,
                        base,
                        level: lv,
                        label: format!("{ls}.{dv}"),
                    });
                }
            } else {
                dydx_items.push(DydxItem::Cont {
                    var: dv.clone(),
                    col,
                });
            }
        }

        let eval_vec = |th: &[f64]| -> Vec<f64> {
            if dydx_items.is_empty() {
                scenarios.iter().map(|(ovs, _)| eval_one(th, ovs)).collect()
            } else {
                let mut out = Vec::with_capacity(dydx_items.len() * scenarios.len());
                for item in &dydx_items {
                    for (ovs, _) in &scenarios {
                        let v = match item {
                            DydxItem::Fac { col, base, level, .. } => {
                                let mut ov0 = ovs.clone();
                                let mut ov1 = ovs.clone();
                                ov0.push((*col, *base));
                                ov1.push((*col, *level));
                                eval_one(th, &ov1) - eval_one(th, &ov0)
                            }
                            DydxItem::Cont { col, .. } => {
                                if let Some(ref ctx) = atm_ctx {
                                    let base_v = ovs
                                        .iter()
                                        .rev()
                                        .find(|&&(c, _)| c == *col)
                                        .map(|&(_, v)| v)
                                        .unwrap_or_else(|| ctx.col_mean(*col));
                                    let h = 1e-5 * (1.0 + base_v.abs());
                                    let mut ov_p = ovs.clone();
                                    let mut ov_m = ovs.clone();
                                    ov_p.push((*col, base_v + h));
                                    ov_m.push((*col, base_v - h));
                                    let xp = super::eval_x_atmeans(ctx, &meta.terms, has_cons, &ov_p);
                                    let xm = super::eval_x_atmeans(ctx, &meta.terms, has_cons, &ov_m);
                                    (eval_x_pred(th, &xp, off_mean) - eval_x_pred(th, &xm, off_mean)) / (2.0 * h)
                                } else {
                                    let mut sum = 0.0;
                                    for &row in &rows {
                                        let base_v = ovs
                                            .iter()
                                            .rev()
                                            .find(|&&(c, _)| c == *col)
                                            .map(|&(_, v)| v)
                                            .or_else(|| ds.rows[row][*col].as_number())
                                            .unwrap_or(0.0);
                                        let h = 1e-5 * (1.0 + base_v.abs());
                                        let mut ov_p = ovs.clone();
                                        let mut ov_m = ovs.clone();
                                        ov_p.push((*col, base_v + h));
                                        ov_m.push((*col, base_v - h));
                                        if let (Some(fp), Some(fm)) = (
                                            eval_row_val(th, row, &ov_p),
                                            eval_row_val(th, row, &ov_m),
                                        ) {
                                            sum += (fp - fm) / (2.0 * h);
                                        }
                                    }
                                    sum / (n_obs as f64)
                                }
                            }
                        };
                        out.push(v);
                    }
                }
                out
            }
        };

        let vals = eval_vec(&meta.theta_full);
        let m_len = vals.len();
        let (v_out, ses) = if opts.nose {
            (vec![vec![0.0; m_len]; m_len], vec![0.0; m_len])
        } else {
            let mut jac = vec![vec![0.0; full_dim]; m_len];
            let mut th = meta.theta_full.clone();
            for j in 0..full_dim {
                let h = 1e-6 * (1.0 + th[j].abs());
                let o = th[j];
                th[j] = o + h; let fp = eval_vec(&th);
                th[j] = o - h; let fm = eval_vec(&th);
                th[j] = o;
                for a in 0..m_len { jac[a][j] = (fp[a] - fm[a]) / (2.0 * h); }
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
        let has_single_empty_scenario = scenarios.len() == 1 && scenarios[0].1.is_empty();
        let names: Vec<String> = if !dydx_items.is_empty() {
            if has_single_empty_scenario {
                dydx_items.iter().map(|it| it.label().to_string()).collect()
            } else if dydx_items.len() == 1 {
                (1..=m_len).map(|i| format!("{i}")).collect()
            } else {
                let mut nms = Vec::with_capacity(m_len);
                for it in &dydx_items {
                    for si in 1..=scenarios.len() {
                        nms.push(format!("{si}.{}", it.label()));
                    }
                }
                nms
            }
        } else if !main_vars.is_empty() {
            scenarios.iter().map(|(_, lbl)| lbl.clone()).collect()
        } else if has_single_empty_scenario {
            vec!["_cons".to_string()]
        } else {
            (1..=m_len).map(|i| format!("{i}")).collect()
        };
        let mut b_mat = StataMatrix::new(1, m_len, vals.clone());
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
        self.r_matrices.insert("table".to_string(), build_r_table_cc(&names, &vals, &ses, eff_level, 0));

        if !quiet {
            let zc = normal_inv_cdf(0.5 + 0.5 * (eff_level / 100.0));
            let lvl_s = coef_table::fmt_level(eff_level);
            let title = if dydx_var.is_some() { "Average marginal effects" } else { "Predictive margins" };
            println!("{title:<48}Number of obs = {:>10}", coef_table::fmt_int_commas(n_obs));
            println!("Model VCE: OIM");
            if pred_stat == "pr" && b_lo.is_infinite() && b_hi.is_finite() {
                let d0 = meta.depvar.split_whitespace().next().unwrap_or(&meta.depvar);
                println!("Expression: Pr({d0}<{b_hi:.2}), predict(pr(.,{b_hi:.2}))");
            } else {
                println!("Expression: predict({pred_stat})");
            }
            if dydx_items.len() == 1 {
                println!("dy/dx wrt: {}", dydx_items[0].label());
            }
            for (si, (_, desc)) in scenarios.iter().enumerate() {
                if !desc.is_empty() {
                    let mut parts: Vec<String> = desc
                        .split_whitespace()
                        .map(|tok| {
                            if let Some((k, v)) = tok.split_once('=') {
                                format!("{k} = {v}")
                            } else {
                                tok.to_string()
                            }
                        })
                        .collect();
                    if dydx_items.len() == 1 {
                        let lead = match &dydx_items[0] {
                            DydxItem::Cont { var, .. } | DydxItem::Fac { var, .. } => var.to_ascii_lowercase(),
                        };
                        if let Some(pos) = parts.iter().position(|p| {
                            p.split_once('=')
                                .is_some_and(|(k, _)| k.trim().eq_ignore_ascii_case(&lead))
                        }) {
                            let item = parts.remove(pos);
                            parts.insert(0, item);
                        }
                    }
                    println!("{}._at: {}", si + 1, parts.join(" "));
                }
            }
            println!();
            let line = "-".repeat(78);
            println!("{line}");
            if let [DydxItem::Fac { var, base, label, .. }] = dydx_items.as_slice() {
                println!("{}.{var}  (base outcome)", super::fmt_margin_num(*base));
                println!("{label}");
            }
            println!("{:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]", "", if !dydx_items.is_empty() { "dy/dx" } else { "Margin" }, "std. err.", "z", "P>|z|");
            println!("{:-<13}+{:-<64}", "", "");
            for a in 0..m_len {
                let est = vals[a];
                let se = ses[a];
                let z = if se > 0.0 { est / se } else { f64::NAN };
                let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                println!(
                    "{:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                    names[a], fmt_g_cc(est), fmt_g_cc(se),
                    if z.is_finite() { format!("{z:.2}") } else { ".".to_string() },
                    if p.is_finite() { format!("{p:.3}") } else { ".".to_string() },
                    fmt_g_cc(est - zc * se), fmt_g_cc(est + zc * se)
                );
            }
            println!("{line}");
            if dydx_items.iter().any(|it| it.is_fac()) {
                println!("Note: dy/dx for factor levels is the discrete change from the base level.");
            }
        }
        if opts.post {
            self.post_xt_margins_to_eclass(&names, &vals, &ses, &v_out, n_obs, eff_level);
        }
        Ok(true)
    }
}
