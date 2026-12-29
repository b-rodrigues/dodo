#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for Stata 19 `[XT] xtmlogit` and postestimation:
//! - `xtmlogit` (RE with 5 `covariance()` structures & FE exact / `rsample()`)
//! - `estat sd` (random-effects SDs and correlations with log & Fisher-atanh CIs)
//! - `predict` (`pr`, `pcr`, `pu0`, `xb`, `xb0`, `scores`, `outcome()`)
//! - `margins` (`margins var`, `margins r.var` contrasts + Joint chi2, `predict()`)

use std::collections::{BTreeMap, HashMap};

use super::*;
use crate::output::println;
use crate::dataset::{Cell, Dataset};
use crate::regression::{
    chi2_sf, expand_rhs_design, invert_matrix, normal_cdf, normal_inv_cdf, DesignTerm,
    FittedRegression, ModelKind, VceMode,
};
use crate::xt::mlogit::{
    fit_xtmlogit_fe, fit_xtmlogit_re, try_build_nd_gh_grid, XtmlogitCov, XtmlogitFeInput,
    XtmlogitReInput,
};
use crate::xt::{gh_rule, value_label_text, IntMethod, PanelKey};
use dta::stata::dta::variable_type::VariableType;

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub(in crate::interpreter) struct XtmlogitMeta {
    pub model: String, // "re" or "fe"
    pub depvar: String,
    pub depvar_col: usize,
    pub ivar: String,
    pub tvar: Option<String>,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub noconstant: bool,
    pub outcomes: Vec<f64>,
    pub outcome_labels: Vec<String>,
    pub eq_names: Vec<String>,
    pub base_idx: usize,
    pub nonbase_idxs: Vec<usize>,
    pub cov: XtmlogitCov,
    pub intmethod: IntMethod,
    pub n_quad: usize,
    pub beta: Vec<Vec<f64>>,
    pub var_nat_names: Vec<String>,
    pub var_nat_vals: Vec<f64>,
    pub var_nat_is_var: Vec<bool>,
    pub full_param_names: Vec<String>,
    pub theta_full: Vec<f64>,
    pub vcov_full: Vec<Vec<f64>>,
    pub ses_full: Vec<f64>,
    pub sigma_u: Vec<Vec<f64>>,
    pub chol_l: Vec<Vec<f64>>,
    pub panel_eb_u: HashMap<PanelKey, Vec<f64>>,
    pub row_scores: HashMap<usize, Vec<f64>>,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub n_groups: usize,
    pub g_min: usize,
    pub g_avg: f64,
    pub g_max: usize,
    pub n_drop: usize,
    pub n_group_drop: usize,
    pub ll: f64,
    pub ll_c: f64,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: f64,
    pub df_c: usize,
    pub p_c: f64,
    pub chi2type: String,
    pub vce_name: String,
    pub vcetype: String,
    pub clustvar: Option<String>,
    pub n_clust: Option<usize>,
    pub n_perm_total: u64,
    pub n_perm_sampled: u64,
    pub rsample_pct: Option<f64>,
    pub converged: bool,
}

fn sanitize_eq_name(raw: &str) -> String {
    let mut s = String::with_capacity(raw.len());
    for ch in raw.trim().chars() {
        if ch.is_ascii_alphanumeric() || ch == '_' {
            s.push(ch);
        } else {
            s.push('_');
        }
    }
    if s.is_empty() {
        "eq".to_string()
    } else {
        s
    }
}

fn fmt_val(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    if v.abs() >= 1e7 || (v != 0.0 && v.abs() < 1e-4) {
        return coef_table::fmt_g(v, 9);
    }
    let abs_v = v.abs();
    let s = if abs_v >= 1000.0 {
        format!("{v:.3}")
    } else if abs_v >= 100.0 {
        format!("{v:.4}")
    } else if abs_v >= 10.0 {
        format!("{v:.5}")
    } else if abs_v >= 1.0 {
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

fn fmt_p(p: f64) -> String {
    if !p.is_finite() {
        ".".to_string()
    } else {
        format!("{p:.4}")
    }
}

fn build_r_table_ml(
    names: &[String],
    vals: &[f64],
    ses: &[f64],
    level: f64,
    eform: bool,
) -> StataMatrix {
    let k = names.len();
    let zcrit = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
    let mut data = vec![0.0_f64; 9 * k];
    for j in 0..k {
        let b = vals[j];
        let se = ses[j];
        let z = if se > 0.0 && se.is_finite() {
            b / se
        } else {
            f64::NAN
        };
        let p = if z.is_finite() {
            2.0 * (1.0 - normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        let (est, se_o, lo, hi) = if eform {
            let eb = b.exp();
            (eb, eb * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        } else {
            (b, se, b - zcrit * se, b + zcrit * se)
        };
        data[j] = est;
        data[k + j] = se_o;
        data[2 * k + j] = z;
        data[3 * k + j] = p;
        data[4 * k + j] = lo;
        data[5 * k + j] = hi;
        data[6 * k + j] = 0.0;
        data[7 * k + j] = 0.0;
        data[8 * k + j] = 0.0;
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

fn eval_term_override_ml(
    term: &DesignTerm,
    cells: &[Cell],
    var_col: usize,
    new_val: f64,
) -> Option<f64> {
    match term {
        DesignTerm::Continuous(c) => {
            if *c == var_col {
                Some(new_val)
            } else {
                cells.get(*c).and_then(Cell::as_number)
            }
        }
        DesignTerm::Indicator { col, level } => {
            let v = if *col == var_col {
                new_val
            } else {
                cells.get(*col).and_then(Cell::as_number)?
            };
            Some(if (v - *level).abs() < 1e-9 { 1.0 } else { 0.0 })
        }
        DesignTerm::Product(parts) => {
            let mut prod = 1.0;
            for pt in parts {
                prod *= eval_term_override_ml(pt, cells, var_col, new_val)?;
            }
            Some(prod)
        }
    }
}

fn eval_x_row_ml(
    terms: &[DesignTerm],
    cells: &[Cell],
    has_cons: bool,
    override_var: Option<(usize, f64)>,
) -> Option<Vec<f64>> {
    let mut x = Vec::with_capacity(terms.len() + usize::from(has_cons));
    for t in terms {
        let v = if let Some((col, val)) = override_var {
            eval_term_override_ml(t, cells, col, val)?
        } else {
            match t {
                DesignTerm::Continuous(c) => cells.get(*c).and_then(Cell::as_number)?,
                DesignTerm::Indicator { col, level } => {
                    let cv = cells.get(*col).and_then(Cell::as_number)?;
                    if (cv - *level).abs() < 1e-9 { 1.0 } else { 0.0 }
                }
                DesignTerm::Product(_) => {
                    eval_term_override_ml(t, cells, usize::MAX, 0.0)?
                }
            }
        };
        x.push(v);
    }
    if has_cons {
        x.push(1.0);
    }
    Some(x)
}

fn display_term_stub(ds: Option<&Dataset>, nm: &str) -> String {
    if nm == "_cons" {
        return "_cons".to_string();
    }
    if let Some((lvl, vname)) = nm.split_once('.') {
        if !lvl.eq_ignore_ascii_case("c") && !vname.contains('#') {
            let code = lvl.trim_end_matches(['b', 'n', 'o']);
            if let Some(lbl) = coef_table::lookup_value_label(ds, vname, code) {
                return lbl;
            }
        }
    }
    nm.to_string()
}

fn resolve_outcome_idx(meta: &XtmlogitMeta, spec: &str) -> Result<usize, String> {
    let s = strip_quotes(spec.trim()).trim();
    if let Some(rest) = s.strip_prefix('#') {
        let pos: usize = rest
            .trim()
            .parse()
            .map_err(|_| rc_err(198, format!("invalid outcome({spec})")))?;
        if pos >= 1 && pos <= meta.outcomes.len() {
            return Ok(pos - 1);
        }
        return Err(rc_err(198, format!("outcome({spec}) not found")));
    }
    if let Ok(val) = s.parse::<f64>() {
        if let Some(idx) = meta
            .outcomes
            .iter()
            .position(|&o| (o - val).abs() < 1e-9)
        {
            return Ok(idx);
        }
    }
    let sl = s.to_ascii_lowercase();
    for (i, lbl) in meta.outcome_labels.iter().enumerate() {
        if lbl.to_ascii_lowercase() == sl || meta.eq_names[i].to_ascii_lowercase() == sl {
            return Ok(i);
        }
    }
    Err(rc_err(198, format!("outcome({spec}) not found")))
}

fn parse_rsample(raw: &str) -> Result<(f64, Option<u64>), String> {
    let (main, sub) = split_comma(raw);
    let pct: f64 = main
        .trim()
        .parse()
        .map_err(|_| rc_err(198, format!("invalid rsample({raw})")))?;
    if !pct.is_finite() || pct <= 0.0 || pct > 100.0 {
        return Err(rc_err(198, "rsample() percentage must be in (0, 100]"));
    }
    let mut rseed: Option<u64> = None;
    for opt in split_option_tokens(sub) {
        if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
            let s: i64 = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid rseed({inner})")))?;
            rseed = Some(s as u64);
        }
    }
    Ok((pct, rseed))
}

impl Interpreter {
    fn print_xtmlogit_table(&self, meta: &XtmlogitMeta, rrr: bool) {
        let z_crit = normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
        let lvl_s = coef_table::fmt_level(self.level);
        let is_re = meta.model == "re";
        let title = if is_re {
            "Random-effects multinomial logistic regression"
        } else {
            "Fixed-effects multinomial logistic regression"
        };
        let n_obs_s = coef_table::fmt_int_commas(meta.n_obs);
        let n_grp_s = coef_table::fmt_int_commas(meta.n_groups);
        println!("{title:<50}Number of obs     = {:>10}", n_obs_s);
        let grp_l = format!("Group variable: {}", meta.ivar);
        println!("{grp_l:<50}Number of groups  = {:>10}", n_grp_s);
        if is_re {
            println!("{:<50}Obs per group:", "Random effects u_i ~ Gaussian");
        } else {
            println!("{:<50}Obs per group:", "");
        }
        println!("{:<50}              min = {:>10}", "", meta.g_min);
        println!("{:<50}              avg = {:>10.1}", "", meta.g_avg);
        println!("{:<50}              max = {:>10}", "", meta.g_max);
        if is_re {
            let im_l = format!("Integration method: {}", meta.intmethod.as_str());
            println!("{im_l:<50}Integration pts.  = {:>10}", meta.n_quad);
        }
        let chi_lbl = format!("{} chi2({})", meta.chi2type, meta.df_m);
        println!("{:<50}{chi_lbl:<18}= {:>10.2}", "", meta.chi2);
        let ll_lbl = if meta.vcetype == "Robust" {
            format!("Log pseudolikelihood = {:.5}", meta.ll)
        } else {
            format!("Log likelihood = {:.4}", meta.ll)
        };
        println!("{ll_lbl:<50}Prob > chi2       = {:>10.4}", meta.p_val);
        println!();
        if let Some(ref clv) = meta.clustvar {
            if let Some(nc) = meta.n_clust {
                println!(
                    "{:>68}",
                    format!("(Std. err. adjusted for {nc} clusters in {clv})")
                );
            }
        }
        let line = "-".repeat(78);
        println!("{line}");
        let est_hdr = if rrr { "RRR" } else { "Coefficient" };
        if !meta.vcetype.is_empty() {
            println!("{:>12} | {:>11} {:>10}", "", "", meta.vcetype);
        }
        println!(
            "{:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
            meta.depvar, est_hdr, "Std. err.", "z", "P>|z|"
        );
        println!("{:-<13}+{:-<64}", "", "");

        let p_x = meta.term_names.len();
        let ds = self.dataset.as_ref();
        for (eq_pos, &oi) in meta.nonbase_idxs.iter().enumerate() {
            let eq_nm = &meta.eq_names[oi];
            let shown_eq = eq_nm.as_str();
            println!("{shown_eq:<12} |");
            let off = eq_pos * p_x;
            let mut last_factor_hdr: Option<String> = None;
            for (j, tn) in meta.term_names.iter().enumerate() {
                if let Some((lvl, vname)) = tn.split_once('.') {
                    if !lvl.eq_ignore_ascii_case("c") && !vname.contains('#') {
                        if last_factor_hdr.as_deref() != Some(vname) {
                            println!("{vname:>12} |");
                            last_factor_hdr = Some(vname.to_string());
                        }
                    } else {
                        last_factor_hdr = None;
                    }
                } else {
                    last_factor_hdr = None;
                }
                let stub = display_term_stub(ds, tn);
                let b = meta.theta_full[off + j];
                let se = meta.ses_full[off + j];
                let z = if se > 0.0 && se.is_finite() {
                    b / se
                } else {
                    f64::NAN
                };
                let p = if z.is_finite() {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                } else {
                    f64::NAN
                };
                let (e_out, se_out, lo_out, hi_out) = if rrr {
                    let eb = b.exp();
                    (eb, eb * se, (b - z_crit * se).exp(), (b + z_crit * se).exp())
                } else {
                    (b, se, b - z_crit * se, b + z_crit * se)
                };
                println!(
                    "{stub:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                    fmt_val(e_out),
                    fmt_val(se_out),
                    if z.is_finite() { format!("{z:.2}") } else { ".".to_string() },
                    fmt_p(p),
                    fmt_val(lo_out),
                    fmt_val(hi_out)
                );
            }
            if eq_pos + 1 < meta.nonbase_idxs.len() {
                println!("{:-<13}+{:-<64}", "", "");
            }
        }
        println!("{:-<13}+{:-<64}", "", "");
        let base_lbl = &meta.outcome_labels[meta.base_idx];
        println!("{base_lbl:<12}   (base outcome)");

        if is_re && !meta.var_nat_names.is_empty() {
            println!("{:-<13}+{:-<64}", "", "");
            let v_off = meta.nonbase_idxs.len() * p_x;
            for (s, vname) in meta.var_nat_names.iter().enumerate() {
                let v = meta.theta_full[v_off + s];
                let se = meta.ses_full[v_off + s];
                if meta.var_nat_is_var[s] {
                    // Log-scale CI for variance components
                    let (lo, hi) = if v > 0.0 && se.is_finite() {
                        let lv = v.ln();
                        let se_lv = se / v;
                        ((lv - z_crit * se_lv).exp(), (lv + z_crit * se_lv).exp())
                    } else {
                        (f64::NAN, f64::NAN)
                    };
                    println!(
                        "{vname:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                        fmt_val(v),
                        fmt_val(se),
                        "",
                        "",
                        fmt_val(lo),
                        fmt_val(hi)
                    );
                } else {
                    let z = if se > 0.0 && se.is_finite() {
                        v / se
                    } else {
                        f64::NAN
                    };
                    let p = if z.is_finite() {
                        2.0 * (1.0 - normal_cdf(z.abs()))
                    } else {
                        f64::NAN
                    };
                    let lo = v - z_crit * se;
                    let hi = v + z_crit * se;
                    println!(
                        "{vname:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                        fmt_val(v),
                        fmt_val(se),
                        if z.is_finite() { format!("{z:.2}") } else { ".".to_string() },
                        fmt_p(p),
                        fmt_val(lo),
                        fmt_val(hi)
                    );
                }
            }
        }
        println!("{line}");
        if is_re {
            println!(
                "LR test vs. multinomial logit: chi2({}) = {:.2}   Prob > chi2 = {:.4}",
                meta.df_c, meta.chi2_c, meta.p_c
            );
        }
    }

    pub(in crate::interpreter) fn exec_xtmlogit(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("xtmlogit", options);
        let is_fe = opts.flag(&["fe"]);
        let _is_re = opts.flag(&["re"]);
        let rrr = opts.flag(&["rrr", "eform"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        opts.accept_flag(&["nolog", "log", "coef", "noheader", "notable"]);
        let cov_raw = opts.value(&["covariance", "cov"]);
        let base_raw = opts.value(&["baseoutcome", "base", "b"]);
        let intm_raw = opts.value(&["intmethod", "intm"]);
        let intpts_raw = opts.value(&["intpoints", "intp"]);
        let rsample_raw = opts.value(&["rsample", "rsamp"]);
        let ivar_opt = opts.value(&["i", "group"]).map(|s| s.trim().to_string());
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;

        let (main_no_w, _w) = split_weight_clause(main_raw)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_s);

        // Replay mode when varlist is empty
        if tokens.is_empty() {
            let meta = self
                .last_xtmlogit
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !quiet {
                self.print_xtmlogit_table(&meta, rrr);
            }
            return Ok(());
        }

        if tokens.len() < 2 {
            return Err(rc_err(198, "xtmlogit requires depvar and at least one indepvar"));
        }
        let depvar_in = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let ivar = self.resolve_xt_panel_var(ivar_opt.as_deref())?;
        let tvar = self.resolve_xt_time_var(None);
        let cov = match cov_raw {
            Some(ref s) => XtmlogitCov::parse(s)?,
            None => XtmlogitCov::Independent,
        };
        let intmethod = match intm_raw {
            Some(ref s) => IntMethod::parse(s)?,
            None => IntMethod::Mvaghermite,
        };
        let n_quad = match intpts_raw {
            Some(ref s) => s
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid intpoints({s})")))?
                .max(2),
            None => 7,
        };
        let (rsample_pct, rseed) = match rsample_raw {
            Some(ref s) => {
                let (p, sd) = parse_rsample(s)?;
                (Some(p), sd)
            }
            None => (None, None),
        };

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let dep_col = ds.column_index(&depvar_in)?;
            let depvar = ds.variables[dep_col].name.clone();
            let pcol = ds.column_index(&ivar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let raw_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let (bare_names, terms) = expand_rhs_design(ds, rhs_tokens, &raw_rows)?;
            let has_cons = !is_fe && !noconstant;
            let mut term_names = bare_names;
            if has_cons {
                term_names.push("_cons".to_string());
            }

            // Build complete-case rows grouped by panel
            let mut panel_map: BTreeMap<PanelKey, Vec<usize>> = BTreeMap::new();
            let mut y_vals_all: Vec<(usize, f64)> = Vec::new();
            for &r in &raw_rows {
                let cells = &ds.rows[r];
                let Some(yv) = cells.get(dep_col).and_then(Cell::as_number) else {
                    continue;
                };
                let Some(pk) = cells.get(pcol).and_then(PanelKey::from_cell) else {
                    continue;
                };
                if eval_x_row_ml(&terms, cells, has_cons, None).is_none() {
                    continue;
                }
                panel_map.entry(pk).or_default().push(r);
                y_vals_all.push((r, yv));
            }
            if panel_map.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            // Determine distinct sorted outcome values and labels
            let mut outcomes: Vec<f64> = y_vals_all.iter().map(|&(_, y)| y).collect();
            outcomes.sort_by(|a, b| a.total_cmp(b));
            outcomes.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
            let k_out = outcomes.len();
            if k_out < 2 {
                return Err(rc_err(450, "depvar must have at least two distinct outcomes"));
            }
            let outcome_labels: Vec<String> = outcomes
                .iter()
                .map(|&v| {
                    value_label_text(ds, dep_col, v).unwrap_or_else(|| {
                        if (v - v.round()).abs() < 1e-9 {
                            format!("{}", v.round() as i64)
                        } else {
                            format!("{v}")
                        }
                    })
                })
                .collect();
            let eq_names: Vec<String> = outcome_labels.iter().map(|l| sanitize_eq_name(l)).collect();

            // Select base outcome (most frequent by default, or user `baseoutcome()`)
            let mut counts = vec![0usize; k_out];
            for &(_, yv) in &y_vals_all {
                if let Some(idx) = outcomes.iter().position(|&o| (o - yv).abs() < 1e-9) {
                    counts[idx] += 1;
                }
            }
            let base_idx = if let Some(ref br) = base_raw {
                let btrim = strip_quotes(br.trim()).trim();
                if let Ok(bv) = btrim.parse::<f64>() {
                    outcomes
                        .iter()
                        .position(|&o| (o - bv).abs() < 1e-9)
                        .ok_or_else(|| rc_err(198, format!("baseoutcome({br}) not found")))?
                } else {
                    outcome_labels
                        .iter()
                        .position(|l| l.eq_ignore_ascii_case(btrim))
                        .ok_or_else(|| rc_err(198, format!("baseoutcome({br}) not found")))?
                }
            } else {
                let mut best = 0usize;
                for i in 1..k_out {
                    if counts[i] > counts[best] {
                        best = i;
                    }
                }
                best
            };
            let nonbase_idxs: Vec<usize> = (0..k_out).filter(|&i| i != base_idx).collect();

            if is_fe {
                // Drop panels with no within-panel outcome variation
                let mut kept_panels: Vec<(PanelKey, Vec<usize>)> = Vec::new();
                let mut n_drop = 0usize;
                let mut n_group_drop = 0usize;
                for (pk, grp) in panel_map {
                    let first_y = ds.rows[grp[0]][dep_col].as_number().unwrap();
                    let varies = grp
                        .iter()
                        .any(|&r| (ds.rows[r][dep_col].as_number().unwrap() - first_y).abs() > 1e-9);
                    if varies {
                        kept_panels.push((pk, grp));
                    } else {
                        n_group_drop += 1;
                        n_drop += grp.len();
                    }
                }
                if !quiet && n_group_drop > 0 {
                    println!(
                        "note: {} groups ({} obs) omitted because of no within-group variance.",
                        coef_table::fmt_int_commas(n_group_drop),
                        coef_table::fmt_int_commas(n_drop)
                    );
                }
                if !quiet && rsample_pct.is_some() {
                    println!("note: option vce() set to vce(robust)");
                }
                if kept_panels.is_empty() {
                    return Err(rc_err(2000, "no observations remain after dropping constant panels"));
                }

                let mut sample_mask = vec![false; ds.row_count()];
                let mut panels_local: Vec<Vec<usize>> = Vec::with_capacity(kept_panels.len());
                let mut orig_rows: Vec<usize> = Vec::new();
                let mut y_idx: Vec<usize> = Vec::new();
                let mut x_mat: Vec<Vec<f64>> = Vec::new();
                for (_pk, grp) in &kept_panels {
                    let mut p_loc = Vec::with_capacity(grp.len());
                    for &r in grp {
                        sample_mask[r] = true;
                        let loc = orig_rows.len();
                        orig_rows.push(r);
                        let yv = ds.rows[r][dep_col].as_number().unwrap();
                        let yi = outcomes.iter().position(|&o| (o - yv).abs() < 1e-9).unwrap();
                        y_idx.push(yi);
                        x_mat.push(eval_x_row_ml(&terms, &ds.rows[r], false, None).unwrap());
                        p_loc.push(loc);
                    }
                    panels_local.push(p_loc);
                }
                let n_obs = orig_rows.len();
                let n_groups = kept_panels.len();
                let g_min = kept_panels.iter().map(|(_, g)| g.len()).min().unwrap_or(0);
                let g_max = kept_panels.iter().map(|(_, g)| g.len()).max().unwrap_or(0);
                let g_avg = n_obs as f64 / n_groups as f64;
                let force_robust = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
                let res = fit_xtmlogit_fe(&XtmlogitFeInput {
                    panels: &panels_local,
                    y_idx: &y_idx,
                    x_mat: &x_mat,
                    k_out,
                    base_idx,
                    p_x: term_names.len(),
                    rsample_pct,
                    rseed,
                    force_robust,
                })?;
                if !quiet {
                    println!(
                        "Setting up {} permutations:",
                        coef_table::fmt_int_commas(res.n_perm_sampled as usize)
                    );
                }
                let mut full_param_names = Vec::new();
                for &oi in &nonbase_idxs {
                    for tn in &term_names {
                        full_param_names.push(format!("{}:{tn}", eq_names[oi]));
                    }
                }
                let mut row_scores = HashMap::with_capacity(n_obs);
                for (loc, &orig_r) in orig_rows.iter().enumerate() {
                    row_scores.insert(orig_r, res.obs_scores[loc].clone());
                }
                let (vce_name, vcetype, clustvar, n_clust, chi2type) = if res.is_robust {
                    (
                        "robust".to_string(),
                        "Robust".to_string(),
                        Some(ivar.clone()),
                        Some(n_groups),
                        "Wald".to_string(),
                    )
                } else {
                    ("oim".to_string(), String::new(), None, None, "LR".to_string())
                };
                XtmlogitMeta {
                    model: "fe".to_string(),
                    depvar,
                    depvar_col: dep_col,
                    ivar,
                    tvar,
                    term_names,
                    terms,
                    noconstant: true,
                    outcomes,
                    outcome_labels,
                    eq_names,
                    base_idx,
                    nonbase_idxs,
                    cov,
                    intmethod,
                    n_quad,
                    beta: res.beta,
                    var_nat_names: Vec::new(),
                    var_nat_vals: Vec::new(),
                    var_nat_is_var: Vec::new(),
                    full_param_names,
                    theta_full: res.theta,
                    vcov_full: res.vcov,
                    ses_full: res.ses,
                    sigma_u: Vec::new(),
                    chol_l: Vec::new(),
                    panel_eb_u: HashMap::new(),
                    row_scores,
                    sample_mask,
                    n_obs,
                    n_groups,
                    g_min,
                    g_avg,
                    g_max,
                    n_drop,
                    n_group_drop,
                    ll: res.ll,
                    ll_c: res.ll_0,
                    chi2: res.chi2,
                    df_m: res.df_m,
                    p_val: res.p_val,
                    chi2_c: 0.0,
                    df_c: 0,
                    p_c: f64::NAN,
                    chi2type,
                    vce_name,
                    vcetype,
                    clustvar,
                    n_clust,
                    n_perm_total: res.n_perm_total,
                    n_perm_sampled: res.n_perm_sampled,
                    rsample_pct,
                    converged: res.converged,
                }
            } else {
                // RE branch
                let all_panels: Vec<(PanelKey, Vec<usize>)> = panel_map.into_iter().collect();
                let mut sample_mask = vec![false; ds.row_count()];
                let mut panels_local: Vec<Vec<usize>> = Vec::with_capacity(all_panels.len());
                let mut orig_rows: Vec<usize> = Vec::new();
                let mut y_idx: Vec<usize> = Vec::new();
                let mut x_mat: Vec<Vec<f64>> = Vec::new();
                let mut cl_map: HashMap<PanelKey, usize> = HashMap::new();
                let mut cl_ids: Vec<usize> = Vec::new();
                let use_rob = matches!(vce, VceMode::Robust | VceMode::Cluster(_));
                let cl_col = match &vce {
                    VceMode::Cluster(cv) => Some(ds.column_index(cv)?),
                    _ => None,
                };
                for (pk, grp) in &all_panels {
                    let mut p_loc = Vec::with_capacity(grp.len());
                    for &r in grp {
                        sample_mask[r] = true;
                        let loc = orig_rows.len();
                        orig_rows.push(r);
                        let yv = ds.rows[r][dep_col].as_number().unwrap();
                        let yi = outcomes.iter().position(|&o| (o - yv).abs() < 1e-9).unwrap();
                        y_idx.push(yi);
                        x_mat.push(eval_x_row_ml(&terms, &ds.rows[r], has_cons, None).unwrap());
                        p_loc.push(loc);
                    }
                    if use_rob {
                        let ckey = match cl_col {
                            Some(cc) => PanelKey::from_cell(&ds.rows[grp[0]][cc])
                                .unwrap_or_else(|| pk.clone()),
                            None => pk.clone(),
                        };
                        let next_id = cl_map.len();
                        let cid = *cl_map.entry(ckey).or_insert(next_id);
                        cl_ids.push(cid);
                    }
                    panels_local.push(p_loc);
                }
                let n_obs = orig_rows.len();
                let n_groups = all_panels.len();
                let g_min = all_panels.iter().map(|(_, g)| g.len()).min().unwrap_or(0);
                let g_max = all_panels.iter().map(|(_, g)| g.len()).max().unwrap_or(0);
                let g_avg = n_obs as f64 / n_groups as f64;
                let n_clust = cl_map.len();
                let res = fit_xtmlogit_re(&XtmlogitReInput {
                    panels: &panels_local,
                    y_idx: &y_idx,
                    x_mat: &x_mat,
                    k_out,
                    base_idx,
                    n_obs,
                    p_x: term_names.len(),
                    has_cons,
                    cov,
                    intmethod,
                    n_quad,
                    robust_clusters: if use_rob { Some(&cl_ids) } else { None },
                    n_clust,
                })?;

                let mut full_param_names = Vec::new();
                for &oi in &nonbase_idxs {
                    for tn in &term_names {
                        full_param_names.push(format!("{}:{tn}", eq_names[oi]));
                    }
                }
                for vn in &res.var_nat_names {
                    full_param_names.push(format!("/:{vn}"));
                }
                let mut panel_eb_u = HashMap::with_capacity(n_groups);
                for (pi, (pk, _)) in all_panels.iter().enumerate() {
                    panel_eb_u.insert(pk.clone(), res.eb_u[pi].clone());
                }
                let mut row_scores = HashMap::with_capacity(n_obs);
                for (loc, &orig_r) in orig_rows.iter().enumerate() {
                    row_scores.insert(orig_r, res.obs_scores[loc].clone());
                }
                let (vce_name, vcetype, clustvar, n_cl_opt) = match &vce {
                    VceMode::Robust => ("robust".to_string(), "Robust".to_string(), Some(ivar.clone()), Some(n_clust)),
                    VceMode::Cluster(cv) => ("cluster".to_string(), "Robust".to_string(), Some(cv.clone()), Some(n_clust)),
                    _ => ("oim".to_string(), String::new(), None, None),
                };
                XtmlogitMeta {
                    model: "re".to_string(),
                    depvar,
                    depvar_col: dep_col,
                    ivar,
                    tvar,
                    term_names,
                    terms,
                    noconstant,
                    outcomes,
                    outcome_labels,
                    eq_names,
                    base_idx,
                    nonbase_idxs,
                    cov,
                    intmethod,
                    n_quad,
                    beta: res.beta,
                    var_nat_names: res.var_nat_names,
                    var_nat_vals: res.var_nat_vals,
                    var_nat_is_var: res.var_nat_is_var,
                    full_param_names,
                    theta_full: res.theta_full,
                    vcov_full: res.vcov_full,
                    ses_full: res.ses_full,
                    sigma_u: res.sigma_u,
                    chol_l: res.chol_l,
                    panel_eb_u,
                    row_scores,
                    sample_mask,
                    n_obs,
                    n_groups,
                    g_min,
                    g_avg,
                    g_max,
                    n_drop: 0,
                    n_group_drop: 0,
                    ll: res.ll,
                    ll_c: res.ll_c,
                    chi2: res.chi2,
                    df_m: res.df_m,
                    p_val: res.p_val,
                    chi2_c: res.chi2_c,
                    df_c: res.df_c,
                    p_c: res.p_c,
                    chi2type: "Wald".to_string(),
                    vce_name,
                    vcetype,
                    clustvar,
                    n_clust: n_cl_opt,
                    n_perm_total: 0,
                    n_perm_sampled: 0,
                    rsample_pct: None,
                    converged: res.converged,
                }
            }
        };

        // Populate e() scalars, macros, matrices, and FittedRegression for postestimation
        let k_tot = meta.full_param_names.len();
        let mut e_map: HashMap<String, Cell> = HashMap::new();
        if meta.model == "re" {
            e_map.insert("cmd".to_string(), Cell::String("gsem".to_string()));
            e_map.insert("cmd2".to_string(), Cell::String("xtmlogit".to_string()));
            e_map.insert("covariance".to_string(), Cell::String(meta.cov.as_str().to_string()));
            e_map.insert("distrib".to_string(), Cell::String("Gaussian".to_string()));
            e_map.insert("intmethod".to_string(), Cell::String(meta.intmethod.as_str().to_string()));
            e_map.insert("n_quad".to_string(), Cell::Number(meta.n_quad as f64));
            e_map.insert("k_eq_base".to_string(), Cell::Number((meta.base_idx + 1) as f64));
            e_map.insert("ll_c".to_string(), Cell::Number(meta.ll_c));
            e_map.insert("chi2_c".to_string(), Cell::Number(meta.chi2_c));
            e_map.insert("df_c".to_string(), Cell::Number(meta.df_c as f64));
            e_map.insert("p_c".to_string(), Cell::Number(meta.p_c));
            e_map.insert("k_aux".to_string(), Cell::Number(meta.var_nat_names.len() as f64));
        } else {
            e_map.insert("cmd".to_string(), Cell::String("xtmlogit".to_string()));
            e_map.insert("N_drop".to_string(), Cell::Number(meta.n_drop as f64));
            e_map.insert("N_group_drop".to_string(), Cell::Number(meta.n_group_drop as f64));
            e_map.insert("nperm".to_string(), Cell::Number(meta.n_perm_total as f64));
            e_map.insert(
                "rsample".to_string(),
                Cell::Number(if meta.rsample_pct.is_some() { 1.0 } else { 0.0 }),
            );
            if let Some(pct) = meta.rsample_pct {
                e_map.insert("rssize".to_string(), Cell::Number(pct));
                e_map.insert("nperm_sampled".to_string(), Cell::Number(meta.n_perm_sampled as f64));
            }
        }
        e_map.insert("model".to_string(), Cell::String(meta.model.clone()));
        e_map.insert("depvar".to_string(), Cell::String(meta.depvar.clone()));
        e_map.insert("ivar".to_string(), Cell::String(meta.ivar.clone()));
        e_map.insert("baselab".to_string(), Cell::String(meta.outcome_labels[meta.base_idx].clone()));
        e_map.insert("chi2type".to_string(), Cell::String(meta.chi2type.clone()));
        e_map.insert("vce".to_string(), Cell::String(meta.vce_name.clone()));
        if !meta.vcetype.is_empty() {
            e_map.insert("vcetype".to_string(), Cell::String(meta.vcetype.clone()));
        }
        if let Some(ref clv) = meta.clustvar {
            e_map.insert("clustvar".to_string(), Cell::String(clv.clone()));
        }
        if let Some(nc) = meta.n_clust {
            e_map.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        e_map.insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        e_map.insert("N_g".to_string(), Cell::Number(meta.n_groups as f64));
        e_map.insert("g_min".to_string(), Cell::Number(meta.g_min as f64));
        e_map.insert("g_avg".to_string(), Cell::Number(meta.g_avg));
        e_map.insert("g_max".to_string(), Cell::Number(meta.g_max as f64));
        e_map.insert("k_out".to_string(), Cell::Number(meta.outcomes.len() as f64));
        e_map.insert("baseout".to_string(), Cell::Number(meta.outcomes[meta.base_idx]));
        e_map.insert("ibaseout".to_string(), Cell::Number((meta.base_idx + 1) as f64));
        e_map.insert("k".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("rank".to_string(), Cell::Number(k_tot as f64));
        e_map.insert("df_m".to_string(), Cell::Number(meta.df_m as f64));
        e_map.insert("ll".to_string(), Cell::Number(meta.ll));
        e_map.insert("chi2".to_string(), Cell::Number(meta.chi2));
        e_map.insert("p".to_string(), Cell::Number(meta.p_val));
        e_map.insert("converged".to_string(), Cell::Number(if meta.converged { 1.0 } else { 0.0 }));
        e_map.insert("cmdline".to_string(), Cell::String(format!("xtmlogit {rest}")));

        let mut b_mat = StataMatrix::new(1, k_tot, meta.theta_full.clone());
        b_mat.row_names = vec!["y1".to_string()];
        let mut col_eqs = Vec::with_capacity(k_tot);
        let mut col_names = Vec::with_capacity(k_tot);
        for pn in &meta.full_param_names {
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
        for row in &meta.vcov_full {
            v_flat.extend_from_slice(row);
        }
        let mut v_mat = StataMatrix::new(k_tot, k_tot, v_flat);
        v_mat.row_eqs = col_eqs.clone();
        v_mat.row_names = col_names.clone();
        v_mat.col_eqs = col_eqs;
        v_mat.col_names = col_names;

        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, pn) in meta.full_param_names.iter().enumerate() {
            b_map.insert(pn.clone(), meta.theta_full[j]);
            se_map.insert(pn.clone(), meta.ses_full[j]);
        }

        let r_tbl = build_r_table_ml(
            &meta.full_param_names,
            &meta.theta_full,
            &meta.ses_full,
            self.level,
            rrr,
        );

        let fitted = FittedRegression {
            kind: ModelKind::Mlogit,
            depvar_col: meta.depvar_col,
            depvar_name: meta.depvar.clone(),
            term_names: meta.full_param_names.clone(),
            terms: meta.terms.clone(),
            coefs: meta.theta_full.clone(),
            ses: meta.ses_full.clone(),
            vcov: meta.vcov_full.clone(),
            noconstant: meta.noconstant,
            sample_mask: meta.sample_mask.clone(),
            n_obs: meta.n_obs,
            df_m: meta.df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(meta.ll),
            ll_0: Some(meta.ll_c),
            chi2: Some(meta.chi2),
            r2_p: None,
            rank: k_tot,
            vce: vce.clone(),
            n_clust: meta.n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: meta.outcomes.clone(),
            base_outcome: Some(meta.outcomes[meta.base_idx]),
            extra_e: e_map.clone(),
        };

        self.e_results = e_map;
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(meta.sample_mask.clone());
        self.clear_xt_est_state();
        self.last_regression = Some(fitted);
        self.r_matrices.insert("table".to_string(), r_tbl);
        self.last_xtmlogit = Some(meta.clone());

        if !quiet {
            self.print_xtmlogit_table(&meta, rrr);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `estat sd` for `xtmlogit, re`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtmlogit_estat_sd(
        &mut self,
        quiet: bool,
    ) -> Result<bool, String> {
        let is_xtml = matches!(
            self.e_results.get("cmd2"),
            Some(Cell::String(s)) if s == "xtmlogit"
        );
        if !is_xtml {
            return Ok(false);
        }
        let Some(meta) = self.last_xtmlogit.clone() else {
            return Ok(false);
        };
        if meta.model != "re" {
            return Err(rc_err(321, "estat sd is only available after xtmlogit, re"));
        }
        let r = meta.nonbase_idxs.len();
        let p_x = meta.term_names.len();
        let v_off = r * p_x;
        let z_crit = normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
        let lvl_s = coef_table::fmt_level(self.level);

        let mut names = Vec::new();
        let mut vals = Vec::new();
        let mut ses = Vec::new();
        #[allow(clippy::type_complexity)]
        let mut rows_print: Vec<(String, f64, f64, Option<f64>, Option<f64>, f64, f64)> = Vec::new();

        // Variances -> SDs
        let mut var_idxs: Vec<usize> = Vec::new();
        for (s, vn) in meta.var_nat_names.iter().enumerate() {
            if meta.var_nat_is_var[s] {
                let idx = v_off + s;
                var_idxs.push(idx);
                let v = meta.theta_full[idx];
                let sev = meta.ses_full[idx];
                let sd = v.max(0.0).sqrt();
                let se_sd = if sd > 0.0 { sev / (2.0 * sd) } else { f64::NAN };
                let (lo, hi) = if v > 0.0 && sev.is_finite() {
                    let lv = v.ln();
                    let se_lv = sev / v;
                    (
                        ((lv - z_crit * se_lv).exp()).sqrt(),
                        ((lv + z_crit * se_lv).exp()).sqrt(),
                    )
                } else {
                    (f64::NAN, f64::NAN)
                };
                let lbl = vn.replace("var(", "sd(");
                names.push(lbl.clone());
                vals.push(sd);
                ses.push(se_sd);
                rows_print.push((lbl, sd, se_sd, None, None, lo, hi));
            }
        }
        // Covariances -> Correlations with delta-method SE & Fisher-atanh CI
        for (s, vn) in meta.var_nat_names.iter().enumerate() {
            if !meta.var_nat_is_var[s] {
                let ic = v_off + s;
                // Parse pair indices from "cov(u1,u2)"
                let (i1, i2) = vn
                    .strip_prefix("cov(")
                    .and_then(|t| t.strip_suffix(')'))
                    .and_then(|t| t.split_once(','))
                    .and_then(|(a, b)| {
                        let u1 = a.trim().strip_prefix('u')?.parse::<usize>().ok()?.checked_sub(1)?;
                        let u2 = b.trim().strip_prefix('u')?.parse::<usize>().ok()?.checked_sub(1)?;
                        Some((u1, u2))
                    })
                    .unwrap_or((0, 1));
                let iv1 = var_idxs.get(i1).or_else(|| var_idxs.first()).copied().unwrap_or(v_off);
                let iv2 = var_idxs.get(i2).or_else(|| var_idxs.first()).copied().unwrap_or(v_off);
                let v1 = meta.theta_full[iv1];
                let v2 = meta.theta_full[iv2];
                let cv = meta.theta_full[ic];
                let denom = (v1 * v2).max(1e-30).sqrt();
                let corr = (cv / denom).clamp(-0.999999, 0.999999);
                let g = [-corr / (2.0 * v1), -corr / (2.0 * v2), 1.0 / denom];
                let idxs = [iv1, iv2, ic];
                let mut v_corr = 0.0;
                for a in 0..3 {
                    for b in 0..3 {
                        v_corr += g[a] * meta.vcov_full[idxs[a]][idxs[b]] * g[b];
                    }
                }
                let se_c = v_corr.max(0.0).sqrt();
                let z = if se_c > 0.0 { corr / se_c } else { f64::NAN };
                let p = if z.is_finite() {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                } else {
                    f64::NAN
                };
                let (lo, hi) = if corr.abs() < 0.999999 && se_c.is_finite() {
                    let at = corr.atanh();
                    let se_at = se_c / (1.0 - corr * corr);
                    ((at - z_crit * se_at).tanh(), (at + z_crit * se_at).tanh())
                } else {
                    (f64::NAN, f64::NAN)
                };
                let lbl = vn.replace("cov(", "corr(");
                names.push(lbl.clone());
                vals.push(corr);
                ses.push(se_c);
                rows_print.push((lbl, corr, se_c, Some(z), Some(p), lo, hi));
            }
        }

        let k = names.len();
        let mut b_m = StataMatrix::new(1, k, vals.clone());
        b_m.col_names = names.clone();
        self.r_results.clear();
        self.r_matrices.insert("b".to_string(), b_m);
        if !quiet {
            let line = "-".repeat(78);
            println!("{line}");
            println!(
                "{:>12} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
                "", "Estimate", "Std. err.", "z", "P>|z|"
            );
            println!("{:-<13}+{:-<64}", "", "");
            for (lbl, est, se, z_opt, p_opt, lo, hi) in rows_print {
                let zs = z_opt.map(|z| format!("{z:.2}")).unwrap_or_default();
                let ps = p_opt.map(fmt_p).unwrap_or_default();
                println!(
                    "{lbl:>12} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                    fmt_val(est),
                    fmt_val(se),
                    zs,
                    ps,
                    fmt_val(lo),
                    fmt_val(hi)
                );
            }
            println!("{line}");
        }
        Ok(true)
    }

    // -----------------------------------------------------------------------
    // `predict` for `xtmlogit`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtmlogit_predict(
        &mut self,
        rest: &str,
    ) -> Result<bool, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let cmd2 = self
            .e_results
            .get("cmd2")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        if cmd != "xtmlogit" && cmd2 != "xtmlogit" {
            return Ok(false);
        }
        let Some(meta) = self.last_xtmlogit.clone() else {
            return Ok(false);
        };
        let is_re = meta.model == "re";

        let (main_raw, options) = split_comma(rest.trim());
        let (vars_raw, qualifiers) = split_qualifiers(main_raw)?;
        let mut stat = if is_re { "pr".to_string() } else { "pu0".to_string() };
        let mut outcome_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["outcome", "out"]) {
                outcome_opt = Some(inner);
            } else if matches!(
                low.as_str(),
                "pr" | "p" | "pcr" | "pu0" | "xb" | "xb0" | "scores" | "score"
            ) {
                stat = match low.as_str() {
                    "p" => "pr".to_string(),
                    "score" => "scores".to_string(),
                    o => o.to_string(),
                };
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed in predict after xtmlogit")));
            }
        }
        if !is_re && matches!(stat.as_str(), "pr" | "pcr" | "xb0") {
            return Err(rc_err(
                198,
                format!("option {stat} not allowed after xtmlogit, fe"),
            ));
        }

        let mut name_toks = split_names(vars_raw.trim());
        let mut vtype = VariableType::Double;
        if name_toks.len() >= 2 {
            let t0 = name_toks[0].to_ascii_lowercase();
            if let Some(vt) = match t0.as_str() {
                "byte" => Some(VariableType::Byte),
                "int" => Some(VariableType::Int),
                "long" => Some(VariableType::Long),
                "float" => Some(VariableType::Float),
                "double" => Some(VariableType::Double),
                _ => None,
            } {
                vtype = vt;
                name_toks.remove(0);
            }
        }
        if name_toks.is_empty() {
            return Err(rc_err(198, "predict requires variable name(s)"));
        }

        let k_out = meta.outcomes.len();
        let r = meta.nonbase_idxs.len();
        let p_x = meta.term_names.len();
        let has_cons = is_re && !meta.noconstant;

        let out_names: Vec<String> = if stat == "scores" && name_toks.len() == 1 && name_toks[0].ends_with('*') {
            let stub = name_toks[0].trim_end_matches('*');
            (1..=r).map(|i| format!("{stub}{i}")).collect()
        } else {
            name_toks
        };

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let n_rows = ds.row_count();
        let pcol = ds.column_index(&meta.ivar)?;

        let mut cols_out: Vec<Vec<Cell>> = if stat == "scores" {
            let n_sc = out_names.len().min(r * p_x);
            let mut cols = vec![vec![Cell::Missing; n_rows]; n_sc];
            for row in 0..n_rows {
                if !mask[row] {
                    continue;
                }
                if let Some(sc) = meta.row_scores.get(&row) {
                    for j in 0..n_sc {
                        if let Some(&v) = sc.get(j) {
                            cols[j][row] = Cell::Number(v);
                        }
                    }
                }
            }
            cols
        } else {
            let rule = gh_rule(meta.n_quad);
            let dim = if is_re { meta.cov.n_re_dims(r) } else { 0 };
            let (nodes, log_w, _) = if is_re && stat == "pr" {
                try_build_nd_gh_grid(&rule, dim)?
            } else {
                (Vec::new(), Vec::new(), Vec::new())
            };
            let w_lin: Vec<f64> = log_w.iter().map(|lw| lw.exp()).collect();

            let target_idxs: Vec<usize> = if out_names.len() == 1 {
                if let Some(ref o_spec) = outcome_opt {
                    vec![resolve_outcome_idx(&meta, o_spec)?]
                } else {
                    vec![0]
                }
            } else if out_names.len() == k_out {
                (0..k_out).collect()
            } else {
                return Err(rc_err(
                    198,
                    format!("predict requires 1 or {k_out} variable names"),
                ));
            };

            let mut cols = vec![vec![Cell::Missing; n_rows]; out_names.len()];
            let u_zero = vec![0.0_f64; r];
            let mut probs = vec![0.0_f64; k_out];
            let mut marg_p = vec![0.0_f64; k_out];
            let mut u_m = vec![0.0_f64; r];

            for row in 0..n_rows {
                if !mask[row] {
                    continue;
                }
                let cells = &ds.rows[row];
                let Some(x) = eval_x_row_ml(&meta.terms, cells, has_cons, None) else {
                    continue;
                };
                let mut eta0 = vec![0.0_f64; r];
                for k in 0..r {
                    let mut e = 0.0;
                    for j in 0..p_x {
                        e += x[j] * meta.beta[k][j];
                    }
                    eta0[k] = e;
                }
                let u_eb = if is_re {
                    PanelKey::from_cell(&cells[pcol])
                        .and_then(|pk| meta.panel_eb_u.get(&pk))
                        .map(|v| v.as_slice())
                        .unwrap_or(&u_zero)
                } else {
                    &u_zero
                };

                let eval_softmax = |u: &[f64], out: &mut [f64]| {
                    let mut mx = 0.0_f64;
                    for k in 0..r {
                        let e = eta0[k] + u[k];
                        if e > mx {
                            mx = e;
                        }
                    }
                    let mut sum_e = (-mx).exp();
                    for k in 0..r {
                        sum_e += (eta0[k] + u[k] - mx).exp();
                    }
                    let lse = mx + sum_e.ln();
                    out[meta.base_idx] = (-lse).exp();
                    for (k, &oi) in meta.nonbase_idxs.iter().enumerate() {
                        out[oi] = (eta0[k] + u[k] - lse).exp();
                    }
                };

                match stat.as_str() {
                    "pr" => {
                        marg_p.fill(0.0);
                        for (m, am) in nodes.iter().enumerate() {
                            for k in 0..r {
                                let mut uk = 0.0;
                                for d in 0..dim {
                                    uk += meta.chol_l[k][d] * am[d];
                                }
                                u_m[k] = uk;
                            }
                            eval_softmax(&u_m, &mut probs);
                            let wm = w_lin[m];
                            for oi in 0..k_out {
                                marg_p[oi] += wm * probs[oi];
                            }
                        }
                        for (ci, &ti) in target_idxs.iter().enumerate() {
                            cols[ci][row] = Cell::Number(marg_p[ti]);
                        }
                    }
                    "pcr" => {
                        eval_softmax(u_eb, &mut probs);
                        for (ci, &ti) in target_idxs.iter().enumerate() {
                            cols[ci][row] = Cell::Number(probs[ti]);
                        }
                    }
                    "pu0" => {
                        eval_softmax(&u_zero, &mut probs);
                        for (ci, &ti) in target_idxs.iter().enumerate() {
                            cols[ci][row] = Cell::Number(probs[ti]);
                        }
                    }
                    "xb" => {
                        for (ci, &ti) in target_idxs.iter().enumerate() {
                            let val = if ti == meta.base_idx {
                                0.0
                            } else {
                                let k = meta.nonbase_idxs.iter().position(|&x| x == ti).unwrap();
                                eta0[k] + if is_re { u_eb[k] } else { 0.0 }
                            };
                            cols[ci][row] = Cell::Number(val);
                        }
                    }
                    "xb0" => {
                        for (ci, &ti) in target_idxs.iter().enumerate() {
                            let val = if ti == meta.base_idx {
                                0.0
                            } else {
                                let k = meta.nonbase_idxs.iter().position(|&x| x == ti).unwrap();
                                eta0[k]
                            };
                            cols[ci][row] = Cell::Number(val);
                        }
                    }
                    _ => unreachable!(),
                }
            }
            cols
        };

        let ds_mut = self.dataset.as_mut().unwrap();
        for (nm, data) in out_names.iter().zip(cols_out.drain(..)) {
            if ds_mut.variable_index(nm).is_some() {
                return Err(rc_err(110, format!("variable {nm} already defined")));
            }
            ds_mut.add_variable(nm.clone(), vtype, data)?;
        }
        Ok(true)
    }

    // -----------------------------------------------------------------------
    // `margins` for `xtmlogit` (`margins var`, `margins r.var`, `predict(...)`)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_xtmlogit_margins(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let cmd2 = self
            .e_results
            .get("cmd2")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        if cmd != "xtmlogit" && cmd2 != "xtmlogit" {
            return Ok(false);
        }
        let Some(meta) = self.last_xtmlogit.clone() else {
            return Ok(false);
        };
        let is_re = meta.model == "re";

        let (main_raw, options) = split_comma(rest.trim());
        let (main_s, qualifiers) = split_qualifiers(main_raw)?;
        let main_toks = split_names(main_s.trim());
        let mut predict_raw: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["predict", "pr"]) {
                predict_raw = Some(inner);
            }
        }
        let (pred_stat, pred_outcome) = if let Some(ref pr) = predict_raw {
            let mut st = if is_re { "pr".to_string() } else { "pu0".to_string() };
            let mut oc: Option<String> = None;
            for tok in split_option_tokens(pr) {
                if let Some(inner) = parse_paren_option(&tok, &["outcome", "out"]) {
                    oc = Some(inner);
                } else {
                    st = tok.to_ascii_lowercase();
                }
            }
            (st, oc)
        } else {
            (if is_re { "pr".to_string() } else { "pu0".to_string() }, None)
        };
        if pred_stat == "pcr" {
            return Err(rc_err(
                198,
                "option predict(pcr) not allowed with margins after xtmlogit",
            ));
        }
        if !is_re && matches!(pred_stat.as_str(), "pr" | "xb0") {
            return Err(rc_err(
                198,
                format!("option predict({pred_stat}) not allowed after xtmlogit, fe"),
            ));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let qual_mask = self.selected_mask(ds, &qualifiers)?;
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| qual_mask[r] && meta.sample_mask.get(r).copied().unwrap_or(false))
            .collect();
        let n_obs = rows.len();
        if n_obs == 0 {
            return Err(rc_err(2000, "no observations"));
        }

        let k_out = meta.outcomes.len();
        let r = meta.nonbase_idxs.len();
        let p_x = meta.term_names.len();
        let has_cons = is_re && !meta.noconstant;
        let full_dim = meta.theta_full.len();
        let v_off = r * p_x;

        let target_outcomes: Vec<usize> = if let Some(ref o_spec) = pred_outcome {
            vec![resolve_outcome_idx(&meta, o_spec)?]
        } else {
            (0..k_out).collect()
        };

        let rule = gh_rule(meta.n_quad);
        let dim_re = if is_re { meta.cov.n_re_dims(r) } else { 0 };
        let (nodes, log_w, _) = if is_re && pred_stat == "pr" {
            try_build_nd_gh_grid(&rule, dim_re)?
        } else {
            (Vec::new(), Vec::new(), Vec::new())
        };
        let w_lin: Vec<f64> = log_w.iter().map(|lw| lw.exp()).collect();

        // Build Sigma_u Cholesky for an arbitrary natural theta vector (only var(u_k)/cov used)
        let chol_from_theta = |th: &[f64]| -> Vec<Vec<f64>> {
            if !is_re {
                return Vec::new();
            }
            let mut l = vec![vec![0.0; dim_re]; r];
            match meta.cov {
                XtmlogitCov::Independent => {
                    for k in 0..r {
                        l[k][k] = th[v_off + k].max(1e-12).sqrt();
                    }
                }
                XtmlogitCov::Shared => {
                    let sd = th[v_off].max(1e-12).sqrt();
                    for row in l.iter_mut().take(r) {
                        row[0] = sd;
                    }
                }
                XtmlogitCov::Identity => {
                    let sd = th[v_off].max(1e-12).sqrt();
                    for k in 0..r {
                        l[k][k] = sd;
                    }
                }
                XtmlogitCov::Unstructured | XtmlogitCov::Exchangeable => {
                    let mut sig = vec![vec![0.0; r]; r];
                    for k in 0..r {
                        sig[k][k] = th[v_off + k].max(1e-12);
                    }
                    let mut pos = r;
                    for i in 0..r {
                        for j in (i + 1)..r {
                            let c = if meta.cov == XtmlogitCov::Exchangeable {
                                th[v_off + 1]
                            } else {
                                th[v_off + pos]
                            };
                            sig[i][j] = c;
                            sig[j][i] = c;
                            pos += 1;
                        }
                    }
                    // Simple Cholesky (safe for small perturbations around PD optimum)
                    for i in 0..r {
                        for j in 0..=i {
                            let mut s = sig[i][j];
                            for k in 0..j {
                                s -= l[i][k] * l[j][k];
                            }
                            if i == j {
                                l[i][j] = s.max(1e-12).sqrt();
                            } else {
                                l[i][j] = s / l[j][j];
                            }
                        }
                    }
                }
            }
            l
        };

        // Evaluate average predicted vector across `target_outcomes` for optional variable override
        let eval_avg_vec = |th: &[f64], override_var: Option<(usize, f64)>| -> Vec<f64> {
            let l_mat = chol_from_theta(th);
            let mut acc = vec![0.0_f64; target_outcomes.len()];
            let mut eta0 = vec![0.0_f64; r];
            let mut u_m = vec![0.0_f64; r];
            let mut probs = vec![0.0_f64; k_out];
            for &row in &rows {
                let Some(x) = eval_x_row_ml(&meta.terms, &ds.rows[row], has_cons, override_var) else {
                    continue;
                };
                for k in 0..r {
                    let off = k * p_x;
                    let mut e = 0.0;
                    for j in 0..p_x {
                        e += x[j] * th[off + j];
                    }
                    eta0[k] = e;
                }
                match pred_stat.as_str() {
                    "pr" => {
                        for (m, am) in nodes.iter().enumerate() {
                            for k in 0..r {
                                let mut uk = 0.0;
                                for d in 0..dim_re {
                                    uk += l_mat[k][d] * am[d];
                                }
                                u_m[k] = uk;
                            }
                            let mut mx = 0.0_f64;
                            for k in 0..r {
                                let e = eta0[k] + u_m[k];
                                if e > mx { mx = e; }
                            }
                            let mut sum_e = (-mx).exp();
                            for k in 0..r {
                                sum_e += (eta0[k] + u_m[k] - mx).exp();
                            }
                            let lse = mx + sum_e.ln();
                            probs[meta.base_idx] = (-lse).exp();
                            for (k, &oi) in meta.nonbase_idxs.iter().enumerate() {
                                probs[oi] = (eta0[k] + u_m[k] - lse).exp();
                            }
                            let wm = w_lin[m];
                            for (ti, &oi) in target_outcomes.iter().enumerate() {
                                acc[ti] += wm * probs[oi];
                            }
                        }
                    }
                    "pu0" => {
                        let mut mx = 0.0_f64;
                        for k in 0..r {
                            if eta0[k] > mx { mx = eta0[k]; }
                        }
                        let mut sum_e = (-mx).exp();
                        for k in 0..r {
                            sum_e += (eta0[k] - mx).exp();
                        }
                        let lse = mx + sum_e.ln();
                        probs[meta.base_idx] = (-lse).exp();
                        for (k, &oi) in meta.nonbase_idxs.iter().enumerate() {
                            probs[oi] = (eta0[k] - lse).exp();
                        }
                        for (ti, &oi) in target_outcomes.iter().enumerate() {
                            acc[ti] += probs[oi];
                        }
                    }
                    "xb" | "xb0" => {
                        for (ti, &oi) in target_outcomes.iter().enumerate() {
                            let val = if oi == meta.base_idx {
                                0.0
                            } else {
                                let k = meta.nonbase_idxs.iter().position(|&x| x == oi).unwrap();
                                eta0[k]
                            };
                            acc[ti] += val;
                        }
                    }
                    _ => {}
                }
            }
            let inv_n = 1.0 / (n_obs as f64);
            for v in &mut acc {
                *v *= inv_n;
            }
            acc
        };

        // Parse optional marginlist variable (plain `var` or contrast `r.var`)
        let (is_contrast, mvar_opt) = if let Some(tok) = main_toks.first() {
            if let Some(vn) = tok.strip_prefix("r.").or_else(|| tok.strip_prefix("R.")) {
                (true, Some(vn.to_string()))
            } else {
                (false, Some(tok.clone()))
            }
        } else {
            (false, None)
        };

        let z_crit = normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
        let lvl_s = coef_table::fmt_level(self.level);

        if let Some(mvar) = mvar_opt {
            let vcol = ds.column_index(&mvar)?;
            let mut lvls: Vec<f64> = rows
                .iter()
                .filter_map(|&row| ds.rows[row][vcol].as_number())
                .collect();
            lvls.sort_by(|a, b| a.total_cmp(b));
            lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
            let lvl_labels: Vec<String> = lvls
                .iter()
                .map(|&v| {
                    value_label_text(ds, vcol, v).unwrap_or_else(|| {
                        if (v - v.round()).abs() < 1e-9 {
                            format!("{}", v.round() as i64)
                        } else {
                            format!("{v}")
                        }
                    })
                })
                .collect();

            if is_contrast && lvls.len() >= 2 {
                // Contrast `margins r.var` (each non-base level minus base level 0)
                let eval_c = |th: &[f64]| -> Vec<f64> {
                    let base = eval_avg_vec(th, Some((vcol, lvls[0])));
                    let mut out = Vec::with_capacity(target_outcomes.len() * (lvls.len() - 1));
                    for &oi_pos in &(0..target_outcomes.len()).collect::<Vec<_>>() {
                        for lv in &lvls[1..] {
                            let cur = eval_avg_vec(th, Some((vcol, *lv)));
                            out.push(cur[oi_pos] - base[oi_pos]);
                        }
                    }
                    out
                };
                let c_vals = eval_c(&meta.theta_full);
                let m_len = c_vals.len();
                let mut jac = vec![vec![0.0_f64; full_dim]; m_len];
                let mut th = meta.theta_full.clone();
                for j in 0..full_dim {
                    let h = 1e-6 * (1.0 + th[j].abs());
                    let o = th[j];
                    th[j] = o + h;
                    let fp = eval_c(&th);
                    th[j] = o - h;
                    let fm = eval_c(&th);
                    th[j] = o;
                    for a in 0..m_len {
                        jac[a][j] = (fp[a] - fm[a]) / (2.0 * h);
                    }
                }
                let mut v_c = vec![vec![0.0_f64; m_len]; m_len];
                for a in 0..m_len {
                    for b in 0..m_len {
                        let mut s = 0.0;
                        for i in 0..full_dim {
                            for j in 0..full_dim {
                                s += jac[a][i] * meta.vcov_full[i][j] * jac[b][j];
                            }
                        }
                        v_c[a][b] = s;
                    }
                }
                let ses: Vec<f64> = (0..m_len).map(|i| v_c[i][i].max(0.0).sqrt()).collect();
                let mut c_names = Vec::with_capacity(m_len);
                for &oi in &target_outcomes {
                    for lbl in &lvl_labels[1..] {
                        c_names.push(format!("({lbl} vs {}) {}", lvl_labels[0], oi + 1));
                    }
                }
                // Joint Wald chi2 over linearly independent subset (drop last outcome if full probability set sums to 0)
                let joint_df = if pred_outcome.is_none() && matches!(pred_stat.as_str(), "pr" | "pu0") && target_outcomes.len() >= 2 {
                    m_len - (lvls.len() - 1)
                } else {
                    m_len
                };
                let mut vj = vec![vec![0.0_f64; joint_df]; joint_df];
                for a in 0..joint_df {
                    for b in 0..joint_df {
                        vj[a][b] = v_c[a][b];
                    }
                }
                let joint_chi2 = invert_matrix(&vj)
                    .map(|vi| {
                        let mut q = 0.0;
                        for a in 0..joint_df {
                            for b in 0..joint_df {
                                q += c_vals[a] * vi[a][b] * c_vals[b];
                            }
                        }
                        q.max(0.0)
                    })
                    .unwrap_or(0.0);
                let joint_p = chi2_sf(joint_chi2, joint_df as f64);

                let mut b_mat = StataMatrix::new(1, m_len, c_vals.clone());
                b_mat.col_names = c_names.clone();
                let mut v_flat = Vec::with_capacity(m_len * m_len);
                for row in &v_c {
                    v_flat.extend_from_slice(row);
                }
                let mut v_mat = StataMatrix::new(m_len, m_len, v_flat);
                v_mat.row_names = c_names.clone();
                v_mat.col_names = c_names.clone();
                self.r_results.clear();
                self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
                self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
                self.r_matrices.insert("b".to_string(), b_mat);
                self.r_matrices.insert("V".to_string(), v_mat);
                self.r_matrices.insert(
                    "table".to_string(),
                    build_r_table_ml(&c_names, &c_vals, &ses, self.level, false),
                );
                if !quiet {
                    println!(
                        "{:<48}Number of obs = {:>10}",
                        "Contrasts of predictive margins",
                        coef_table::fmt_int_commas(n_obs)
                    );
                    println!();
                    let line = "-".repeat(60);
                    println!("{line}");
                    println!("{:>26} | {:>5} {:>10} {:>10}", "", "df", "chi2", "P>chi2");
                    println!("{:-<27}+{:-<32}", "", "");
                    for a in 0..m_len {
                        let c2 = if ses[a] > 0.0 {
                            (c_vals[a] / ses[a]).powi(2)
                        } else {
                            0.0
                        };
                        let pv = chi2_sf(c2, 1.0);
                        println!(
                            "{:>26} | {:>5} {:>10.2} {:>10.4}",
                            c_names[a], 1, c2, pv
                        );
                    }
                    println!("{:-<27}+{:-<32}", "", "");
                    println!(
                        "{:>26} | {:>5} {:>10.2} {:>10.4}",
                        "Joint", joint_df, joint_chi2, joint_p
                    );
                    println!("{line}");
                    println!();
                    let line2 = "-".repeat(78);
                    println!("{line2}");
                    println!("{:>26} | {:>11}   Delta-method", "", "");
                    println!(
                        "{:>26} | {:>11} {:>10}   [{lvl_s}% conf. interval]",
                        "", "Contrast", "std. err."
                    );
                    println!("{:-<27}+{:-<50}", "", "");
                    for a in 0..m_len {
                        let lo = c_vals[a] - z_crit * ses[a];
                        let hi = c_vals[a] + z_crit * ses[a];
                        println!(
                            "{:>26} | {:>11} {:>10}   {:>11} {:>11}",
                            c_names[a],
                            fmt_val(c_vals[a]),
                            fmt_val(ses[a]),
                            fmt_val(lo),
                            fmt_val(hi)
                        );
                    }
                    println!("{line2}");
                }
                return Ok(true);
            }

            // Standard predictive margins over factor levels of `mvar`
            let eval_all = |th: &[f64]| -> Vec<f64> {
                let by_lvl: Vec<Vec<f64>> = lvls
                    .iter()
                    .map(|&lv| eval_avg_vec(th, Some((vcol, lv))))
                    .collect();
                let mut out = Vec::with_capacity(target_outcomes.len() * lvls.len());
                for oi_pos in 0..target_outcomes.len() {
                    for lvec in &by_lvl {
                        out.push(lvec[oi_pos]);
                    }
                }
                out
            };
            let vals = eval_all(&meta.theta_full);
            let m_len = vals.len();
            let mut jac = vec![vec![0.0_f64; full_dim]; m_len];
            let mut th = meta.theta_full.clone();
            for j in 0..full_dim {
                let h = 1e-6 * (1.0 + th[j].abs());
                let o = th[j];
                th[j] = o + h;
                let fp = eval_all(&th);
                th[j] = o - h;
                let fm = eval_all(&th);
                th[j] = o;
                for a in 0..m_len {
                    jac[a][j] = (fp[a] - fm[a]) / (2.0 * h);
                }
            }
            let mut v_out = vec![vec![0.0_f64; m_len]; m_len];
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
            let mut m_names = Vec::with_capacity(m_len);
            for &oi in &target_outcomes {
                for lbl in &lvl_labels {
                    m_names.push(format!("{}#{lbl}", oi + 1));
                }
            }
            let mut b_mat = StataMatrix::new(1, m_len, vals.clone());
            b_mat.col_names = m_names.clone();
            let mut v_flat = Vec::with_capacity(m_len * m_len);
            for row in &v_out {
                v_flat.extend_from_slice(row);
            }
            let mut v_mat = StataMatrix::new(m_len, m_len, v_flat);
            v_mat.row_names = m_names.clone();
            v_mat.col_names = m_names.clone();
            self.r_results.clear();
            self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
            self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
            self.r_matrices.insert("b".to_string(), b_mat);
            self.r_matrices.insert("V".to_string(), v_mat);
            self.r_matrices.insert(
                "table".to_string(),
                build_r_table_ml(&m_names, &vals, &ses, self.level, false),
            );
            if !quiet {
                println!(
                    "{:<48}Number of obs = {:>10}",
                    "Predictive margins",
                    coef_table::fmt_int_commas(n_obs)
                );
                println!();
                let line = "-".repeat(78);
                println!("{line}");
                println!("{:>14} | {:>11}   Delta-method", "", "");
                println!(
                    "{:>14} | {:>11} {:>10} {:>7} {:>7}   [{lvl_s}% conf. interval]",
                    "", "Margin", "std. err.", "z", "P>|z|"
                );
                println!("{:-<15}+{:-<62}", "", "");
                for a in 0..m_len {
                    let est = vals[a];
                    let se = ses[a];
                    let z = if se > 0.0 { est / se } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    let lo = est - z_crit * se;
                    let hi = est + z_crit * se;
                    println!(
                        "{:>14} | {:>11} {:>10} {:>7} {:>7}   {:>11} {:>11}",
                        m_names[a],
                        fmt_val(est),
                        fmt_val(se),
                        if z.is_finite() { format!("{z:.2}") } else { ".".to_string() },
                        fmt_p(p),
                        fmt_val(lo),
                        fmt_val(hi)
                    );
                }
                println!("{line}");
            }
            return Ok(true);
        }

        // Plain predictive margins without marginlist
        let vals = eval_avg_vec(&meta.theta_full, None);
        let m_len = vals.len();
        let mut jac = vec![vec![0.0_f64; full_dim]; m_len];
        let mut th = meta.theta_full.clone();
        for j in 0..full_dim {
            let h = 1e-6 * (1.0 + th[j].abs());
            let o = th[j];
            th[j] = o + h;
            let fp = eval_avg_vec(&th, None);
            th[j] = o - h;
            let fm = eval_avg_vec(&th, None);
            th[j] = o;
            for a in 0..m_len {
                jac[a][j] = (fp[a] - fm[a]) / (2.0 * h);
            }
        }
        let mut v_out = vec![vec![0.0_f64; m_len]; m_len];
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
        let m_names: Vec<String> = target_outcomes.iter().map(|&oi| format!("outcome{}", oi + 1)).collect();
        let mut b_mat = StataMatrix::new(1, m_len, vals.clone());
        b_mat.col_names = m_names.clone();
        let mut v_flat = Vec::with_capacity(m_len * m_len);
        for row in &v_out {
            v_flat.extend_from_slice(row);
        }
        let mut v_mat = StataMatrix::new(m_len, m_len, v_flat);
        v_mat.row_names = m_names.clone();
        v_mat.col_names = m_names.clone();
        self.r_results.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_matrices.insert("b".to_string(), b_mat);
        self.r_matrices.insert("V".to_string(), v_mat);
        self.r_matrices.insert(
            "table".to_string(),
            build_r_table_ml(&m_names, &vals, &ses, self.level, false),
        );
        if !quiet {
            println!(
                "{:<48}Number of obs = {:>10}",
                "Predictive margins",
                coef_table::fmt_int_commas(n_obs)
            );
        }
        Ok(true)
    }
}
