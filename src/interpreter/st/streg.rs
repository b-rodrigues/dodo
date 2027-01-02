//! Interpreter handlers for `streg` and `predict` after `streg`.

use std::collections::{BTreeMap, BTreeSet};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Cell;
use crate::interpreter::coef_table::{fmt_g, fmt_int_commas};
use crate::interpreter::parser::split_weight_clause;
use crate::interpreter::{
    parse_paren_option, rc_err, split_comma, split_names, split_option_tokens, split_qualifiers,
    Interpreter,
};
use crate::output::println;
use crate::regression::{chi2_sf, expand_rhs_design, normal_inv_cdf};
use crate::st::cox::two_sided_p;
use crate::st::streg::{fit_streg, StregMeta, StregObs};
use crate::st::{
    cell_key, eval_dist, eval_mean_time, eval_quantile_time, require_st_cols, st_id_col, StDist,
    StModelState, StSettings,
};

use super::cox::eval_design_term;

fn parse_dist(name: &str) -> Result<StDist, String> {
    match name.trim().to_ascii_lowercase().as_str() {
        "exp" | "expo" | "expon" | "expone" | "exponen" | "exponent" | "exponenti"
        | "exponentia" | "exponential" | "e" => Ok(StDist::Exponential),
        "weib" | "weibu" | "weibul" | "weibull" | "w" => Ok(StDist::Weibull),
        "gomp" | "gompe" | "gomper" | "gompert" | "gompertz" => Ok(StDist::Gompertz),
        "lnorm" | "lnorma" | "lnormal" | "logn" | "logno" | "lognor" | "lognorm" | "lognorma"
        | "lognormal" => Ok(StDist::Lognormal),
        "llog" | "llogi" | "llogis" | "llogist" | "llogisti" | "llogistic" | "logl" | "loglo"
        | "loglog" | "loglogi" | "loglogis" | "loglogist" | "loglogisti" | "loglogistic" => {
            Ok(StDist::Loglogistic)
        }
        "ggam" | "ggamm" | "ggamma" | "gamma" => Ok(StDist::Ggamma),
        other => Err(rc_err(198, format!("unknown distribution({other})"))),
    }
}

fn dist_title(dist: StDist, aft: bool) -> &'static str {
    match (dist, aft) {
        (StDist::Exponential, false) => "Exponential PH regression",
        (StDist::Exponential, true) => "Exponential AFT regression",
        (StDist::Weibull, false) => "Weibull PH regression",
        (StDist::Weibull, true) => "Weibull AFT regression",
        (StDist::Gompertz, _) => "Gompertz PH regression",
        (StDist::Lognormal, _) => "Lognormal AFT regression",
        (StDist::Loglogistic, _) => "Loglogistic AFT regression",
        (StDist::Ggamma, _) => "Generalized gamma AFT regression",
    }
}

fn anc1_name(dist: StDist) -> Option<&'static str> {
    match dist {
        StDist::Exponential => None,
        StDist::Weibull => Some("ln_p"),
        StDist::Gompertz => Some("gamma"),
        StDist::Lognormal => Some("lnsigma"),
        StDist::Loglogistic => Some("lngamma"),
        StDist::Ggamma => Some("lnsigma"),
    }
}

fn resolve_param_label(ds: Option<&crate::dataset::Dataset>, name: &str) -> String {
    if let (Some(d), Some((lvl_s, var))) = (ds, name.split_once('.')) {
        if let Ok(col) = d.column_index(var) {
            if let Ok(lvl) = lvl_s.parse::<f64>() {
                let vl = crate::st::fmt_cell_labeled(d, col, &Cell::Number(lvl));
                if !vl.is_empty() && vl != lvl_s {
                    return vl;
                }
            }
        }
    }
    name.to_string()
}

fn print_streg_table(meta: &StregMeta, ds: Option<&crate::dataset::Dataset>, level: f64, nohr: bool) {
    let zcrit = normal_inv_cdf(0.5 + level / 200.0);
    println!();
    println!("{}", dist_title(meta.dist, meta.aft));
    if let Some(ref fr) = meta.frailty {
        let lbl = if fr == "gamma" {
            "Gamma"
        } else {
            "Inverse-Gaussian"
        };
        if meta.shared_var.is_some() {
            println!("{lbl} shared frailty");
        } else {
            println!("{lbl} frailty");
        }
    }
    if !meta.strata_vars.is_empty() {
        println!("Strata variable: {}", meta.strata_vars.join(" "));
    }
    let ll_lbl = if meta.is_wald {
        "Log pseudolikelihood"
    } else {
        "Log likelihood"
    };
    let k_slope = if meta.has_const && meta.k_main > 0 {
        meta.k_main - 1
    } else {
        meta.k_main
    };
    let chi_lbl = if meta.is_wald {
        format!("Wald chi2({k_slope})")
    } else {
        format!("LR chi2({k_slope})")
    };
    println!();
    println!(
        "{:<40} {:>16} = {:>10}",
        format!("No. of subjects = {:>12}", fmt_int_commas(meta.n_sub)),
        "Number of obs",
        fmt_int_commas(meta.n_obs)
    );
    if let Some(ng) = meta.n_groups {
        println!(
            "{:<40} {:>16} = {:>10}",
            format!("No. of failures = {:>12}", fmt_int_commas(meta.n_fail)),
            "Number of groups",
            fmt_int_commas(ng)
        );
    } else {
        println!(
            "{:<40}",
            format!("No. of failures = {:>12}", fmt_int_commas(meta.n_fail))
        );
    }
    println!(
        "{:<40} {:>16} = {:>10.2}",
        format!("Time at risk    = {:>12}", fmt_g(meta.risk, 10)),
        chi_lbl,
        meta.chi2
    );
    println!(
        "{:<40} {:>16} = {:>10.4}",
        format!("{ll_lbl} = {:>11.6}", meta.log_lik),
        "Prob > chi2",
        meta.p_chi2
    );
    println!();
    if meta.is_wald {
        println!(
            "(Std. err. adjusted for {} clusters in id)",
            fmt_int_commas(meta.n_sub)
        );
    }
    let exp_mode = !meta.aft && !nohr;
    let col_hdr = if exp_mode {
        "Haz. ratio"
    } else {
        "Coefficient"
    };
    println!("{}", "-".repeat(78));
    println!(
        "{:>12} | {:>10} {:>10} {:>7} {:>7}    [{level:.0}% conf. interval]",
        "_t", col_hdr, "Std. err.", "z", "P>|z|"
    );
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    for i in 0..meta.k_main {
        let b = meta.params[i];
        let se = meta.v_mat[i][i].max(0.0).sqrt();
        let z = if se > 0.0 && se.is_finite() { b / se } else { 0.0 };
        let pv = two_sided_p(z);
        let (db, dse, lo, hi) = if exp_mode {
            let e = b.exp();
            (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        } else {
            (b, se, b - zcrit * se, b + zcrit * se)
        };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            resolve_param_label(ds, &meta.param_names[i]),
            fmt_g(db, 9),
            fmt_g(dse, 9),
            z,
            pv,
            fmt_g(lo, 9),
            fmt_g(hi, 9),
        );
    }
    if meta.k_anc1 > 0 {
        let anm = anc1_name(meta.dist).unwrap_or("anc1");
        if meta.k_anc1 == 1 {
            let idx = meta.k_main;
            let b = meta.params[idx];
            let se = meta.v_mat[idx][idx].max(0.0).sqrt();
            let z = if se > 0.0 { b / se } else { 0.0 };
            println!(
                "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                format!("/{anm}"),
                fmt_g(b, 9),
                fmt_g(se, 9),
                z,
                two_sided_p(z),
                fmt_g(b - zcrit * se, 9),
                fmt_g(b + zcrit * se, 9),
            );
        } else {
            println!("{anm:>12} |");
            for j in 0..meta.k_anc1 {
                let idx = meta.k_main + j;
                let b = meta.params[idx];
                let se = meta.v_mat[idx][idx].max(0.0).sqrt();
                let z = if se > 0.0 { b / se } else { 0.0 };
                println!(
                    "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
                    resolve_param_label(ds, &meta.param_names[idx]),
                    fmt_g(b, 9),
                    fmt_g(se, 9),
                    z,
                    two_sided_p(z),
                    fmt_g(b - zcrit * se, 9),
                    fmt_g(b + zcrit * se, 9),
                );
            }
        }
    }
    if meta.k_anc2 > 0 {
        let idx = meta.k_main + meta.k_anc1;
        let b = meta.params[idx];
        let se = meta.v_mat[idx][idx].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { 0.0 };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            "/kappa",
            fmt_g(b, 9),
            fmt_g(se, 9),
            z,
            two_sided_p(z),
            fmt_g(b - zcrit * se, 9),
            fmt_g(b + zcrit * se, 9),
        );
    }
    if let Some(_th) = meta.theta {
        let idx = meta.params.len() - 1;
        let b = meta.params[idx];
        let se = meta.v_mat[idx][idx].max(0.0).sqrt();
        let z = if se > 0.0 { b / se } else { 0.0 };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            "/lntheta",
            fmt_g(b, 9),
            fmt_g(se, 9),
            z,
            two_sided_p(z),
            fmt_g(b - zcrit * se, 9),
            fmt_g(b + zcrit * se, 9),
        );
    }
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    if meta.dist == StDist::Weibull && meta.k_anc1 == 1 {
        let lnp = meta.params[meta.k_main];
        let se_lnp = meta.v_mat[meta.k_main][meta.k_main].max(0.0).sqrt();
        let p = lnp.exp();
        let inv_p = (-lnp).exp();
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "p",
            fmt_g(p, 9),
            fmt_g(p * se_lnp, 9),
            fmt_g((lnp - zcrit * se_lnp).exp(), 9),
            fmt_g((lnp + zcrit * se_lnp).exp(), 9),
        );
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "1/p",
            fmt_g(inv_p, 9),
            fmt_g(inv_p * se_lnp, 9),
            fmt_g((-lnp - zcrit * se_lnp).exp(), 9),
            fmt_g((-lnp + zcrit * se_lnp).exp(), 9),
        );
    } else if meta.dist == StDist::Lognormal && meta.k_anc1 == 1 {
        let lns = meta.params[meta.k_main];
        let se = meta.v_mat[meta.k_main][meta.k_main].max(0.0).sqrt();
        let s = lns.exp();
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "sigma",
            fmt_g(s, 9),
            fmt_g(s * se, 9),
            fmt_g((lns - zcrit * se).exp(), 9),
            fmt_g((lns + zcrit * se).exp(), 9),
        );
    } else if meta.dist == StDist::Loglogistic && meta.k_anc1 == 1 {
        let lng = meta.params[meta.k_main];
        let se = meta.v_mat[meta.k_main][meta.k_main].max(0.0).sqrt();
        let g = lng.exp();
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "gamma",
            fmt_g(g, 9),
            fmt_g(g * se, 9),
            fmt_g((lng - zcrit * se).exp(), 9),
            fmt_g((lng + zcrit * se).exp(), 9),
        );
    } else if meta.dist == StDist::Ggamma && meta.k_anc1 == 1 {
        let lns = meta.params[meta.k_main];
        let se = meta.v_mat[meta.k_main][meta.k_main].max(0.0).sqrt();
        let s = lns.exp();
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "sigma",
            fmt_g(s, 9),
            fmt_g(s * se, 9),
            fmt_g((lns - zcrit * se).exp(), 9),
            fmt_g((lns + zcrit * se).exp(), 9),
        );
    }
    if let (Some(th), Some(th_se)) = (meta.theta, meta.theta_se) {
        let lnt = th.max(1e-18).ln();
        let se_lnt = if th > 0.0 { th_se / th } else { f64::NAN };
        println!(
            "{:>12} | {:>10} {:>10}                      {:>10} {:>10}",
            "theta",
            fmt_g(th, 9),
            fmt_g(th_se, 9),
            fmt_g((lnt - zcrit * se_lnt).exp(), 9),
            fmt_g((lnt + zcrit * se_lnt).exp(), 9),
        );
    }
    println!("{}", "-".repeat(78));
    if let (Some(ll_nf), Some(_)) = (meta.ll_nonfrailty, meta.theta) {
        let chibar = (2.0 * (meta.log_lik - ll_nf)).max(0.0);
        let pchibar = if chibar < 1e-6 {
            1.0
        } else {
            0.5 * chi2_sf(chibar, 1.0)
        };
        println!("LR test of theta=0: chibar2(01) = {chibar:.2}   Prob >= chibar2 = {pchibar:.3}");
    }
}

impl Interpreter {
    pub(in crate::interpreter) fn exec_streg(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut dist = StDist::Weibull;
        let mut time_opt = false;
        let mut nohr = false;
        let mut hr_opt = false;
        let mut has_cons = true;
        let mut anc_vars: Vec<String> = Vec::new();
        let mut strata_vars: Vec<String> = Vec::new();
        let mut frailty: Option<String> = None;
        let mut shared_var: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut vce_kind = "oim".to_string();
        let mut cluster_var: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["distribution", "dist", "d"]) {
                dist = parse_dist(&inner)?;
            } else if matches!(low.as_str(), "time" | "aft" | "tr") {
                time_opt = true;
            } else if low == "nohr" {
                nohr = true;
            } else if low == "hr" {
                hr_opt = true;
            } else if low == "noconstant" || low == "nocons" {
                has_cons = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["ancillary", "anc"]) {
                anc_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "str"]) {
                strata_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["frailty", "fr"]) {
                let f = inner.trim().to_ascii_lowercase();
                if f.starts_with("gam") {
                    frailty = Some("gamma".to_string());
                } else if f.starts_with("inv") || f == "ig" {
                    frailty = Some("invgauss".to_string());
                } else {
                    return Err(rc_err(198, format!("unknown frailty({inner})")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["shared"]) {
                shared_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner.trim().to_string());
            } else if low == "robust" || low == "r" {
                vce_kind = "robust".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce_kind = "cluster".to_string();
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let vt = toks.next().unwrap_or("").to_ascii_lowercase();
                match vt.as_str() {
                    "oim" | "opg" => vce_kind = vt,
                    "robust" | "r" => vce_kind = "robust".to_string(),
                    "cluster" | "cl" => {
                        vce_kind = "cluster".to_string();
                        cluster_var = toks.next().map(|s| s.to_string());
                    }
                    other => return Err(rc_err(198, format!("vce({other}) not implemented"))),
                }
            } else if matches!(low.as_str(), "nolog" | "noshow" | "log")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("streg option not implemented: {opt}")));
            }
        }

        let (main_nw, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let rhs_tokens = split_names(varlist_str.trim());

        // Replay (`streg, nohr`)
        if rhs_tokens.is_empty() && !options.to_ascii_lowercase().contains("dist") {
            if let Some(StModelState::Streg(ref m)) = self.last_st_model {
                if !quiet {
                    let eff_nohr = if hr_opt { false } else if nohr { true } else { m.nohr };
                    print_streg_table(m, self.dataset.as_ref(), self.level, eff_nohr);
                }
                return Ok(());
            }
        }

        let aft = match dist {
            StDist::Lognormal | StDist::Loglogistic | StDist::Ggamma => true,
            StDist::Gompertz => false,
            StDist::Exponential | StDist::Weibull => time_opt,
        };
        // Stata streg reports coefficients (not HRs) by default when strata() or ancillary() is specified.
        let nohr = if hr_opt {
            false
        } else if nohr || !anc_vars.is_empty() || !strata_vars.is_empty() {
            true
        } else {
            false
        };

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
            let id_col = st_id_col(ds);
            let settings = StSettings::read(ds);
            let w_col = settings
                .as_ref()
                .and_then(|s| s.weight_var.as_deref())
                .and_then(|w| ds.variable_index(w));
            let mask = self.selected_mask(ds, &qualifiers)?;
            let candidate_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(r, &keep)| {
                    if !keep || ds.rows[r][st_col].as_number() != Some(1.0) {
                        return None;
                    }
                    let (Some(t), Some(t0)) =
                        (ds.rows[r][t_col].as_number(), ds.rows[r][t0_col].as_number())
                    else {
                        return None;
                    };
                    if t <= t0 {
                        return None;
                    }
                    Some(r)
                })
                .collect();

            let mut main_rhs = rhs_tokens.clone();
            let mut anc_rhs = anc_vars.clone();
            if !strata_vars.is_empty() {
                for sv in &strata_vars {
                    let ft = format!("i.{sv}");
                    main_rhs.push(ft.clone());
                    if anc1_name(dist).is_some() {
                        anc_rhs.push(ft);
                    }
                }
            }
            let (mut main_names, main_terms) = if main_rhs.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                expand_rhs_design(ds, &main_rhs, &candidate_rows)?
            };
            if has_cons {
                main_names.push("_cons".to_string());
            }
            let (mut anc1_names, anc1_terms) = if anc1_name(dist).is_some() {
                if anc_rhs.is_empty() {
                    (vec!["_cons".to_string()], Vec::new())
                } else {
                    let (mut an, at) = expand_rhs_design(ds, &anc_rhs, &candidate_rows)?;
                    an.push("_cons".to_string());
                    (an, at)
                }
            } else {
                (Vec::new(), Vec::new())
            };
            let anc2_names: Vec<String> = if dist == StDist::Ggamma {
                vec!["_cons".to_string()]
            } else {
                Vec::new()
            };

            let cl_col = match &cluster_var {
                Some(cv) => Some(ds.column_index(cv)?),
                None => id_col,
            };
            let sh_col = match &shared_var {
                Some(sv) => Some(ds.column_index(sv)?),
                None => None,
            };
            let off_col = match &offset_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };

            let mut shared_map: BTreeMap<String, usize> = BTreeMap::new();
            let mut subj_set: BTreeSet<String> = BTreeSet::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let mut obs = Vec::new();
            let mut t_min = f64::INFINITY;
            let mut t_max = f64::NEG_INFINITY;

            for &r in &candidate_rows {
                let mut x = Vec::with_capacity(main_names.len());
                let mut ok = true;
                for tm in &main_terms {
                    let v = eval_design_term(ds, r, tm);
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    x.push(v);
                }
                if !ok {
                    continue;
                }
                if has_cons {
                    x.push(1.0);
                }
                let mut a1 = Vec::with_capacity(anc1_names.len());
                if anc1_name(dist).is_some() {
                    for tm in &anc1_terms {
                        let v = eval_design_term(ds, r, tm);
                        if !v.is_finite() {
                            ok = false;
                            break;
                        }
                        a1.push(v);
                    }
                    if !ok {
                        continue;
                    }
                    a1.push(1.0);
                }
                let a2 = if dist == StDist::Ggamma {
                    vec![1.0]
                } else {
                    Vec::new()
                };
                let offset = match off_col {
                    Some(oc) => match ds.rows[r][oc].as_number() {
                        Some(v) => v,
                        None => continue,
                    },
                    None => 0.0,
                };
                let w = match w_col {
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(v) if v > 0.0 => v,
                        _ => continue,
                    },
                    None => 1.0,
                };
                let t0 = ds.rows[r][t0_col].as_number().unwrap();
                let t = ds.rows[r][t_col].as_number().unwrap();
                let d = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
                t_min = t_min.min(t);
                t_max = t_max.max(t);
                let id_key = match id_col {
                    Some(ic) => cell_key(&ds.rows[r][ic]),
                    None => r.to_string(),
                };
                let cl_key = match cl_col {
                    Some(cc) => cell_key(&ds.rows[r][cc]),
                    None => r.to_string(),
                };
                let sh_idx = sh_col.map(|sc| {
                    let sk = cell_key(&ds.rows[r][sc]);
                    let next = shared_map.len();
                    *shared_map.entry(sk).or_insert(next)
                });
                subj_set.insert(id_key.clone());
                sample_mask[r] = true;
                obs.push(StregObs {
                    row_idx: r,
                    id_key,
                    cluster_key: cl_key,
                    shared_idx: sh_idx,
                    t0,
                    t,
                    d,
                    w,
                    x,
                    a1,
                    a2,
                    offset,
                });
            }
            if obs.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            let k_main = main_names.len();
            let k_anc1 = anc1_names.len();
            let k_anc2 = anc2_names.len();
            let sh_ng = sh_col.map(|_| shared_map.len());
            let fit = fit_streg(
                &obs,
                dist,
                aft,
                k_main,
                k_anc1,
                k_anc2,
                has_cons,
                frailty.as_deref(),
                sh_ng,
                &vce_kind,
            )?;

            let mut param_names = main_names.clone();
            if k_anc1 > 0 {
                let anm = anc1_name(dist).unwrap_or("anc1");
                for nm in &anc1_names {
                    param_names.push(if k_anc1 == 1 {
                        anm.to_string()
                    } else {
                        nm.clone()
                    });
                }
            }
            if k_anc2 > 0 {
                param_names.push("kappa".to_string());
            }
            if frailty.is_some() {
                param_names.push("lntheta".to_string());
            }

            let tot_w: f64 = obs.iter().map(|o| o.w).sum();
            let mut mean_x = vec![0.0_f64; k_main];
            let mut mean_a1 = vec![0.0_f64; k_anc1];
            let mut mean_a2 = vec![0.0_f64; k_anc2];
            for o in &obs {
                for j in 0..k_main {
                    mean_x[j] += o.w * o.x[j];
                }
                for j in 0..k_anc1 {
                    mean_a1[j] += o.w * o.a1[j];
                }
                for j in 0..k_anc2 {
                    mean_a2[j] += o.w * o.a2[j];
                }
            }
            if tot_w > 0.0 {
                for v in mean_x.iter_mut().chain(mean_a1.iter_mut()).chain(mean_a2.iter_mut()) {
                    *v /= tot_w;
                }
            }

            let n_fail = obs.iter().filter(|o| o.d).count();
            let risk: f64 = obs.iter().map(|o| (o.t - o.t0) * o.w).sum();
            let _ = &mut anc1_names;
            StregMeta {
                dist,
                aft,
                term_names: main_names,
                anc1_names,
                anc2_names,
                strata_vars,
                frailty,
                shared_var,
                offset_var,
                has_const: has_cons,
                params: fit.params,
                param_names,
                v_mat: fit.v_mat,
                n_obs: obs.len(),
                n_fail,
                n_sub: subj_set.len(),
                n_groups: sh_ng,
                risk,
                log_lik: fit.ll,
                ll_0: fit.ll_0,
                chi2: fit.chi2,
                p_chi2: fit.p_chi2,
                is_wald: fit.is_wald,
                theta: fit.theta,
                theta_se: fit.theta_se,
                ll_nonfrailty: fit.ll_nonfrailty,
                nohr,
                sample_mask,
                mean_x,
                mean_a1,
                mean_a2,
                t_min,
                t_max,
                k_main,
                k_anc1,
                k_anc2,
            }
        };

        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("streg".to_string()));
        self.e_results
            .insert("cmd2".to_string(), Cell::String("streg".to_string()));
        self.e_results
            .insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        self.e_results
            .insert("N_sub".to_string(), Cell::Number(meta.n_sub as f64));
        self.e_results
            .insert("N_fail".to_string(), Cell::Number(meta.n_fail as f64));
        self.e_results
            .insert("risk".to_string(), Cell::Number(meta.risk));
        self.e_results
            .insert("ll".to_string(), Cell::Number(meta.log_lik));
        self.e_results
            .insert("ll_0".to_string(), Cell::Number(meta.ll_0));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(meta.chi2));
        self.e_results
            .insert("p".to_string(), Cell::Number(meta.p_chi2));
        self.e_results
            .insert("k".to_string(), Cell::Number(meta.params.len() as f64));
        let k_slope = if meta.has_const && meta.k_main > 0 {
            meta.k_main - 1
        } else {
            meta.k_main
        };
        self.e_results
            .insert("df_m".to_string(), Cell::Number(k_slope as f64));
        if let Some(th) = meta.theta {
            self.e_results.insert("theta".to_string(), Cell::Number(th));
        }
        let mut bmap = std::collections::HashMap::new();
        let mut semap = std::collections::HashMap::new();
        for (i, nm) in meta.param_names.iter().enumerate() {
            bmap.insert(nm.clone(), meta.params[i]);
            semap.insert(nm.clone(), meta.v_mat[i][i].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(meta.sample_mask.clone());
        let k = meta.params.len();
        let mut b_mat = crate::interpreter::StataMatrix::new(1, k, meta.params.clone());
        b_mat.col_names = meta.param_names.clone();
        let mut v_flat = Vec::with_capacity(k * k);
        for row in &meta.v_mat {
            v_flat.extend_from_slice(row);
        }
        let mut vm = crate::interpreter::StataMatrix::new(k, k, v_flat);
        vm.row_names = meta.param_names.clone();
        vm.col_names = meta.param_names.clone();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), vm);
        let t_col_idx = self
            .dataset
            .as_ref()
            .and_then(|d| d.variable_index("_t"))
            .unwrap_or(0);
        let ses: Vec<f64> = (0..k).map(|i| meta.v_mat[i][i].max(0.0).sqrt()).collect();
        let fitted = crate::regression::FittedRegression {
            kind: crate::regression::ModelKind::Stcox,
            depvar_col: t_col_idx,
            depvar_name: "_t".to_string(),
            term_names: meta.param_names.clone(),
            terms: Vec::new(),
            coefs: meta.params.clone(),
            ses,
            vcov: meta.v_mat.clone(),
            noconstant: !meta.has_const,
            sample_mask: meta.sample_mask.clone(),
            n_obs: meta.n_obs,
            df_m: k_slope,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: Some(meta.log_lik),
            ll_0: Some(meta.ll_0),
            chi2: Some(meta.chi2),
            r2_p: None,
            rank: k,
            vce: if meta.is_wald {
                crate::regression::VceMode::Robust
            } else {
                crate::regression::VceMode::Oim
            },
            n_clust: if meta.is_wald { Some(meta.n_sub) } else { None },
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: self.e_results.clone(),
        };
        self.last_regression = Some(fitted);
        self.last_me = None;
        if !quiet {
            print_streg_table(&meta, self.dataset.as_ref(), self.level, meta.nohr);
        }
        self.last_st_model = Some(StModelState::Streg(meta));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_streg_predict(
        &mut self,
        meta: &StregMeta,
        rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(var_part.trim());
        let (vtype, newvar) = if toks.len() >= 2
            && matches!(
                toks[0].to_ascii_lowercase().as_str(),
                "double" | "float" | "long" | "int" | "byte"
            )
        {
            (
                if toks[0].eq_ignore_ascii_case("double") {
                    VariableType::Double
                } else {
                    VariableType::Float
                },
                toks[1].clone(),
            )
        } else {
            (
                VariableType::Float,
                toks.first().cloned().unwrap_or_default(),
            )
        };
        if newvar.is_empty() {
            return Err(rc_err(198, "predict requires a new variable name"));
        }
        let mut stat = "time".to_string();
        let mut use_mean = false;
        let mut use_median = true;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "mean" => {
                    use_mean = true;
                    use_median = false;
                }
                "median" => {
                    use_median = true;
                    use_mean = false;
                }
                "time" | "lntime" | "hazard" | "hr" | "surv" | "csurv" | "csnell" | "mgale"
                | "deviance" | "xb" | "stdp" => stat = low,
                "alpha1" | "unconditional" | "nooffset" => {}
                _ => {}
            }
        }
        if stat == "time" && use_median {
            println!("(option median time assumed; predicted median time)");
        } else if stat == "lntime" && use_median {
            println!("(option median lntime assumed; predicted median log time)");
        } else if stat == "time" && use_mean {
            println!("(option mean time assumed; predicted mean time)");
        }
        let mask = {
            let ds_ref = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            if qualifiers.condition.is_none() && qualifiers.in_range.is_none() {
                vec![true; ds_ref.row_count()]
            } else {
                self.selected_mask(ds_ref, &qualifiers)?
            }
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let t_col = ds.column_index("_t")?;
        let d_col = ds.column_index("_d")?;
        let slope_rhs: Vec<String> = meta
            .term_names
            .iter()
            .filter(|s| s.as_str() != "_cons")
            .cloned()
            .collect();
        let all_rows: Vec<usize> = (0..ds.row_count()).collect();
        let (_, x_terms) = if slope_rhs.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            expand_rhs_design(ds, &slope_rhs, &all_rows)?
        };
        let anc1 = if meta.k_anc1 > 0 {
            meta.params[meta.k_main]
        } else {
            0.0
        };
        let anc2 = if meta.k_anc2 > 0 {
            meta.params[meta.k_main + meta.k_anc1]
        } else {
            0.0
        };
        let mut cells = Vec::with_capacity(ds.row_count());
        let mut miss = 0usize;
        for r in 0..ds.row_count() {
            if !mask[r] {
                cells.push(Cell::Missing);
                miss += 1;
                continue;
            }
            let mut eta = 0.0_f64;
            let mut ok = true;
            for (j, tm) in x_terms.iter().enumerate() {
                let v = eval_design_term(ds, r, tm);
                if !v.is_finite() {
                    ok = false;
                    break;
                }
                eta += meta.params[j] * v;
            }
            if meta.has_const && meta.k_main > 0 {
                eta += meta.params[meta.k_main - 1];
            }
            if !ok {
                cells.push(Cell::Missing);
                miss += 1;
                continue;
            }
            let t = ds.rows[r][t_col].as_number().unwrap_or(f64::NAN);
            let d = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
            let val = match stat.as_str() {
                "xb" => eta,
                "hr" => eta.exp(),
                "stdp" => {
                    let mut xv = Vec::with_capacity(meta.k_main);
                    for tm in &x_terms {
                        xv.push(eval_design_term(ds, r, tm));
                    }
                    if meta.has_const {
                        xv.push(1.0);
                    }
                    let mut v = 0.0;
                    for j in 0..meta.k_main.min(xv.len()) {
                        for k in 0..meta.k_main.min(xv.len()) {
                            v += xv[j] * meta.v_mat[j][k] * xv[k];
                        }
                    }
                    v.max(0.0).sqrt()
                }
                "time" => {
                    if use_mean {
                        eval_mean_time(meta.dist, meta.aft, eta, anc1, anc2)
                    } else {
                        eval_quantile_time(meta.dist, meta.aft, 0.5, eta, anc1, anc2)
                    }
                }
                "lntime" => {
                    let tv = if use_mean {
                        eval_mean_time(meta.dist, meta.aft, eta, anc1, anc2)
                    } else {
                        eval_quantile_time(meta.dist, meta.aft, 0.5, eta, anc1, anc2)
                    };
                    if tv > 0.0 { tv.ln() } else { f64::NAN }
                }
                "surv" | "csurv" => {
                    let (_, h, _) = eval_dist(meta.dist, meta.aft, t, eta, anc1, anc2);
                    (-h.max(0.0)).exp()
                }
                "hazard" => {
                    let (lnh, _, _) = eval_dist(meta.dist, meta.aft, t, eta, anc1, anc2);
                    lnh.exp()
                }
                "csnell" => {
                    let (_, h, lns) = eval_dist(meta.dist, meta.aft, t, eta, anc1, anc2);
                    if h.is_finite() { h } else { -lns }
                }
                "mgale" => {
                    let (_, h, lns) = eval_dist(meta.dist, meta.aft, t, eta, anc1, anc2);
                    let cs = if h.is_finite() { h } else { -lns };
                    (if d { 1.0 } else { 0.0 }) - cs
                }
                "deviance" => {
                    let (_, h, lns) = eval_dist(meta.dist, meta.aft, t, eta, anc1, anc2);
                    let cs = if h.is_finite() { h } else { -lns };
                    let dv = if d { 1.0 } else { 0.0 };
                    let mg = dv - cs;
                    let term = if d && cs > 0.0 { mg + dv * (-cs.ln()) } else { mg };
                    if mg >= 0.0 {
                        (-2.0 * term).max(0.0).sqrt()
                    } else {
                        -((-2.0 * term).max(0.0).sqrt())
                    }
                }
                _ => f64::NAN,
            };
            if val.is_finite() {
                cells.push(Cell::Number(val));
            } else {
                cells.push(Cell::Missing);
                miss += 1;
            }
        }
        let _ = ds.drop_variable(&newvar);
        ds.add_variable(newvar, vtype, cells)?;
        if miss > 0 {
            println!("({miss} missing values generated)");
        }
        Ok(())
    }
}
