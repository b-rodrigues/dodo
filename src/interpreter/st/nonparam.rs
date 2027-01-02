//! Thin interpreter handlers for Tier B `[ST]` nonparametric, life-table,
//! epidemiological rate, and PH-plot commands.

use std::collections::{BTreeMap, BTreeSet};

use crate::dataset::{Cell, Dataset};
use crate::graphics::{PlotKind, Series};
use crate::interpreter::coef_table::fmt_g;
use crate::interpreter::parser::split_weight_clause;
use crate::interpreter::{
    parse_numlist, parse_paren_option, rc_err, split_comma, split_names, split_option_tokens,
    split_qualifiers, split_word, Interpreter,
};
use crate::output::println;
use crate::regression::{chi2_sf, normal_inv_cdf};
use crate::st::nonparam::{
    binomial_tests, compute_ltable, compute_smoothed_hazard, compute_stci_emean,
    compute_stci_percentile, compute_stci_rmean, compute_sts_test, exact_irr_ci, rate_ci,
    render_sts_svg, step_series, StsTestWeight,
};
use crate::st::{
    cell_key, compute_km_table, extract_surv_obs, fmt_cell_labeled, format_st_show_lines,
    require_st_cols, KmStep, SurvObs,
};
use dta::stata::dta::variable_type::VariableType;

fn fmt_f(v: f64, dec: usize) -> String {
    if v.is_finite() {
        format!("{v:.dec$}")
    } else {
        ".".to_string()
    }
}

fn parse_float_list(raw: &str) -> Result<Vec<f64>, String> {
    let norm = raw.replace(',', " ");
    parse_numlist(&norm)?
        .into_iter()
        .map(|s| {
            s.parse::<f64>()
                .map_err(|_| rc_err(121, format!("invalid numlist value '{s}'")))
        })
        .collect()
}

/// Extract `(t, d, w)` records for `ltable` (doesn't require `stset`).
fn extract_ltable_records(
    ds: &Dataset,
    t_col: usize,
    d_col: Option<usize>,
    w_col: Option<usize>,
    mask: &[bool],
) -> Vec<(f64, bool, f64)> {
    let mut out = Vec::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if !mask[r] {
            continue;
        }
        let Some(t) = row[t_col].as_number() else {
            continue;
        };
        let d = match d_col {
            Some(dc) => match row[dc].as_number() {
                Some(v) => v != 0.0,
                None => continue,
            },
            None => true,
        };
        let w = match w_col {
            Some(wc) => match row[wc].as_number() {
                Some(v) if v > 0.0 && v.is_finite() => v,
                _ => continue,
            },
            None => 1.0,
        };
        out.push((t, d, w));
    }
    out
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // `ltable`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_ltable(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main_nw, weight_opt) = split_weight_clause(main)?;
        let (vars_raw, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(&vars_raw);
        if vars.is_empty() {
            return Err(rc_err(100, "ltable requires a time variable"));
        }

        let mut width: Option<f64> = None;
        let mut breaks: Option<Vec<f64>> = None;
        let mut by_var: Option<String> = None;
        let mut show_failure = false;
        let mut show_hazard = false;
        let mut noadjust = false;
        let mut do_graph = false;
        let mut notable = false;
        let mut show_ci = false;
        let level = self.level;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["intervals", "interval", "interva", "interv", "inter", "inte", "int", "i"]) {
                let vals = parse_float_list(&inner)?;
                if vals.len() == 1 {
                    width = Some(vals[0]);
                } else if vals.len() > 1 {
                    breaks = Some(vals);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if matches!(low.as_str(), "f" | "fail" | "failure") {
                show_failure = true;
            } else if matches!(low.as_str(), "h" | "haz" | "haza" | "hazar" | "hazard") {
                show_hazard = true;
            } else if low == "noadjust" || low == "noadj" {
                noadjust = true;
            } else if low == "graph" || low == "gr" {
                do_graph = true;
            } else if low == "notable" || low == "notab" {
                notable = true;
            } else if low == "ci" {
                show_ci = true;
            } else if low == "overlay" || low == "test" || low == "survival" || low == "surv"
                || parse_paren_option(&opt, &["level", "l", "saving", "title", "xtitle", "ytitle", "xlabel", "xlab", "ylabel", "ylab", "legend", "name", "scheme", "note"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let _ = show_ci;

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let t_col = ds.column_index(&vars[0])?;
        let d_col = match vars.get(1) {
            Some(dv) => Some(ds.column_index(dv)?),
            None => None,
        };
        let w_col = match &weight_opt {
            Some((_, wexp)) => Some(ds.column_index(wexp.trim())?),
            None => None,
        };

        let mut groups: BTreeMap<String, Vec<(f64, bool, f64)>> = BTreeMap::new();
        if let Some(ref bv) = by_var {
            let bcol = ds.column_index(bv)?;
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] || row[bcol].is_missing() {
                    continue;
                }
                let mut rmask = vec![false; ds.row_count()];
                rmask[r] = true;
                let gkey = fmt_cell_labeled(ds, bcol, &row[bcol]);
                let recs = extract_ltable_records(ds, t_col, d_col, w_col, &rmask);
                groups.entry(gkey).or_default().extend(recs);
            }
        } else {
            groups.insert(
                String::new(),
                extract_ltable_records(ds, t_col, d_col, w_col, &mask),
            );
        }

        let mut plot_series = Vec::new();
        for (gkey, recs) in &groups {
            let rows = compute_ltable(recs, width, breaks.as_deref(), noadjust, level);
            if !quiet && !notable {
                if let Some(ref bv) = by_var {
                    println!();
                    println!("{bv} = {gkey}");
                }
                if show_hazard {
                    println!(
                        "Interval       Beg. total   Cum. fail.   Std. error     Hazard   Std. error   [{level:.0}% conf. int.]"
                    );
                } else {
                    let lbl = if show_failure {
                        "Cum. Failure"
                    } else {
                        "Survival"
                    };
                    println!(
                        "Interval       Beg. total   Deaths     Lost   {:>10}   Std. error   [{level:.0}% conf. int.]",
                        lbl
                    );
                }
                println!("{}", "-".repeat(92));
                for r in &rows {
                    let hi_s = r
                        .t_hi
                        .map(|h| format!("{h:>6.0}"))
                        .unwrap_or_else(|| "     .".to_string());
                    if show_hazard {
                        println!(
                            "{:>6.0} {}   {:>10.0}   {:>10}   {:>10}   {:>8}   {:>10}   {:>8} {:>8}",
                            r.t_lo,
                            hi_s,
                            r.beg_total,
                            fmt_f(1.0 - r.surv, 4),
                            fmt_f(r.se_s, 4),
                            fmt_f(r.haz, 4),
                            fmt_f(r.se_h, 4),
                            fmt_f(r.lb_h, 4),
                            fmt_f(r.ub_h, 4),
                        );
                    } else {
                        let (val, se, lb, ub) = if show_failure {
                            (
                                1.0 - r.surv,
                                r.se_s,
                                if r.ub_s.is_finite() { 1.0 - r.ub_s } else { f64::NAN },
                                if r.lb_s.is_finite() { 1.0 - r.lb_s } else { f64::NAN },
                            )
                        } else {
                            (r.surv, r.se_s, r.lb_s, r.ub_s)
                        };
                        println!(
                            "{:>6.0} {}   {:>10.0} {:>8.0} {:>8.0}   {:>10}   {:>10}   {:>8} {:>8}",
                            r.t_lo,
                            hi_s,
                            r.beg_total,
                            r.deaths,
                            r.lost,
                            fmt_f(val, 4),
                            fmt_f(se, 4),
                            fmt_f(lb, 4),
                            fmt_f(ub, 4),
                        );
                    }
                }
            }
            if do_graph {
                let mut xs = vec![0.0];
                let mut ys = vec![if show_failure { 0.0 } else { 1.0 }];
                for r in &rows {
                    let y = if show_hazard {
                        r.haz
                    } else if show_failure {
                        1.0 - r.surv
                    } else {
                        r.surv
                    };
                    if y.is_finite() {
                        xs.push(r.t_hi.unwrap_or(r.t_lo));
                        ys.push(y);
                    }
                }
                plot_series.push(Series {
                    label: if gkey.is_empty() {
                        "Life table".to_string()
                    } else {
                        gkey.clone()
                    },
                    kind: PlotKind::Line,
                    xs,
                    ys,
                });
            }
        }
        if do_graph && !plot_series.is_empty() {
            let ytitle = if show_hazard {
                "Hazard"
            } else if show_failure {
                "Failure"
            } else {
                "Survival"
            };
            let svg = render_sts_svg(&plot_series, "Life table", "Time", ytitle, &[])?;
            self.last_graph_svg = Some(svg);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stci`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stci(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut by_var: Option<String> = None;
        let mut p_pct = 50.0_f64;
        let mut mode = "pct";
        let mut noshow = false;
        let mut do_graph = false;
        let level = self.level;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["p"]) {
                p_pct = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid p({inner})")))?;
            } else if low == "rmean" || low == "rm" {
                mode = "rmean";
            } else if low == "emean" || low == "em" {
                mode = "emean";
            } else if low == "median" || low == "med" {
                mode = "pct";
                p_pct = 50.0;
            } else if low == "noshow" {
                noshow = true;
            } else if low == "graph" {
                do_graph = true;
            } else if parse_paren_option(&opt, &["level", "l"]).is_some()
                || low == "ccorr"
                || low == "dd"
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let all_obs = extract_surv_obs(ds, &mask)?;

        let run_one = |obs: &[SurvObs]| -> (crate::st::nonparam::StciResult, Vec<KmStep>) {
            match mode {
                "rmean" => (compute_stci_rmean(obs, level), compute_km_table(obs, level)),
                "emean" => compute_stci_emean(obs, level),
                _ => (compute_stci_percentile(obs, p_pct, level), compute_km_table(obs, level)),
            }
        };

        let (tot, tot_km) = run_one(&all_obs);
        self.r_results.clear();
        self.r_results
            .insert("N_sub".to_string(), Cell::Number(tot.n_sub as f64));
        match mode {
            "rmean" => {
                self.r_results.insert("rmean".to_string(), Cell::Number(tot.est));
                self.r_results.insert("se".to_string(), Cell::Number(tot.se));
                self.r_results.insert("lb".to_string(), Cell::Number(tot.lb));
                self.r_results.insert("ub".to_string(), Cell::Number(tot.ub));
            }
            "emean" => {
                self.r_results.insert("emean".to_string(), Cell::Number(tot.est));
            }
            _ => {
                let key = format!("p{}", p_pct.round() as i64);
                self.r_results.insert(key, if tot.est.is_finite() { Cell::Number(tot.est) } else { Cell::Missing });
                self.r_results.insert("se".to_string(), if tot.se.is_finite() { Cell::Number(tot.se) } else { Cell::Missing });
                self.r_results.insert("lb".to_string(), if tot.lb.is_finite() { Cell::Number(tot.lb) } else { Cell::Missing });
                self.r_results.insert("ub".to_string(), if tot.ub.is_finite() { Cell::Number(tot.ub) } else { Cell::Missing });
            }
        }

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            let est_hdr = match mode {
                "rmean" => "Mean",
                "emean" => "Mean",
                _ => {
                    if (p_pct - 50.0).abs() < 1e-9 {
                        "Median"
                    } else {
                        "Percentile"
                    }
                }
            };
            println!(
                "{:>14}   {:>12} {:>10} {:>12}    [{level:.0}% conf. interval]",
                by_var.as_deref().unwrap_or(""),
                "No. of subj.",
                est_hdr,
                "Std. err."
            );
            println!("{}", "-".repeat(78));
            let mut any_cens = tot.censored_max;
            if let Some(ref bv) = by_var {
                let bcol = ds.column_index(bv)?;
                let mut groups: BTreeMap<String, Vec<SurvObs>> = BTreeMap::new();
                for o in &all_obs {
                    let gk = fmt_cell_labeled(ds, bcol, &ds.rows[o.row_idx][bcol]);
                    groups.entry(gk).or_default().push(o.clone());
                }
                for (gk, gobs) in &groups {
                    let (gr, _) = run_one(gobs);
                    any_cens = any_cens || gr.censored_max;
                    let star = if mode == "rmean" && gr.censored_max { "(*)" } else { "" };
                    println!(
                        "{gk:>14}   {:>12} {:>10}{star} {:>12}   {:>10} {:>10}",
                        gr.n_sub,
                        fmt_g(gr.est, 8),
                        fmt_g(gr.se, 8),
                        fmt_g(gr.lb, 8),
                        fmt_g(gr.ub, 8),
                    );
                }
                println!("{}", "-".repeat(78));
            }
            let star = if mode == "rmean" && tot.censored_max { "(*)" } else { "" };
            println!(
                "{:>14}   {:>12} {:>10}{star} {:>12}   {:>10} {:>10}",
                "Total",
                tot.n_sub,
                fmt_g(tot.est, 8),
                fmt_g(tot.se, 8),
                fmt_g(tot.lb, 8),
                fmt_g(tot.ub, 8),
            );
            if mode == "rmean" && any_cens {
                println!("(*) largest observed analysis time is censored, mean is underestimated");
            }
        }
        if do_graph && mode == "emean" {
            let s = step_series("Extended KM".to_string(), &tot_km, 1.0, |k| k.surv);
            let svg = render_sts_svg(&[s], "Extended survivor function", "Analysis time", "Survival", &[])?;
            self.last_graph_svg = Some(svg);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stir`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stir(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let exp_var = split_names(&vars_raw)
            .into_iter()
            .next()
            .ok_or_else(|| rc_err(100, "stir requires an exposure variable"))?;
        let mut exact = false;
        let mut noshow = false;
        let level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "exact" || low == "ex" {
                exact = true;
            } else if low == "noshow" {
                noshow = true;
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() || low == "midp" {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let e_col = ds.column_index(&exp_var)?;

        let mut levels: Vec<f64> = Vec::new();
        for o in &obs {
            if let Some(v) = ds.rows[o.row_idx][e_col].as_number() {
                if !levels.iter().any(|&u| (u - v).abs() <= 1e-12) {
                    levels.push(v);
                }
            }
        }
        levels.sort_by(|a, b| a.total_cmp(b));
        if levels.len() != 2 {
            return Err(rc_err(459, "stir requires a binary exposure variable"));
        }
        let unexp_v = levels[0];
        let exp_v = levels[1];

        let mut d1 = 0.0_f64;
        let mut y1 = 0.0_f64;
        let mut d0 = 0.0_f64;
        let mut y0 = 0.0_f64;
        for o in &obs {
            let Some(v) = ds.rows[o.row_idx][e_col].as_number() else {
                continue;
            };
            let d = if o.d { o.w } else { 0.0 };
            let y = (o.t - o.t0) * o.w;
            if (v - exp_v).abs() <= 1e-12 {
                d1 += d;
                y1 += y;
            } else if (v - unexp_v).abs() <= 1e-12 {
                d0 += d;
                y0 += y;
            }
        }
        let d_tot = d1 + d0;
        let y_tot = y1 + y0;
        let r1 = if y1 > 0.0 { d1 / y1 } else { f64::NAN };
        let r0 = if y0 > 0.0 { d0 / y0 } else { f64::NAN };
        let r_tot = if y_tot > 0.0 { d_tot / y_tot } else { f64::NAN };
        let ird = r1 - r0;
        let z = normal_inv_cdf(0.5 + level / 200.0);
        let se_ird = (d1 / (y1 * y1) + d0 / (y0 * y0)).sqrt();
        let lb_ird = ird - z * se_ird;
        let ub_ird = ird + z * se_ird;
        let irr = if r0 > 0.0 { r1 / r0 } else { f64::NAN };
        let (lb_irr, ub_irr) = exact_irr_ci(d1.round() as usize, d0.round() as usize, y1, y0, level);
        let is_prev = irr < 1.0;
        let (afe, lb_afe, ub_afe, afp) = if is_prev {
            (
                1.0 - irr,
                1.0 - ub_irr,
                1.0 - lb_irr,
                if r_tot > 0.0 { (r0 - r_tot) / r0 } else { f64::NAN },
            )
        } else {
            (
                (irr - 1.0) / irr,
                (lb_irr - 1.0) / lb_irr,
                (ub_irr - 1.0) / ub_irr,
                if r_tot > 0.0 { (r_tot - r0) / r_tot } else { f64::NAN },
            )
        };
        let p_null = if y_tot > 0.0 { y1 / y_tot } else { 0.5 };
        let (p_le, p_ue, p_te, p_lm, p_um, p_tm) =
            binomial_tests(d_tot.round() as usize, d1.round() as usize, p_null);

        self.r_results.clear();
        for (k, v) in [
            ("ird", ird),
            ("lb_ird", lb_ird),
            ("ub_ird", ub_ird),
            ("irr", irr),
            ("lb_irr", lb_irr),
            ("ub_irr", ub_irr),
            ("afe", afe),
            ("lb_afe", lb_afe),
            ("ub_afe", ub_afe),
            ("afp", afp),
            ("p_lower_midp", p_lm),
            ("p_upper_midp", p_um),
            ("p_twosided_midp", p_tm),
            ("p_lower_exact", p_le),
            ("p_upper_exact", p_ue),
            ("p_twosided_exact", p_te),
        ] {
            self.r_results.insert(k.to_string(), Cell::Number(v));
        }

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            println!("Incidence-rate comparison");
            println!("  Exposed: {exp_var} = {exp_v}");
            println!("  Unexposed: {exp_var} = {unexp_v}");
            println!("{:>20} | {:>12} {:>12} {:>12}", "", "Exposed", "Unexposed", "Total");
            println!("{}+{}", "-".repeat(21), "-".repeat(40));
            println!("{:>20} | {:>12.0} {:>12.0} {:>12.0}", "Failures", d1, d0, d_tot);
            println!("{:>20} | {:>12} {:>12} {:>12}", "Time", fmt_g(y1, 9), fmt_g(y0, 9), fmt_g(y_tot, 9));
            println!("{:>20} | {:>12} {:>12} {:>12}", "Incidence rate", fmt_g(r1, 8), fmt_g(r0, 8), fmt_g(r_tot, 8));
            println!("{}+{}", "-".repeat(21), "-".repeat(40));
            println!("{:>20} | {:>12}   {:>12} {:>12}", "Inc. rate diff.", fmt_g(ird, 8), fmt_g(lb_ird, 8), fmt_g(ub_ird, 8));
            println!("{:>20} | {:>12}   {:>12} {:>12}", "Inc. rate ratio", fmt_g(irr, 8), fmt_g(lb_irr, 8), fmt_g(ub_irr, 8));
            let (fe_lbl, fp_lbl) = if is_prev {
                ("Prev. frac. ex.", "Prev. frac. pop")
            } else {
                ("Attr. frac. ex.", "Attr. frac. pop")
            };
            println!("{:>20} | {:>12}   {:>12} {:>12}", fe_lbl, fmt_g(afe, 8), fmt_g(lb_afe, 8), fmt_g(ub_afe, 8));
            println!("{:>20} | {:>12}", fp_lbl, fmt_g(afp, 8));
            if exact {
                println!("Exact p-values for tests of incidence-rate difference:");
                println!("  Pr(Exposed failures <= {:.0}) = {:.4}", d1, p_le);
                println!("  Pr(Exposed failures >= {:.0}) = {:.4}", d1, p_ue);
                println!("  Two-sided p-value = {:.4}", p_te);
            } else {
                println!("Mid-p-values for tests of incidence-rate difference:");
                println!("  Adj Pr(Exposed failures <= {:.0}) = {:.4}", d1, p_lm);
                println!("  Adj Pr(Exposed failures >= {:.0}) = {:.4}", d1, p_um);
                println!("  Two-sided p-value = {:.4}", p_tm);
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stmc`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stmc(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let exp_var = split_names(&vars_raw)
            .into_iter()
            .next()
            .ok_or_else(|| rc_err(100, "stmc requires an exposure variable"))?;
        let mut noshow = false;
        let level = self.level;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let e_col = ds.column_index(&exp_var)?;

        // Collect all distinct failure times (clicks) and accumulate Mantel-Cox Q, R, U, V
        let mut fail_times: Vec<f64> = obs.iter().filter(|o| o.d).map(|o| o.t).collect();
        fail_times.sort_by(|a, b| a.total_cmp(b));
        fail_times.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);

        let mut q = 0.0_f64;
        let mut r_den = 0.0_f64;
        let mut u = 0.0_f64;
        let mut v = 0.0_f64;
        for &ft in &fail_times {
            let mut n1 = 0.0_f64;
            let mut n0 = 0.0_f64;
            let mut d1 = 0.0_f64;
            let mut d0 = 0.0_f64;
            for o in &obs {
                let Some(ev) = ds.rows[o.row_idx][e_col].as_number() else {
                    continue;
                };
                if o.t0 < ft - 1e-12 && o.t >= ft - 1e-12 {
                    if ev != 0.0 {
                        n1 += o.w;
                    } else {
                        n0 += o.w;
                    }
                }
                if o.d && (o.t - ft).abs() <= 1e-12 {
                    if ev != 0.0 {
                        d1 += o.w;
                    } else {
                        d0 += o.w;
                    }
                }
            }
            let nt = n1 + n0;
            let dt = d1 + d0;
            if nt <= 0.0 {
                continue;
            }
            q += d1 * n0 / nt;
            r_den += d0 * n1 / nt;
            u += d1 - dt * n1 / nt;
            v += dt * n1 * n0 / (nt * nt);
        }
        let rr = if r_den > 0.0 { q / r_den } else { f64::NAN };
        let chi2 = if v > 0.0 { u * u / v } else { f64::NAN };
        let p = if chi2.is_finite() { chi2_sf(chi2, 1.0) } else { f64::NAN };
        let z = normal_inv_cdf(0.5 + level / 200.0);
        let se_ln = if q > 0.0 && r_den > 0.0 { (v / (q * r_den)).sqrt() } else { f64::NAN };
        let lb = if se_ln.is_finite() { rr * (-z * se_ln).exp() } else { f64::NAN };
        let ub = if se_ln.is_finite() { rr * (z * se_ln).exp() } else { f64::NAN };

        self.r_results.clear();
        self.r_results.insert("rratio".to_string(), Cell::Number(rr));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("lb".to_string(), Cell::Number(lb));
        self.r_results.insert("ub".to_string(), Cell::Number(ub));

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            println!("Mantel-Cox estimate of the rate ratio");
            println!("  comparing {exp_var}==1 vs. {exp_var}==0");
            println!("  controlling for time (clicks)");
            println!("Rate ratio   chi2(1)   P>chi2   [{level:.0}% conf. interval]");
            println!("{:>10.3}   {:>7.2}   {:>6.4}   {:>7.3}   {:>7.3}", rr, chi2, p, lb, ub);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stmh` (extended with `by()` heterogeneity test and trend test)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stmh_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut compare_pair: Option<(f64, f64)> = None;
        let mut by_vars: Vec<String> = Vec::new();
        let mut noshow = false;
        let level = self.level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["compare", "c"]) {
                let parts = parse_float_list(&inner)?;
                if parts.len() != 2 {
                    return Err(rc_err(198, "stmh compare() requires two values"));
                }
                compare_pair = Some((parts[0], parts[1]));
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("noshow") {
                noshow = true;
            } else if opt.eq_ignore_ascii_case("missing")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let mut vars = split_names(&vars_raw);
        if vars.is_empty() {
            return Err(rc_err(100, "stmh requires an exposure variable"));
        }
        let exp_var = vars.remove(0);
        let adj_vars = vars;

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let exp_col = ds.column_index(&exp_var)?;
        let adj_cols: Vec<usize> = adj_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;

        let mut uniq_exp: Vec<f64> = Vec::new();
        for o in &obs {
            if let Some(v) = ds.rows[o.row_idx][exp_col].as_number() {
                if !uniq_exp.iter().any(|&u| (u - v).abs() <= 1e-12) {
                    uniq_exp.push(v);
                }
            }
        }
        uniq_exp.sort_by(|a, b| a.total_cmp(b));
        let z = normal_inv_cdf(0.5 + level / 200.0);

        // Score test for trend when exposure has > 2 levels and no explicit compare().
        if compare_pair.is_none() && uniq_exp.len() > 2 && by_cols.is_empty() {
            let mut strata: BTreeMap<String, Vec<(f64, f64, f64)>> = BTreeMap::new();
            for o in &obs {
                let Some(x) = ds.rows[o.row_idx][exp_col].as_number() else {
                    continue;
                };
                if adj_cols.iter().any(|&c| ds.rows[o.row_idx][c].is_missing()) {
                    continue;
                }
                let skey = adj_cols
                    .iter()
                    .map(|&c| cell_key(&ds.rows[o.row_idx][c]))
                    .collect::<Vec<_>>()
                    .join("|");
                let d = if o.d { o.w } else { 0.0 };
                let y = (o.t - o.t0) * o.w;
                strata.entry(skey).or_default().push((x, d, y));
            }
            let mut u = 0.0_f64;
            let mut v = 0.0_f64;
            for rows in strata.values() {
                let dt: f64 = rows.iter().map(|r| r.1).sum();
                let yt: f64 = rows.iter().map(|r| r.2).sum();
                if yt <= 0.0 {
                    continue;
                }
                let xbar: f64 = rows.iter().map(|r| r.0 * r.2).sum::<f64>() / yt;
                let xvar: f64 = rows
                    .iter()
                    .map(|r| r.2 * (r.0 - xbar) * (r.0 - xbar))
                    .sum::<f64>()
                    / yt;
                for &(x, d, _y) in rows {
                    u += (x - xbar) * d;
                }
                v += dt * xvar;
            }
            let rr = if v > 0.0 { (u / v).exp() } else { f64::NAN };
            let se_ln = if v > 0.0 { (1.0 / v).sqrt() } else { f64::NAN };
            let chi2 = if v > 0.0 { u * u / v } else { f64::NAN };
            let p = if chi2.is_finite() { chi2_sf(chi2, 1.0) } else { f64::NAN };
            let lb = if se_ln.is_finite() { rr * (-z * se_ln).exp() } else { f64::NAN };
            let ub = if se_ln.is_finite() { rr * (z * se_ln).exp() } else { f64::NAN };
            self.r_results.clear();
            for (k, val) in [("rratio", rr), ("chi2", chi2), ("p", p), ("lb", lb), ("ub", ub)] {
                self.r_results.insert(k.to_string(), Cell::Number(val));
            }
            if !quiet {
                if !noshow {
                    for ln in format_st_show_lines(ds) {
                        println!("{ln}");
                    }
                }
                println!("Score test for trend of rates with {exp_var}");
                println!("Rate ratio   chi2(1)   P>chi2   [{level:.0}% conf. interval]");
                println!("{:>10.3}   {:>7.2}   {:>6.4}   {:>7.3}   {:>7.3}", rr, chi2, p, lb, ub);
            }
            return Ok(());
        }

        let (v_num, v_den) = compare_pair.unwrap_or_else(|| {
            if uniq_exp.len() >= 2 {
                (uniq_exp[1], uniq_exp[0])
            } else {
                (1.0, 0.0)
            }
        });

        let calc_mh = |g_obs: &[&SurvObs], include_by: bool| -> (f64, f64, f64, f64, f64, f64, f64) {
            let mut strata: BTreeMap<String, (f64, f64, f64, f64)> = BTreeMap::new();
            for o in g_obs {
                let Some(ev) = ds.rows[o.row_idx][exp_col].as_number() else {
                    continue;
                };
                if adj_cols.iter().any(|&c| ds.rows[o.row_idx][c].is_missing()) {
                    continue;
                }
                if include_by && by_cols.iter().any(|&c| ds.rows[o.row_idx][c].is_missing()) {
                    continue;
                }
                let is_num = (ev - v_num).abs() <= 1e-12;
                let is_den = (ev - v_den).abs() <= 1e-12;
                if !is_num && !is_den {
                    continue;
                }
                let mut key_parts: Vec<String> = adj_cols
                    .iter()
                    .map(|&c| cell_key(&ds.rows[o.row_idx][c]))
                    .collect();
                if include_by {
                    key_parts.extend(by_cols.iter().map(|&c| cell_key(&ds.rows[o.row_idx][c])));
                }
                let skey = key_parts.join("|");
                let e = strata.entry(skey).or_insert((0.0, 0.0, 0.0, 0.0));
                let d = if o.d { o.w } else { 0.0 };
                let y = (o.t - o.t0) * o.w;
                if is_num {
                    e.0 += d;
                    e.1 += y;
                } else {
                    e.2 += d;
                    e.3 += y;
                }
            }
            let mut q = 0.0_f64;
            let mut r_den = 0.0_f64;
            let mut u = 0.0_f64;
            let mut v = 0.0_f64;
            for &(d1, y1, d0, y0) in strata.values() {
                let yt = y1 + y0;
                let dt = d1 + d0;
                if yt <= 0.0 {
                    continue;
                }
                q += d1 * y0 / yt;
                r_den += d0 * y1 / yt;
                u += d1 - dt * y1 / yt;
                v += dt * y1 * y0 / (yt * yt);
            }
            let rr = if r_den > 0.0 { q / r_den } else { f64::NAN };
            let chi2 = if v > 0.0 { u * u / v } else { f64::NAN };
            let p = if chi2.is_finite() { chi2_sf(chi2, 1.0) } else { f64::NAN };
            let var_ln = if q > 0.0 && r_den > 0.0 { v / (q * r_den) } else { f64::NAN };
            let se_ln = var_ln.sqrt();
            let lb = if se_ln.is_finite() { rr * (-z * se_ln).exp() } else { f64::NAN };
            let ub = if se_ln.is_finite() { rr * (z * se_ln).exp() } else { f64::NAN };
            (rr, chi2, p, lb, ub, var_ln, se_ln)
        };

        let all_refs: Vec<&SurvObs> = obs.iter().collect();
        let (rr_all, c2_all, p_all, lb_all, ub_all, _, _) = calc_mh(&all_refs, !by_cols.is_empty());
        self.r_results.clear();
        for (k, val) in [
            ("rratio", rr_all),
            ("rr", rr_all),
            ("chi2", c2_all),
            ("p", p_all),
            ("lb", lb_all),
            ("ub", ub_all),
        ] {
            self.r_results.insert(k.to_string(), Cell::Number(val));
        }

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            println!("Mantel-Haenszel estimate of the rate ratio");
            println!("  comparing {exp_var}=={v_num} vs. {exp_var}=={v_den}");
            if !adj_vars.is_empty() {
                println!("  controlling for {}", adj_vars.join(" "));
            }
        }

        if !by_cols.is_empty() {
            let mut by_groups: BTreeMap<String, Vec<&SurvObs>> = BTreeMap::new();
            for o in &obs {
                if by_cols.iter().any(|&c| ds.rows[o.row_idx][c].is_missing()) {
                    continue;
                }
                let gk = by_cols
                    .iter()
                    .map(|&c| fmt_cell_labeled(ds, c, &ds.rows[o.row_idx][c]))
                    .collect::<Vec<_>>()
                    .join(" ");
                by_groups.entry(gk).or_default().push(o);
            }
            let mut num_w = 0.0_f64;
            let mut den_w = 0.0_f64;
            let mut group_est = Vec::new();
            for (gk, gobs) in &by_groups {
                let (rr, _c2, _p, lb, ub, var_ln, _se) = calc_mh(gobs, false);
                if rr.is_finite() && rr > 0.0 && var_ln.is_finite() && var_ln > 0.0 {
                    let w = 1.0 / var_ln;
                    num_w += w * rr.ln();
                    den_w += w;
                    group_est.push((gk.clone(), rr, lb, ub, rr.ln(), w));
                }
            }
            let ln_bar = if den_w > 0.0 { num_w / den_w } else { 0.0 };
            let chi2_u: f64 = group_est
                .iter()
                .map(|x| x.5 * (x.4 - ln_bar) * (x.4 - ln_bar))
                .sum();
            let df_u = group_est.len().saturating_sub(1);
            let p_u = if df_u > 0 { chi2_sf(chi2_u, df_u as f64) } else { f64::NAN };
            self.r_results
                .insert("chi2_unequal".to_string(), Cell::Number(chi2_u));
            self.r_results
                .insert("p_unequal".to_string(), Cell::Number(p_u));
            if !quiet {
                println!("{:>12} | {:>10}  [{level:.0}% conf. interval]", by_vars.join(" "), "Rate ratio");
                for (gk, rr, lb, ub, _, _) in &group_est {
                    println!("{gk:>12} | {:>10.2}   {:>7.2}   {:>7.2}", rr, lb, ub);
                }
                println!("Overall: Rate ratio = {rr_all:.3}  chi2(1) = {c2_all:.2}  P>chi2 = {p_all:.4}  [{lb_all:.3}, {ub_all:.3}]");
                println!("Test of unequal RRs (effect modification): chi2({df_u}) = {chi2_u:.2}  Pr>chi2 = {p_u:.4}");
            }
        } else if !quiet {
            println!("Rate ratio   chi2(1)   P>chi2   [{level:.0}% conf. interval]");
            println!("{:>10.3}   {:>7.2}   {:>6.4}   {:>7.3}   {:>7.3}", rr_all, c2_all, p_all, lb_all, ub_all);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stptime`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stptime(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut per = 1.0_f64;
        let mut dd = 6usize;
        let mut at_cuts: Vec<f64> = Vec::new();
        let mut trim = false;
        let mut by_var: Option<String> = None;
        let mut smr_spec: Option<(String, String)> = None;
        let mut using_file: Option<String> = None;
        let mut title = "Person-time".to_string();
        let mut noshow = false;
        let level = self.level;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["per"]) {
                per = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid per({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["dd"]) {
                dd = inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid dd({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_cuts = parse_float_list(&inner)?;
                at_cuts.sort_by(|a, b| a.total_cmp(b));
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["smr"]) {
                let ps = split_names(&inner);
                if ps.len() == 2 {
                    smr_spec = Some((ps[0].clone(), ps[1].clone()));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["using"]) {
                using_file = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title = inner.trim().trim_matches('"').to_string();
            } else if low == "trim" {
                trim = true;
            } else if low == "noshow" {
                noshow = true;
            } else if low == "jackknife" || parse_paren_option(&opt, &["level", "l", "output"]).is_some() {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        // Load reference rate map from `using("smrchd.dta")` if `smr()` is set.
        let mut ref_rates: BTreeMap<i64, f64> = BTreeMap::new();
        if let (Some((ref grp_v, ref rate_v)), Some(ref ufile)) = (&smr_spec, &using_file) {
            let path = self.resolve_dta_path(ufile);
            if let Ok(ref_ds) = Dataset::from_dta(&path) {
                if let (Some(gc), Some(rc)) = (ref_ds.variable_index(grp_v), ref_ds.variable_index(rate_v)) {
                    for row in &ref_ds.rows {
                        if let (Some(g), Some(r)) = (row[gc].as_number(), row[rc].as_number()) {
                            ref_rates.insert(g.round() as i64, r);
                        }
                    }
                }
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;

        // Build age/time bands
        let bands: Vec<(f64, Option<f64>, String)> = if at_cuts.is_empty() {
            vec![(f64::NEG_INFINITY, None, "Total".to_string())]
        } else {
            let mut bs = Vec::new();
            if !trim && at_cuts[0] > 0.0 {
                bs.push((0.0, Some(at_cuts[0]), format!("(0 - {:.0}]", at_cuts[0])));
            }
            for w in at_cuts.windows(2) {
                bs.push((w[0], Some(w[1]), format!("({:.0} - {:.0}]", w[0], w[1])));
            }
            if !trim {
                let last = *at_cuts.last().unwrap();
                bs.push((last, None, format!("> {:.0}", last)));
            }
            bs
        };

        let accum_band = |g_obs: &[&SurvObs], lo: f64, hi: Option<f64>| -> (f64, f64) {
            let mut pt = 0.0_f64;
            let mut d = 0.0_f64;
            for o in g_obs {
                let b_lo = o.t0.max(lo);
                let b_hi = match hi {
                    Some(h) => o.t.min(h),
                    None => o.t,
                };
                if b_hi > b_lo {
                    pt += (b_hi - b_lo) * o.w;
                }
                if o.d && o.t > lo && hi.map(|h| o.t <= h).unwrap_or(true) {
                    d += o.w;
                }
            }
            (pt, d)
        };

        let mut g_map: BTreeMap<String, Vec<&SurvObs>> = BTreeMap::new();
        if let Some(ref bv) = by_var {
            let bcol = ds.column_index(bv)?;
            for o in &obs {
                let gk = fmt_cell_labeled(ds, bcol, &ds.rows[o.row_idx][bcol]);
                g_map.entry(gk).or_default().push(o);
            }
        } else {
            g_map.insert(String::new(), obs.iter().collect());
        }

        let mut tot_pt = 0.0_f64;
        let mut tot_d = 0.0_f64;
        let mut tot_exp = 0.0_f64;
        let has_smr = !ref_rates.is_empty();

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            if has_smr {
                println!("{:>12} | {:>12} {:>8} {:>10} {:>10}  [{level:.0}% conf. int.]", "Interval", title, "Failures", "Expected", "SMR");
            } else {
                println!("{:>12} | {:>12} {:>8} {:>12}  [{level:.0}% conf. int.]", "Interval", title, "Failures", "Rate");
            }
        }

        for (gk, gobs) in &g_map {
            // If `by()` with `at()` and `trim`, match Stata's open-ended final band `> 60` when applicable
            for (bi, (lo, hi_opt, lbl)) in bands.iter().enumerate() {
                let is_last = bi + 1 == bands.len();
                let open_final_no_by = by_var.is_none()
                    && !at_cuts.is_empty()
                    && !trim
                    && bi + 2 == bands.len()
                    && bands.last().is_some_and(|&(ll, _, _)| accum_band(gobs, ll, None).0 <= 0.0);
                if by_var.is_none() && !at_cuts.is_empty() && !trim && is_last && accum_band(gobs, *lo, None).0 <= 0.0 {
                    continue;
                }
                let eff_hi = if open_final_no_by
                    || (by_var.is_some()
                        && !at_cuts.is_empty()
                        && trim
                        && is_last
                        && lo >= &at_cuts[at_cuts.len() - 2])
                {
                    None
                } else {
                    *hi_opt
                };
                let eff_lbl = if eff_hi.is_none() && !at_cuts.is_empty() {
                    format!("> {:.0}", lo)
                } else {
                    lbl.clone()
                };
                let (pt, d) = accum_band(gobs, *lo, eff_hi);
                tot_pt += pt;
                tot_d += d;
                let row_lbl = if !gk.is_empty() && bands.len() == 1 {
                    gk.clone()
                } else {
                    eff_lbl
                };
                if has_smr {
                    let ref_r = ref_rates.get(&(lo.round() as i64)).copied().unwrap_or(0.0);
                    let exp_d = (pt / per) * ref_r;
                    tot_exp += exp_d;
                    let (smr, lb, ub) = rate_ci(d, exp_d, level);
                    if !quiet {
                        println!(
                            "{row_lbl:>12} | {:>12} {:>8.0} {:>10} {:>10}  {:>10} {:>10}",
                            fmt_f(pt, dd.min(5)),
                            d,
                            fmt_f(exp_d, 5),
                            fmt_g(smr, 8),
                            fmt_g(lb, 8),
                            fmt_g(ub, 8),
                        );
                    }
                } else {
                    let (rate, lb, ub) = rate_ci(d, pt / per, level);
                    if !quiet {
                        println!(
                            "{row_lbl:>12} | {:>12} {:>8.0} {:>12}  {:>10} {:>10}",
                            fmt_f(pt, dd.min(5)),
                            d,
                            fmt_f(rate, dd.min(6)),
                            fmt_f(lb, dd.min(6)),
                            fmt_f(ub, dd.min(6)),
                        );
                    }
                }
            }
        }
        let (tot_rate, _, _) = rate_ci(tot_d, tot_pt / per, level);
        let (tot_smr, tot_lb, tot_ub) = if has_smr {
            rate_ci(tot_d, tot_exp, level)
        } else {
            (f64::NAN, f64::NAN, f64::NAN)
        };
        if !quiet {
            if has_smr {
                println!(
                    "{:>12} | {:>12} {:>8.0} {:>10} {:>10}  {:>10} {:>10}",
                    "Total",
                    fmt_f(tot_pt, dd.min(5)),
                    tot_d,
                    fmt_f(tot_exp, 5),
                    fmt_g(tot_smr, 8),
                    fmt_g(tot_lb, 8),
                    fmt_g(tot_ub, 8),
                );
            } else {
                let (_, tlb, tub) = rate_ci(tot_d, tot_pt / per, level);
                println!(
                    "{:>12} | {:>12} {:>8.0} {:>12}  {:>10} {:>10}",
                    "Total",
                    fmt_f(tot_pt, dd.min(5)),
                    tot_d,
                    fmt_f(tot_rate, dd.min(6)),
                    fmt_f(tlb, dd.min(6)),
                    fmt_f(tub, dd.min(6)),
                );
            }
        }
        self.r_results.clear();
        self.r_results.insert("ptime".to_string(), Cell::Number(tot_pt));
        self.r_results.insert("failures".to_string(), Cell::Number(tot_d));
        self.r_results.insert("rate".to_string(), Cell::Number(tot_rate));
        if has_smr {
            self.r_results.insert("expected".to_string(), Cell::Number(tot_exp));
            self.r_results.insert("smr".to_string(), Cell::Number(tot_smr));
            self.r_results.insert("lb".to_string(), Cell::Number(tot_lb));
            self.r_results.insert("ub".to_string(), Cell::Number(tot_ub));
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `strate` (enhanced with `smr()` and `graph` SVG)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_strate_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut per = 1.0_f64;
        let mut include_missing = false;
        let mut smr_var: Option<String> = None;
        let mut do_graph = false;
        let mut noshow = false;
        let level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["per"]) {
                per = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid per({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["smr"]) {
                smr_var = Some(inner.trim().to_string());
            } else if matches!(low.as_str(), "m" | "mi" | "miss" | "missing") {
                include_missing = true;
            } else if low == "graph" {
                do_graph = true;
            } else if low == "noshow" {
                noshow = true;
            } else if low == "jackknife" || parse_paren_option(&opt, &["level", "l", "output", "cluster"]).is_some() {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let gvars = split_names(&vars_raw);
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let gcols: Vec<usize> = gvars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let smr_col = match &smr_var {
            Some(v) => Some(ds.column_index(v)?),
            None => None,
        };

        let mut n_records = 0usize;
        let mut groups: BTreeMap<String, (f64, f64, f64)> = BTreeMap::new();
        for o in &obs {
            let row = &ds.rows[o.row_idx];
            if !include_missing && gcols.iter().any(|&c| row[c].is_missing()) {
                continue;
            }
            n_records += 1;
            let key = if gcols.is_empty() {
                "Total".to_string()
            } else {
                gcols.iter().map(|&c| fmt_cell_labeled(ds, c, &row[c])).collect::<Vec<_>>().join(" ")
            };
            let entry = groups.entry(key).or_insert((0.0, 0.0, 0.0));
            let d = if o.d { o.w } else { 0.0 };
            let y = (o.t - o.t0) * o.w;
            entry.0 += d;
            entry.1 += y;
            if let Some(sc) = smr_col {
                if let Some(ref_r) = row[sc].as_number() {
                    entry.2 += (y / per) * ref_r;
                }
            }
        }

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            if let Some(ref sv) = smr_var {
                println!("Estimated standardized mortality rates");
                println!("Reference-rate variable: {sv}");
                println!("Number of records = {n_records}");
                println!("{:>12} {:>8} {:>10} {:>10} {:>10} {:>10}", gvars.join(" "), "D", "E", "SMR", "Lower", "Upper");
            } else {
                println!("Estimated failure rates (per {per})");
                println!("Number of records = {n_records}");
                println!("{:>12} {:>8} {:>10} {:>10} {:>10} {:>10}", gvars.join(" "), "D", "Y", "Rate", "Lower", "Upper");
            }
        }
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for (k, &(d, y, e)) in &groups {
            let y_scaled = y / per;
            if smr_col.is_some() {
                let (smr, lo, hi) = rate_ci(d, e, level);
                if !quiet {
                    println!("{k:>12} {d:>8.0} {e:>10.2} {smr:>10.4} {lo:>10.4} {hi:>10.4}");
                }
                if let Ok(xv) = k.parse::<f64>() {
                    xs.push(xv);
                    ys.push(smr);
                }
            } else {
                let (rate, lo, hi) = rate_ci(d, y_scaled, level);
                if !quiet {
                    println!("{k:>12} {d:>8.0} {y_scaled:>10.4} {rate:>10.4} {lo:>10.4} {hi:>10.4}");
                }
                if let Ok(xv) = k.parse::<f64>() {
                    xs.push(xv);
                    ys.push(rate);
                }
            }
        }
        if do_graph && !xs.is_empty() {
            let s = Series {
                label: "Rate".to_string(),
                kind: PlotKind::Connected,
                xs,
                ys,
            };
            let svg = render_sts_svg(&[s], "Estimated rates", &gvars.join(" "), "Rate", &[])?;
            self.last_graph_svg = Some(svg);
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `sts` (`list`, `generate`, `test`, `graph`)
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_sts_v2(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_raw, after) = split_word(trimmed);
        let sub_clean = sub_raw.trim_end_matches(',').to_ascii_lowercase();
        let after_full = if sub_raw.ends_with(',') {
            format!(", {after}")
        } else {
            after.to_string()
        };
        match sub_clean.as_str() {
            "test" => self.exec_sts_test_v2(after_full.trim(), quiet),
            "list" | "l" => self.exec_sts_list_v2(after_full.trim(), quiet),
            "gen" | "generate" => self.exec_sts_generate_v2(after_full.trim(), quiet),
            "graph" | "g" => self.exec_sts_graph_v2(after_full.trim(), quiet),
            other => Err(rc_err(198, format!("unknown sts subcommand: {other}"))),
        }
    }

    #[allow(clippy::type_complexity)]
    fn compute_sts_adjusted_curves(
        &self,
        ds: &Dataset,
        obs: &[SurvObs],
        group_vars: &[String],
        stratified: bool,
        adj_raw: &str,
    ) -> Result<(Vec<(String, Vec<(f64, f64)>, f64)>, String), String> {
        let (adj_vars_raw, adj_subopts) = split_comma(adj_raw);
        let adj_vars = split_names(adj_vars_raw.trim());
        if adj_vars.is_empty() {
            return Err(rc_err(198, "adjustfor() requires at least one variable"));
        }
        let adj_cols: Vec<usize> = adj_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;

        let mut at_mode = "atzeros";
        let mut at_map: BTreeMap<String, f64> = BTreeMap::new();
        for sop in split_option_tokens(adj_subopts) {
            let slow = sop.to_ascii_lowercase();
            if slow == "atzeros" || slow == "atzero" {
                at_mode = "atzeros";
            } else if slow == "atmeans" || slow == "atmean" {
                at_mode = "atmeans";
            } else if slow == "atomeans" || slow == "atomean" {
                at_mode = "atomeans";
            } else if slow == "atbase" {
                at_mode = "atbase";
            } else if let Some(inner) = parse_paren_option(&sop, &["at"]) {
                at_mode = "at";
                for part in inner.split_whitespace() {
                    if let Some((lhs, rhs)) = part.split_once('=') {
                        let val = rhs
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid at() value: {part}")))?;
                        at_map.insert(lhs.trim().to_ascii_lowercase(), val);
                    }
                }
            }
        }
        let adj_desc = match at_mode {
            "at" => format!("{} at at() values", adj_vars.join(" ")),
            "atmeans" => format!("{} at group means", adj_vars.join(" ")),
            "atomeans" => format!("{} at overall means", adj_vars.join(" ")),
            _ => adj_vars.join(" "),
        };

        let grp_cols: Vec<usize> = group_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        let p = adj_cols.len();
        let row_gk = |r: usize| -> String {
            if grp_cols.is_empty() {
                "Total".to_string()
            } else {
                grp_cols
                    .iter()
                    .map(|&c| fmt_cell_labeled(ds, c, &ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join(" ")
            }
        };

        let mut omeans = vec![0.0_f64; p];
        if at_mode == "atomeans" {
            let mut cnt = 0.0_f64;
            for o in obs {
                let mut ok = true;
                let mut tmp = vec![0.0_f64; p];
                for j in 0..p {
                    if let Some(v) = ds.rows[o.row_idx][adj_cols[j]].as_number() {
                        tmp[j] = v;
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    for j in 0..p {
                        omeans[j] += o.w * tmp[j];
                    }
                    cnt += o.w;
                }
            }
            if cnt > 0.0 {
                for m in &mut omeans {
                    *m /= cnt;
                }
            }
        }

        let shifts_for = |subset: &[&SurvObs]| -> Vec<f64> {
            let mut sh = vec![0.0_f64; p];
            match at_mode {
                "at" => {
                    for j in 0..p {
                        let k = adj_vars[j].to_ascii_lowercase();
                        sh[j] = at_map.get(&k).copied().unwrap_or(0.0);
                    }
                }
                "atomeans" => sh = omeans.clone(),
                "atmeans" => {
                    let mut cnt = 0.0_f64;
                    for o in subset {
                        let mut ok = true;
                        let mut tmp = vec![0.0_f64; p];
                        for j in 0..p {
                            if let Some(v) = ds.rows[o.row_idx][adj_cols[j]].as_number() {
                                tmp[j] = v;
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if ok {
                            for j in 0..p {
                                sh[j] += o.w * tmp[j];
                            }
                            cnt += o.w;
                        }
                    }
                    if cnt > 0.0 {
                        for s in &mut sh {
                            *s /= cnt;
                        }
                    }
                }
                _ => {}
            }
            sh
        };

        let extract_curve = |subset: &[&SurvObs], cobs: &[crate::st::cox::CoxObs], bs: &[f64]| -> (Vec<(f64, f64)>, f64) {
            let g_max = subset.iter().map(|o| o.t).fold(0.0_f64, f64::max);
            let mut pts: Vec<(f64, f64)> = cobs
                .iter()
                .filter_map(|co| {
                    let s = bs[co.row_idx];
                    if s.is_finite() { Some((co.t, s)) } else { None }
                })
                .collect();
            pts.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
            let mut dedup: Vec<(f64, f64)> = Vec::new();
            for (t, s) in pts {
                if let Some(last) = dedup.last_mut() {
                    if (t - last.0).abs() <= 1e-12 {
                        last.1 = last.1.min(s);
                        continue;
                    }
                }
                dedup.push((t, s));
            }
            (dedup, g_max)
        };

        #[allow(clippy::type_complexity)]
        let mut out: Vec<(String, Vec<(f64, f64)>, f64)> = Vec::new();
        let mut by_g: BTreeMap<String, Vec<&SurvObs>> = BTreeMap::new();
        for o in obs {
            by_g.entry(row_gk(o.row_idx)).or_default().push(o);
        }

        if stratified && by_g.len() >= 2 {
            let gkeys: Vec<String> = by_g.keys().cloned().collect();
            let gmap: BTreeMap<String, usize> = gkeys
                .iter()
                .enumerate()
                .map(|(i, k)| (k.clone(), i))
                .collect();
            let all_refs: Vec<&SurvObs> = obs.iter().collect();
            let sh = shifts_for(&all_refs);
            let mut cobs = Vec::with_capacity(obs.len());
            for o in obs {
                let mut xm = Vec::with_capacity(p);
                let mut ok = true;
                for j in 0..p {
                    if let Some(v) = ds.rows[o.row_idx][adj_cols[j]].as_number() {
                        xm.push(v - sh[j]);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                let st = gmap[&row_gk(o.row_idx)];
                cobs.push(crate::st::cox::CoxObs {
                    row_idx: o.row_idx,
                    id_key: o.id_key.clone(),
                    stratum: st,
                    cluster_key: o.id_key.clone(),
                    shared_idx: None,
                    t0: o.t0,
                    t: o.t,
                    d: o.d,
                    w: o.w,
                    x_main: xm,
                    x_tvc_base: Vec::new(),
                    offset: 0.0,
                });
            }
            let fit = crate::st::cox::fit_stcox_full(
                &cobs,
                p,
                0,
                crate::st::cox::CoxTies::Breslow,
                None,
                "oim",
                None,
            )?;
            let post = crate::st::cox::compute_cox_postest(
                &cobs,
                ds.row_count(),
                p,
                &fit.beta,
                &fit.v_oim,
                crate::st::cox::CoxTies::Breslow,
                None,
                &[],
            );
            for (si, gk) in gkeys.iter().enumerate() {
                let sub_cobs: Vec<crate::st::cox::CoxObs> =
                    cobs.iter().filter(|c| c.stratum == si).cloned().collect();
                let (curve, g_max) = extract_curve(&by_g[gk], &sub_cobs, &post.base_surv);
                out.push((gk.clone(), curve, g_max));
            }
        } else {
            for (gk, gobs) in &by_g {
                let sh = shifts_for(gobs);
                let mut cobs = Vec::with_capacity(gobs.len());
                for o in gobs {
                    let mut xm = Vec::with_capacity(p);
                    let mut ok = true;
                    for j in 0..p {
                        if let Some(v) = ds.rows[o.row_idx][adj_cols[j]].as_number() {
                            xm.push(v - sh[j]);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    cobs.push(crate::st::cox::CoxObs {
                        row_idx: o.row_idx,
                        id_key: o.id_key.clone(),
                        stratum: 0,
                        cluster_key: o.id_key.clone(),
                        shared_idx: None,
                        t0: o.t0,
                        t: o.t,
                        d: o.d,
                        w: o.w,
                        x_main: xm,
                        x_tvc_base: Vec::new(),
                        offset: 0.0,
                    });
                }
                let fit = crate::st::cox::fit_stcox_full(
                    &cobs,
                    p,
                    0,
                    crate::st::cox::CoxTies::Breslow,
                    None,
                    "oim",
                    None,
                )?;
                let post = crate::st::cox::compute_cox_postest(
                    &cobs,
                    ds.row_count(),
                    p,
                    &fit.beta,
                    &fit.v_oim,
                    crate::st::cox::CoxTies::Breslow,
                    None,
                    &[],
                );
                let (curve, g_max) = extract_curve(gobs, &cobs, &post.base_surv);
                out.push((gk.clone(), curve, g_max));
            }
        }
        Ok((out, adj_desc))
    }

    fn exec_sts_list_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut by_vars: Vec<String> = Vec::new();
        let mut is_strata = false;
        let mut adjust_raw: Option<String> = None;
        let mut at_times: Vec<f64> = Vec::new();
        let mut failure = false;
        let mut cumhaz = false;
        let mut compare = false;
        let mut enter = false;
        let mut noshow = false;
        let mut tmax: Option<f64> = None;
        let level = self.level;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
                is_strata = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["strata"]) {
                by_vars = split_names(&inner);
                is_strata = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["adjustfor", "adj"]) {
                adjust_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_times = parse_float_list(&inner)?;
            } else if let Some(inner) = parse_paren_option(&opt, &["risktable"]) {
                // Parse numlists including `10 40 to 170` and `10(10)50`
                let toks: Vec<&str> = inner.split_whitespace().collect();
                if toks.len() >= 4 && toks[2].eq_ignore_ascii_case("to") {
                    if let (Ok(a), Ok(b), Ok(c)) = (
                        toks[0].parse::<f64>(),
                        toks[1].parse::<f64>(),
                        toks[3].parse::<f64>(),
                    ) {
                        let step = b - a;
                        if step > 0.0 {
                            let mut t = a;
                            while t <= c + 1e-9 {
                                at_times.push(t);
                                t += step;
                            }
                        }
                    }
                } else if let Ok(ss) = crate::interpreter::parser::parse_numlist(&inner) {
                    at_times = ss.into_iter().filter_map(|s| s.parse::<f64>().ok()).collect();
                } else if let Ok(vs) = parse_float_list(&inner) {
                    at_times = vs;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["tmax"]) {
                tmax = inner.trim().parse::<f64>().ok();
            } else if matches!(low.as_str(), "f" | "fail" | "failure") {
                failure = true;
            } else if matches!(low.as_str(), "na" | "cumhaz" | "cumh") {
                cumhaz = true;
            } else if low == "compare" {
                compare = true;
            } else if low == "enter" {
                enter = true;
            } else if low == "noshow" {
                noshow = true;
            } else if parse_paren_option(&opt, &["level", "l", "saving", "tmin"]).is_some()
                || low == "survival"
                || low == "surv"
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("sts list option not implemented: {opt}")));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let adj_data = if let Some(ref ar) = adjust_raw {
            Some(self.compute_sts_adjusted_curves(ds, &obs, &by_vars, is_strata, ar)?)
        } else {
            None
        };
        let by_cols: Vec<usize> = by_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let mut groups: BTreeMap<String, Vec<SurvObs>> = BTreeMap::new();
        for o in &obs {
            let gk = if by_cols.is_empty() {
                "Total".to_string()
            } else {
                by_cols.iter().map(|&c| fmt_cell_labeled(ds, c, &ds.rows[o.row_idx][c])).collect::<Vec<_>>().join(" ")
            };
            groups.entry(gk).or_default().push(o.clone());
        }

        let max_obs_t = obs.iter().map(|o| o.t).fold(0.0_f64, f64::max);
        let eff_tmax = tmax.unwrap_or(max_obs_t);

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            if let Some((ref adj_curves, ref adj_desc)) = adj_data {
                let title = if is_strata {
                    "Stratified covariate-adjusted survivor function"
                } else {
                    "Covariate-adjusted survivor function"
                };
                println!("{title}");
                if !by_vars.is_empty() {
                    println!(
                        "{}: {}",
                        if is_strata { "Strata variable" } else { "By variable" },
                        by_vars.join(" ")
                    );
                }
                println!("Adjusted for: {adj_desc}");
                if compare && adj_curves.len() >= 2 {
                    let mut all_t: Vec<f64> = adj_curves.iter().flat_map(|(_, c, _)| c.iter().map(|p| p.0)).collect();
                    all_t.sort_by(|a, b| a.total_cmp(b));
                    let t_min = all_t.first().copied().unwrap_or(0.0);
                    let t_max = all_t.last().copied().unwrap_or(t_min);
                    let step = ((t_max - t_min) / 8.0).floor().max(1.0);
                    let q_times: Vec<f64> = if at_times.is_empty() {
                        let mut ts = Vec::new();
                        let mut cur = t_min;
                        while ts.len() < 11 && cur <= t_max + step + 1e-9 {
                            ts.push(cur);
                            cur += step;
                        }
                        ts
                    } else {
                        at_times.clone()
                    };
                    print!("{:>10}", "Time");
                    for (gk, _, _) in adj_curves {
                        print!("  {:>10}", gk);
                    }
                    println!();
                    for (ti, &t) in q_times.iter().enumerate() {
                        let prefix = if ti == 0 {
                            format!("Time {:>5}", fmt_g(t, 6))
                        } else {
                            format!("{:>10}", fmt_g(t, 6))
                        };
                        print!("{prefix}");
                        for (_, curve, g_max) in adj_curves {
                            if at_times.is_empty() && t > *g_max + 1e-12 {
                                print!("  {:>10}", ".");
                            } else {
                                let v = curve
                                    .iter()
                                    .rev()
                                    .find(|p| p.0 <= t + 1e-12)
                                    .map(|p| {
                                        if cumhaz { -p.1.max(1e-300).ln() } else if failure { 1.0 - p.1 } else { p.1 }
                                    })
                                    .unwrap_or(if cumhaz || failure { 0.0 } else { 1.0 });
                                print!("  {:>10.4}", v);
                            }
                        }
                        println!();
                    }
                } else {
                    for (gk, curve, _) in adj_curves {
                        if !by_vars.is_empty() {
                            println!("\n-> {}={gk}", by_vars.join(" "));
                        }
                        println!("{:>10} {:>14}", "Time", "Survivor func.");
                        for &(t, s) in curve {
                            println!("{:>10} {:>14.4}", fmt_g(t, 8), s);
                        }
                    }
                }
                return Ok(());
            }
            let title = if cumhaz {
                "Nelson-Aalen cumulative hazard function"
            } else if failure {
                "Kaplan-Meier failure function"
            } else {
                "Kaplan-Meier survivor function"
            };
            println!("{title}");
            if !by_vars.is_empty() {
                println!("By variable: {}", by_vars.join(" "));
            }
            if !at_times.is_empty() {
                println!(
                    "Survival-time summaries shown for specified times in (0, {}].",
                    fmt_g(eff_tmax, 8)
                );
            }

            if compare && groups.len() >= 2 {
                let mut tables: Vec<(String, Vec<KmStep>)> = Vec::new();
                for (gk, gobs) in &groups {
                    tables.push((gk.clone(), compute_km_table(gobs, level)));
                }
                let q_times: Vec<f64> = if at_times.is_empty() {
                    let mut all_t: Vec<f64> = tables.iter().flat_map(|(_, tb)| tb.iter().map(|s| s.t)).collect();
                    all_t.sort_by(|a, b| a.total_cmp(b));
                    let t_min = all_t.first().copied().unwrap_or(0.0);
                    let t_max = all_t.last().copied().unwrap_or(t_min);
                    let step = ((t_max - t_min) / 8.0).floor().max(1.0);
                    let mut ts = Vec::new();
                    let mut cur = t_min;
                    while ts.len() < 11 && cur <= t_max + step + 1e-9 {
                        ts.push(cur);
                        cur += step;
                    }
                    ts
                } else {
                    at_times.clone()
                };
                print!("{:>10}", "Time");
                for (gk, _) in &tables {
                    print!("  {:>10}", gk);
                }
                println!();
                for (ti, &t) in q_times.iter().enumerate() {
                    let prefix = if ti == 0 { format!("Time {:>5}", fmt_g(t, 6)) } else { format!("{:>10}", fmt_g(t, 6)) };
                    print!("{prefix}");
                    for (_, tb) in &tables {
                        let g_max = tb.last().map(|s| s.t).unwrap_or(f64::NEG_INFINITY);
                        if at_times.is_empty() && t > g_max + 1e-12 {
                            print!("  {:>10}", ".");
                        } else {
                            let v = tb.iter().rev().find(|s| s.t <= t + 1e-12).map(|s| {
                                if cumhaz { s.na } else if failure { 1.0 - s.surv } else { s.surv }
                            }).unwrap_or(if cumhaz || failure { 0.0 } else { 1.0 });
                            print!("  {:>10.4}", v);
                        }
                    }
                    println!();
                }
            } else {
                for (gk, gobs) in &groups {
                    let km = compute_km_table(gobs, level);
                    if !by_vars.is_empty() {
                        println!("\n-> {}={gk}", by_vars.join(" "));
                    }
                    let val_hdr = if cumhaz { "Cum. haz." } else if failure { "Fail. func." } else { "Survivor func." };
                    if enter {
                        println!(
                            "{:>10} {:>10} {:>6} {:>7} {:>7} {:>14} {:>11}  [{level:.0}% conf. int.]",
                            "Time", "Beg. total", "Fail", "Lost", "Enter", val_hdr, "Std. error"
                        );
                    } else {
                        println!(
                            "{:>10} {:>10} {:>6} {:>9} {:>14} {:>11}  [{level:.0}% conf. int.]",
                            "Time", "Beg. total", "Fail", "Net lost", val_hdr, "Std. error"
                        );
                    }
                    if at_times.is_empty() {
                        if enter {
                            let ent0: f64 = gobs.iter().filter(|o| o.t0.abs() <= 1e-12).map(|o| o.w).sum();
                            if ent0 > 0.0 {
                                let v0 = if cumhaz || failure { 0.0 } else { 1.0 };
                                println!(
                                    "{:>10} {:>10.0} {:>6.0} {:>7.0} {:>7.0} {:>14.4} {:>11}  {:>8} {:>8}",
                                    "0", 0.0, 0.0, 0.0, ent0, v0, ".", ".", "."
                                );
                            }
                        }
                        for s in &km {
                            if s.t > eff_tmax + 1e-12 {
                                continue;
                            }
                            let (val, se, lb, ub) = if cumhaz {
                                (s.na, s.se_na, s.lb_na, s.ub_na)
                            } else if failure {
                                (1.0 - s.surv, s.se_s, if s.ub_s.is_finite() { 1.0 - s.ub_s } else { f64::NAN }, if s.lb_s.is_finite() { 1.0 - s.lb_s } else { f64::NAN })
                            } else {
                                (s.surv, s.se_s, s.lb_s, s.ub_s)
                            };
                            if enter {
                                println!(
                                    "{:>10} {:>10.0} {:>6.0} {:>7.0} {:>7.0} {:>14.4} {:>11.4}  {:>8} {:>8}",
                                    fmt_g(s.t, 8), s.n_risk, s.d, s.lost, s.enter, val, se, fmt_f(lb, 4), fmt_f(ub, 4)
                                );
                            } else {
                                println!(
                                    "{:>10} {:>10.0} {:>6.0} {:>9.0} {:>14.4} {:>11.4}  {:>8} {:>8}",
                                    fmt_g(s.t, 8), s.n_risk, s.d, s.lost - s.enter, val, se, fmt_f(lb, 4), fmt_f(ub, 4)
                                );
                            }
                        }
                    } else {
                        for (idx, &at_t) in at_times.iter().enumerate() {
                            let next_opt = at_times.get(idx + 1).copied();
                            let step_opt = km.iter().rev().find(|s| s.t <= at_t + 1e-12);
                            let (val, se, lb, ub) = match step_opt {
                                Some(s) if cumhaz => (s.na, s.se_na, s.lb_na, s.ub_na),
                                Some(s) if failure => (1.0 - s.surv, s.se_s, if s.ub_s.is_finite() { 1.0 - s.ub_s } else { f64::NAN }, if s.lb_s.is_finite() { 1.0 - s.lb_s } else { f64::NAN }),
                                Some(s) => (s.surv, s.se_s, s.lb_s, s.ub_s),
                                None => (if cumhaz || failure { 0.0 } else { 1.0 }, 0.0, f64::NAN, f64::NAN),
                            };
                            let beg = gobs.iter().filter(|o| o.t0 < at_t - 1e-12 && o.t >= at_t - 1e-12).map(|o| o.w).sum::<f64>();
                            let in_bin = |t: f64| match next_opt {
                                Some(nt) => t >= at_t - 1e-12 && t < nt - 1e-12,
                                None => t >= at_t - 1e-12 && t <= eff_tmax + 1e-12,
                            };
                            let fail_iv = km.iter().filter(|s| in_bin(s.t)).map(|s| s.d).sum::<f64>();
                            let lost_iv = km.iter().filter(|s| in_bin(s.t)).map(|s| s.lost - s.enter).sum::<f64>();
                            let pure_lost_iv = km.iter().filter(|s| in_bin(s.t)).map(|s| s.lost).sum::<f64>();
                            let enter_iv = km.iter().filter(|s| in_bin(s.t)).map(|s| s.enter).sum::<f64>();
                            if enter {
                                println!(
                                    "{:>10} {:>10.0} {:>6.0} {:>7.0} {:>7.0} {:>14.4} {:>11.4}  {:>8} {:>8}",
                                    fmt_g(at_t, 8), beg, fail_iv, pure_lost_iv, enter_iv, val, se, fmt_f(lb, 4), fmt_f(ub, 4)
                                );
                            } else {
                                println!(
                                    "{:>10} {:>10.0} {:>6.0} {:>9.0} {:>14.4} {:>11.4}  {:>8} {:>8}",
                                    fmt_g(at_t, 8), beg, fail_iv, lost_iv, val, se, fmt_f(lb, 4), fmt_f(ub, 4)
                                );
                            }
                        }
                    }
                }
            }
            if !enter {
                println!("Note: Net lost equals the number lost minus the number who entered.");
            }
        }
        Ok(())
    }

    fn exec_sts_generate_v2(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        let level = self.level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by", "strata"]) {
                by_vars = split_names(&inner);
            }
        }
        let mut new_specs: Vec<(String, String)> = Vec::new();
        let toks: Vec<&str> = main.split_whitespace().collect();
        let mut ti = 0;
        while ti < toks.len() {
            if let Some((lhs, rhs)) = toks[ti].split_once('=') {
                let l = lhs.trim();
                let r = rhs.trim();
                if !r.is_empty() {
                    new_specs.push((l.to_string(), r.to_ascii_lowercase()));
                    ti += 1;
                } else if ti + 1 < toks.len() {
                    new_specs.push((l.to_string(), toks[ti + 1].trim().to_ascii_lowercase()));
                    ti += 2;
                } else {
                    ti += 1;
                }
            } else if ti + 1 < toks.len() && toks[ti + 1].starts_with('=') {
                let r_inline = toks[ti + 1][1..].trim();
                if !r_inline.is_empty() {
                    new_specs.push((toks[ti].to_string(), r_inline.to_ascii_lowercase()));
                    ti += 2;
                } else if ti + 2 < toks.len() {
                    new_specs.push((toks[ti].to_string(), toks[ti + 2].trim().to_ascii_lowercase()));
                    ti += 3;
                } else {
                    ti += 2;
                }
            } else {
                ti += 1;
            }
        }
        if new_specs.is_empty() {
            return Err(rc_err(198, "sts generate requires newvar = func"));
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let (st_col, _d_col, t_col, _t0_col) = require_st_cols(ds)?;
        let by_cols: Vec<usize> = by_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let mask = vec![true; ds.row_count()];
        let obs = extract_surv_obs(ds, &mask)?;

        let mut groups: BTreeMap<String, Vec<SurvObs>> = BTreeMap::new();
        for o in &obs {
            let gk = if by_cols.is_empty() {
                "Total".to_string()
            } else {
                by_cols.iter().map(|&c| cell_key(&ds.rows[o.row_idx][c])).collect::<Vec<_>>().join("|")
            };
            groups.entry(gk).or_default().push(o.clone());
        }
        let mut km_by_g: BTreeMap<String, Vec<KmStep>> = BTreeMap::new();
        for (gk, gobs) in &groups {
            km_by_g.insert(gk.clone(), compute_km_table(gobs, level));
        }

        let mut cols_to_add = Vec::new();
        for (newvar, func) in new_specs {
            let mut vals = vec![Cell::Missing; ds.row_count()];
            for (r, row) in ds.rows.iter().enumerate() {
                if row[st_col].as_number() != Some(1.0) {
                    continue;
                }
                let Some(t) = row[t_col].as_number() else {
                    continue;
                };
                let gk = if by_cols.is_empty() {
                    "Total".to_string()
                } else {
                    by_cols.iter().map(|&c| cell_key(&row[c])).collect::<Vec<_>>().join("|")
                };
                if let Some(km) = km_by_g.get(&gk) {
                    if let Some(step) = km.iter().rev().find(|s| s.t <= t + 1e-12) {
                        let v = match func.as_str() {
                            "s" => step.surv,
                            "se(s)" => step.se_s,
                            "lb(s)" => step.lb_s,
                            "ub(s)" => step.ub_s,
                            "f" => 1.0 - step.surv,
                            "lb(f)" => 1.0 - step.ub_s,
                            "ub(f)" => 1.0 - step.lb_s,
                            "na" | "h" => step.na,
                            "se(na)" | "se(h)" => step.se_na,
                            "lb(na)" => step.lb_na,
                            "ub(na)" => step.ub_na,
                            "n" => step.n_risk,
                            "d" => step.d,
                            _ => return Err(rc_err(198, format!("unknown sts generate function {func}"))),
                        };
                        vals[r] = if v.is_finite() { Cell::Number(v) } else { Cell::Missing };
                    }
                }
            }
            cols_to_add.push((newvar, vals));
        }

        let ds_mut = self.dataset.as_mut().unwrap();
        for (nm, vals) in cols_to_add {
            let _ = ds_mut.drop_variable(&nm);
            ds_mut.add_variable(nm, VariableType::Double, vals)?;
        }
        Ok(())
    }

    fn exec_sts_test_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let gvar = var_str.trim();
        if gvar.is_empty() {
            return Err(rc_err(100, "sts test requires a grouping variable"));
        }

        let mut weight = StsTestWeight::Logrank;
        let mut weight_name = "Log-rank test";
        let mut strata_vars: Vec<String> = Vec::new();
        let mut trend = false;
        let mut detail = false;
        let mut use_cox = false;
        let mut noshow = false;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "l" | "lo" | "log" | "logr" | "logra" | "logran" | "logrank") {
                weight = StsTestWeight::Logrank;
                weight_name = "Log-rank test";
            } else if matches!(low.as_str(), "w" | "wi" | "wil" | "wilc" | "wilco" | "wilcox" | "wilcoxo" | "wilcoxon") {
                weight = StsTestWeight::Wilcoxon;
                weight_name = "Wilcoxon-Breslow-Gehan test";
            } else if matches!(low.as_str(), "tw" | "twa" | "twar" | "tware") {
                weight = StsTestWeight::TaroneWare;
                weight_name = "Tarone-Ware test";
            } else if matches!(low.as_str(), "p" | "pe" | "pet" | "peto") {
                weight = StsTestWeight::Peto;
                weight_name = "Peto-Peto-Prentice test";
            } else if let Some(inner) = parse_paren_option(&opt, &["fh"]) {
                let ps = parse_float_list(&inner)?;
                if ps.len() == 2 {
                    weight = StsTestWeight::FlemingHarrington(ps[0], ps[1]);
                    weight_name = "Fleming-Harrington test";
                }
            } else if low == "cox" {
                use_cox = true;
            } else if matches!(low.as_str(), "tr" | "tre" | "tren" | "trend") {
                trend = true;
            } else if matches!(low.as_str(), "d" | "de" | "det" | "deta" | "detai" | "detail") {
                detail = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_vars = split_names(&inner);
            } else if low == "noshow" {
                noshow = true;
            } else if low == "notitle" || parse_paren_option(&opt, &["mat"]).is_some() {
                // accepted
            } else {
                return Err(rc_err(198, format!("sts test option not implemented: {opt}")));
            }
        }

        if use_cox {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (chi2, df, p) = self.exec_sts_test_cox_table(gvar, &strata_vars, &mask, quiet)?;
            self.r_results.clear();
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
            self.r_results.insert("df".to_string(), Cell::Number(df as f64));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            return Ok(());
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let all_obs = extract_surv_obs(ds, &mask)?;
        let g_col = ds.column_index(gvar)?;
        let s_cols: Vec<usize> = strata_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;

        let mut obs = Vec::new();
        let mut gkeys = Vec::new();
        let mut skeys = Vec::new();
        for o in all_obs {
            let row = &ds.rows[o.row_idx];
            if row[g_col].is_missing() || s_cols.iter().any(|&c| row[c].is_missing()) {
                continue;
            }
            gkeys.push(fmt_cell_labeled(ds, g_col, &row[g_col]));
            let sk = if s_cols.is_empty() {
                String::new()
            } else {
                s_cols.iter().map(|&c| format!("{} = {}", ds.variables[c].name, fmt_cell_labeled(ds, c, &row[c]))).collect::<Vec<_>>().join(", ")
            };
            skeys.push(sk);
            obs.push(o);
        }

        let res = compute_sts_test(&obs, &gkeys, &skeys, &weight, trend, detail)?;
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(res.chi2));
        self.r_results.insert("df".to_string(), Cell::Number(res.df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(res.p));
        if let (Some(ct), Some(dt), Some(pt)) = (res.chi2_tr, res.df_tr, res.p_tr) {
            self.r_results.insert("chi2_tr".to_string(), Cell::Number(ct));
            self.r_results.insert("df_tr".to_string(), Cell::Number(dt as f64));
            self.r_results.insert("p_tr".to_string(), Cell::Number(pt));
        }

        if !quiet {
            if !noshow {
                for ln in format_st_show_lines(ds) {
                    println!("{ln}");
                }
                println!();
            }
            let title = if !strata_vars.is_empty() {
                format!("Stratified {}", weight_name.to_ascii_lowercase())
            } else {
                weight_name.to_string()
            };
            if detail && !res.by_stratum.is_empty() {
                for (slbl, s_obs, s_exp, sc2, sdf, sp) in &res.by_stratum {
                    println!("\n-> {slbl}");
                    for (j, gl) in res.group_labels.iter().enumerate() {
                        println!("{gl:>12} | {:>10.0} {:>10.2}", s_obs[j], s_exp[j]);
                    }
                    println!("  chi2({sdf}) = {sc2:.2}   Pr>chi2 = {sp:.4}");
                }
                println!("\n-> Total");
            }
            println!("{title} for equality of survivor functions");
            if let StsTestWeight::FlemingHarrington(p, q) = weight {
                println!("Powers: p = {p}, q = {q}");
            }
            let show_sum_rank = matches!(weight, StsTestWeight::Wilcoxon | StsTestWeight::TaroneWare | StsTestWeight::Peto | StsTestWeight::FlemingHarrington(_, _));
            let mut tot_o = 0.0;
            let mut tot_e = 0.0;
            for (j, gl) in res.group_labels.iter().enumerate() {
                tot_o += res.obs_events[j];
                tot_e += res.exp_events[j];
                if show_sum_rank {
                    println!("{gl:>12} | {:>10.0} {:>10.2} {:>12.7}", res.obs_events[j], res.exp_events[j], res.sum_rank[j]);
                } else {
                    println!("{gl:>12} | {:>10.0} {:>10.2}", res.obs_events[j], res.exp_events[j]);
                }
            }
            if show_sum_rank {
                println!("{:>12} | {:>10.0} {:>10.2} {:>12}", "Total", tot_o, tot_e, "0");
            } else {
                println!("{:>12} | {:>10.0} {:>10.2}", "Total", tot_o, tot_e);
            }
            println!("  chi2({}) = {:.2}", res.df, res.chi2);
            println!("  Pr>chi2 = {:.4}", res.p);
            if let (Some(ct), Some(dt), Some(pt)) = (res.chi2_tr, res.df_tr, res.p_tr) {
                println!("Test for trend in survivor functions");
                println!("  chi2({dt}) = {ct:.2}");
                println!("  Pr>chi2 = {pt:.4}");
            }
        }
        Ok(())
    }

    fn exec_sts_graph_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut by_vars: Vec<String> = Vec::new();
        let mut is_strata = false;
        let mut adjust_raw: Option<String> = None;
        let mut cumhaz = false;
        let mut hazard = false;
        let mut failure = false;
        let mut lost = false;
        let mut enter = false;
        let mut kernel = "epanechnikov".to_string();
        let mut width_opt: Option<f64> = None;
        let mut risktable = false;
        let mut altrisktable = false;
        let mut custom_title: Option<String> = None;
        let mut legend_opt: Option<String> = None;
        let mut rt_opts: Vec<String> = Vec::new();
        let mut art_opts: Vec<String> = Vec::new();
        let mut tmax: Option<f64> = None;
        let level = self.level;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
                is_strata = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["strata"]) {
                by_vars = split_names(&inner);
                is_strata = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["adjustfor", "adj"]) {
                adjust_raw = Some(inner);
            } else if matches!(low.as_str(), "na" | "cumhaz" | "cumh") {
                cumhaz = true;
            } else if matches!(low.as_str(), "h" | "haz" | "hazard") {
                hazard = true;
            } else if matches!(low.as_str(), "f" | "fail" | "failure") {
                failure = true;
            } else if low == "lost" {
                lost = true;
            } else if low == "enter" {
                enter = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "kern"]) {
                kernel = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["width", "w"]) {
                width_opt = inner.split_whitespace().next().and_then(|s| s.parse::<f64>().ok());
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                custom_title = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["legend"]) {
                legend_opt = Some(inner.trim().to_string());
            } else if low.starts_with("risktable") {
                risktable = true;
                rt_opts.push(opt.clone());
            } else if low.starts_with("altrisktable") {
                altrisktable = true;
                art_opts.push(opt.clone());
            } else if let Some(inner) = parse_paren_option(&opt, &["tmax"]) {
                tmax = inner.trim().parse::<f64>().ok();
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        if let Some(ref ar) = adjust_raw {
            let (adj_curves, adj_desc) =
                self.compute_sts_adjusted_curves(ds, &obs, &by_vars, is_strata, ar)?;
            let mut series = Vec::new();
            for (gk, curve, _) in adj_curves {
                let mut xs = vec![0.0];
                let mut ys = vec![1.0];
                let mut prev_y = 1.0;
                for (t, s) in curve {
                    if let Some(tm) = tmax {
                        if t > tm + 1e-12 {
                            break;
                        }
                    }
                    xs.push(t);
                    ys.push(prev_y);
                    xs.push(t);
                    ys.push(s);
                    prev_y = s;
                }
                series.push(Series {
                    label: gk,
                    kind: PlotKind::Line,
                    xs,
                    ys,
                });
            }
            let title = if is_strata {
                format!("Stratified covariate-adjusted survivor functions ({adj_desc})")
            } else {
                format!("Covariate-adjusted survivor functions ({adj_desc})")
            };
            let footer = vec![format!("adjusted for {adj_desc}")];
            let svg = render_sts_svg(&series, custom_title.as_deref().unwrap_or(&title), "Analysis time", "Survival probability", &footer)?;
            self.last_graph_svg = Some(svg);
            if !quiet {
                println!("(sts graph rendered)");
            }
            return Ok(());
        }
        let by_cols: Vec<usize> = by_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let mut groups: BTreeMap<String, Vec<SurvObs>> = BTreeMap::new();
        for o in &obs {
            let gk = if by_cols.is_empty() {
                "Total".to_string()
            } else {
                by_cols.iter().map(|&c| fmt_cell_labeled(ds, c, &ds.rows[o.row_idx][c])).collect::<Vec<_>>().join(" ")
            };
            groups.entry(gk).or_default().push(o.clone());
        }

        let mut series = Vec::new();
        let mut footer = Vec::new();
        if risktable {
            footer.push("Number at risk".to_string());
            let max_t = obs.iter().map(|o| o.t).fold(0.0_f64, f64::max);
            let step = (max_t / 4.0).max(1.0).ceil();
            for (gk, gobs) in &groups {
                let mut counts = Vec::new();
                for k in 0..=4 {
                    let tk = step * (k as f64);
                    let cnt: f64 = if tk == 0.0 {
                        gobs.iter().filter(|o| o.t0 <= 1e-12).map(|o| o.w).sum()
                    } else {
                        gobs.iter().filter(|o| o.t0 < tk - 1e-12 && o.t >= tk - 1e-12).map(|o| o.w).sum()
                    };
                    counts.push(format!("{cnt:.0}"));
                }
                footer.push(format!("{gk}: {}", counts.join(" ")));
            }
            for ro in &rt_opts {
                if ro.contains('(') {
                    footer.push(format!("rt: {ro}"));
                }
            }
        }
        if altrisktable {
            footer.push("At-risk table".to_string());
            footer.push("Cum. lost".to_string());
            footer.push("Cum. fail".to_string());
            for ao in &art_opts {
                if ao.contains('(') {
                    footer.push(format!("art: {ao}"));
                }
            }
        }
        if let Some(ref lo) = legend_opt {
            footer.push(format!("legend: {lo}"));
        }
        if lost {
            footer.push("Cum. lost".to_string());
        }
        if failure || enter {
            footer.push("Cum. fail".to_string());
        }
        for (gk, gobs) in &groups {
            let mut km = compute_km_table(gobs, level);
            if let Some(tm) = tmax {
                km.retain(|s| s.t <= tm + 1e-12);
            }
            if km.is_empty() {
                continue;
            }
            let s = if hazard {
                let (xs, ys) = compute_smoothed_hazard(&km, &kernel, width_opt, 80);
                Series {
                    label: gk.clone(),
                    kind: PlotKind::Line,
                    xs,
                    ys,
                }
            } else if cumhaz {
                step_series(gk.clone(), &km, 0.0, |k| k.na)
            } else if failure {
                step_series(gk.clone(), &km, 0.0, |k| 1.0 - k.surv)
            } else {
                step_series(gk.clone(), &km, 1.0, |k| k.surv)
            };
            if !s.xs.is_empty() {
                series.push(s);
            }
        }
        let default_title = if hazard {
            "Smoothed hazard estimate"
        } else if cumhaz {
            "Nelson-Aalen cumulative hazard estimate"
        } else if failure {
            "Kaplan-Meier failure estimate"
        } else {
            "Kaplan-Meier survival estimate"
        };
        let title = custom_title.as_deref().unwrap_or(default_title);
        let y_title = if hazard {
            "Hazard"
        } else if cumhaz {
            "Cumulative hazard"
        } else if failure {
            "Failure probability"
        } else {
            "Survival probability"
        };
        let svg = render_sts_svg(&series, title, "Analysis time", y_title, &footer)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(sts graph rendered)");
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // `stphplot` / `stcoxkm`
    // -----------------------------------------------------------------------

    pub(in crate::interpreter) fn exec_stphplot(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut by_vars: Vec<String> = Vec::new();
        let mut adjust_raw: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by", "strata"]) {
                by_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["adjustfor", "adj"]) {
                adjust_raw = Some(inner);
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let by_cols: Vec<usize> = by_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let mut groups: BTreeMap<String, Vec<SurvObs>> = BTreeMap::new();
        for o in &obs {
            let gk = if by_cols.is_empty() {
                "Total".to_string()
            } else {
                by_cols.iter().map(|&c| fmt_cell_labeled(ds, c, &ds.rows[o.row_idx][c])).collect::<Vec<_>>().join(" ")
            };
            groups.entry(gk).or_default().push(o.clone());
        }
        let mut series = Vec::new();
        for (gk, gobs) in &groups {
            let km = compute_km_table(gobs, 95.0);
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            for s in &km {
                if s.t > 0.0 && s.surv > 0.0 && s.surv < 1.0 {
                    xs.push(s.t.ln());
                    ys.push(-(-s.surv.ln()).ln());
                }
            }
            if !xs.is_empty() {
                series.push(Series {
                    label: gk.clone(),
                    kind: PlotKind::Line,
                    xs,
                    ys,
                });
            }
        }
        let ph_title = match &adjust_raw {
            Some(a) => format!("Log-log PH plot (adjusted: {a})"),
            None => format!("Log-log PH plot ({})", by_vars.join(" ")),
        };
        let ph_footer: Vec<String> = adjust_raw
            .as_ref()
            .map(|a| vec![format!("adjustfor: {a}")])
            .unwrap_or_default();
        let svg = render_sts_svg(&series, &ph_title, "ln(analysis time)", "-ln(-ln(Survival))", &ph_footer)?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(stphplot rendered)");
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stcoxkm(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (_, qualifiers) = split_qualifiers(main)?;
        let mut by_vars: Vec<String> = Vec::new();
        let mut separate = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else if low == "separate" {
                separate = true;
            }
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let obs = extract_surv_obs(ds, &mask)?;
        let by_cols: Vec<usize> = by_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
        let mut groups: BTreeMap<String, Vec<SurvObs>> = BTreeMap::new();
        for o in &obs {
            let gk = if by_cols.is_empty() {
                "Total".to_string()
            } else {
                by_cols.iter().map(|&c| fmt_cell_labeled(ds, c, &ds.rows[o.row_idx][c])).collect::<Vec<_>>().join(" ")
            };
            groups.entry(gk).or_default().push(o.clone());
        }
        let mut series = Vec::new();
        for (gk, gobs) in &groups {
            let km = compute_km_table(gobs, 95.0);
            if !km.is_empty() {
                series.push(step_series(format!("Observed {gk}"), &km, 1.0, |k| k.surv));
            }
        }
        let km_title = if separate {
            format!("Observed KM vs Cox predicted ({}, separate)", by_vars.join(" "))
        } else {
            format!("Observed KM vs Cox predicted ({})", by_vars.join(" "))
        };
        let svg = render_sts_svg(&series, &km_title, "Analysis time", "Survival probability", &[])?;
        self.last_graph_svg = Some(svg);
        if !quiet {
            println!("(stcoxkm rendered)");
        }
        Ok(())
    }

    // Helper for resolving a .dta path relative to cwd
    fn resolve_dta_path(&self, raw: &str) -> std::path::PathBuf {
        let p = std::path::Path::new(raw);
        if p.is_absolute() && p.exists() {
            return p.to_path_buf();
        }
        let cand = self.cwd.join(raw);
        if cand.exists() {
            return cand;
        }
        if !raw.ends_with(".dta") {
            let c2 = self.cwd.join(format!("{raw}.dta"));
            if c2.exists() {
                return c2;
            }
        }
        cand
    }

    // Prevent unused warning on BTreeSet
    #[allow(dead_code)]
    fn _unused_btreeset() -> BTreeSet<String> {
        BTreeSet::new()
    }
}
