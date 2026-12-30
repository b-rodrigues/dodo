//! Interpreter handlers for `[XT]` setup, exploration, transformation, and graph commands:
//! `xtset`, `tsset`, `xtdescribe`, `xtsum`, `xttab`, `xttrans`, `xtdata`, `xtline`.

use super::*;
use crate::output::{print, println};
use crate::xt::explore::{
    compute_xtdescribe, compute_xtsum_var, compute_xttab, compute_xttrans, render_xtline_svg,
    XtlinePanel,
};
use crate::xt::{analyze_xtset, fmt_commas, time_unit_info_from_fmt, XtsetInfo};

impl Interpreter {
    fn set_ds_char(ds: &mut Dataset, name: &str, value: &str) {
        ds.characteristics.retain(|c| {
            !(matches!(
                c.target(),
                dta::stata::dta::characteristic::CharacteristicTarget::Dataset
            ) && c.name() == name)
        });
        if let Ok(ch) = crate::dataset::make_characteristic(
            dta::stata::dta::characteristic::CharacteristicTarget::Dataset,
            name,
            value,
        ) {
            ds.characteristics.push(ch);
        }
    }

    fn store_xtset_results(&mut self, info: &XtsetInfo, is_xtset: bool) {
        self.r_results.clear();
        if is_xtset || !info.panel_var.is_empty() {
            self.r_results
                .insert("panelvar".to_string(), Cell::String(info.panel_var.clone()));
            self.r_results
                .insert("balanced".to_string(), Cell::String(info.balanced.to_string()));
            if info.imin.is_finite() {
                self.r_results
                    .insert("imin".to_string(), Cell::Number(info.imin));
                self.r_results
                    .insert("imax".to_string(), Cell::Number(info.imax));
            }
        }
        if let Some(ref tv) = info.time_var {
            self.r_results
                .insert("timevar".to_string(), Cell::String(tv.clone()));
            self.r_results
                .insert("tdelta".to_string(), Cell::Number(info.tdelta));
            self.r_results
                .insert("tdeltas".to_string(), Cell::String(info.tdeltas.clone()));
            self.r_results
                .insert("tsfmt".to_string(), Cell::String(info.tsfmt.clone()));
            self.r_results
                .insert("unit".to_string(), Cell::String(info.unit.to_string()));
            if !info.unit1.is_empty() {
                self.r_results
                    .insert("unit1".to_string(), Cell::String(info.unit1.to_string()));
            } else if info.unit == "generic" {
                self.r_results
                    .insert("unit1".to_string(), Cell::String(String::new()));
            }
            if info.tmin.is_finite() {
                self.r_results
                    .insert("tmin".to_string(), Cell::Number(info.tmin));
                self.r_results
                    .insert("tmax".to_string(), Cell::Number(info.tmax));
                self.r_results
                    .insert("tmins".to_string(), Cell::String(info.tmins.clone()));
                self.r_results
                    .insert("tmaxs".to_string(), Cell::String(info.tmaxs.clone()));
            }
            if let Some(g) = info.gaps {
                self.r_results
                    .insert("gaps".to_string(), Cell::Number(g as f64));
            }
        }
    }

    fn print_xtset_info(info: &XtsetInfo) {
        if !info.panel_var.is_empty() {
            println!("Panel variable: {} ({})", info.panel_var, info.balanced);
        }
        if let Some(ref tv) = info.time_var {
            if info.tmin.is_finite() && info.tmax.is_finite() {
                let gap_suffix = if info.gaps == Some(1) {
                    ", but with gaps"
                } else {
                    ""
                };
                println!(
                    "Time variable: {tv}, {} to {}{gap_suffix}",
                    info.tmins, info.tmaxs
                );
            } else {
                println!("Time variable: {tv}");
            }
            println!("Delta: {}", info.tdeltas);
        }
    }

    pub(in crate::interpreter) fn exec_xtset_v2(
        &mut self,
        rest: &str,
        quiet: bool,
        is_xtset: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear_opt = false;
        let mut noquery = false;
        let mut fmt_override: Option<String> = None;
        let mut delta_raw: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                clear_opt = true;
            } else if low == "noquery" || low == "noq" {
                noquery = true;
            } else if low == "yearly" || low == "y" {
                fmt_override = Some("%ty".to_string());
            } else if low == "halfyearly" || low == "h" {
                fmt_override = Some("%th".to_string());
            } else if low == "quarterly" || low == "q" {
                fmt_override = Some("%tq".to_string());
            } else if low == "monthly" || low == "m" {
                fmt_override = Some("%tm".to_string());
            } else if low == "weekly" || low == "w" {
                fmt_override = Some("%tw".to_string());
            } else if low == "daily" || low == "d" {
                fmt_override = Some("%td".to_string());
            } else if low == "clocktime" || low == "c" {
                fmt_override = Some("%tc".to_string());
            } else if low == "generic" {
                fmt_override = Some("%9.0g".to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["format"]) {
                fmt_override = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["delta"]) {
                delta_raw = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["reformat"]).is_some()
                || low == "reformat"
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        if clear_opt {
            self.panel_var = None;
            self.time_var = None;
            if let Some(ds) = self.dataset.as_mut() {
                ds.characteristics.retain(|c| {
                    !(matches!(
                        c.target(),
                        dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                    ) && matches!(
                        c.name(),
                        "_TSpanel" | "_TStvar" | "iis" | "tis" | "_TSdelta" | "_TSitrvl"
                    ))
                });
            }
            return Ok(());
        }

        let names = split_names(main.trim());
        if names.is_empty() {
            let panel_name = self.resolve_xt_panel_var(None).ok();
            let time_name = self.resolve_xt_time_var(None);
            if is_xtset && panel_name.is_none() {
                return Err(rc_err(459, "panel variable not set"));
            }
            if !is_xtset && time_name.is_none() {
                return Err(rc_err(459, "time variable not set"));
            }
            let delta = self.resolve_xt_delta();
            let info = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no variables defined"))?;
                let pcol = panel_name.as_ref().and_then(|pv| ds.variable_index(pv));
                let tcol = time_name.as_ref().and_then(|tv| ds.variable_index(tv));
                if let Some(pc) = pcol {
                    analyze_xtset(ds, pc, tcol, delta, fmt_override.as_deref())
                } else {
                    // tsset without panel var
                    let tc = tcol.ok_or_else(|| rc_err(459, "time variable not set"))?;
                    let fmt_str = fmt_override.as_deref().unwrap_or(&ds.variables[tc].format);
                    let (unit, unit1, tsfmt) = time_unit_info_from_fmt(fmt_str);
                    let mut tmin = f64::INFINITY;
                    let mut tmax = f64::NEG_INFINITY;
                    let mut ts = Vec::new();
                    for row in &ds.rows {
                        if let Some(v) = row[tc].as_number() {
                            if v < tmin {
                                tmin = v;
                            }
                            if v > tmax {
                                tmax = v;
                            }
                            ts.push(v);
                        }
                    }
                    ts.sort_by(|a, b| a.total_cmp(b));
                    let gaps = ts.windows(2).any(|w| w[1] - w[0] > delta * (1.0 + 1e-9));
                    let tmins = crate::expression::format_with_stata_fmt(tmin, &tsfmt);
                    let tmaxs = crate::expression::format_with_stata_fmt(tmax, &tsfmt);
                    XtsetInfo {
                        panel_var: String::new(),
                        time_var: Some(ds.variables[tc].name.clone()),
                        balanced: "",
                        imin: f64::NAN,
                        imax: f64::NAN,
                        tmin,
                        tmax,
                        tdelta: delta,
                        tdeltas: crate::xt::format_tdeltas(delta, unit),
                        tsfmt,
                        unit,
                        unit1,
                        tmins: if tmins.is_empty() && tmin.is_finite() {
                            format!("{tmin}")
                        } else {
                            tmins
                        },
                        tmaxs: if tmaxs.is_empty() && tmax.is_finite() {
                            format!("{tmax}")
                        } else {
                            tmaxs
                        },
                        gaps: Some(if gaps { 1 } else { 0 }),
                        n_panels: 0,
                        has_dups: false,
                    }
                }
            };
            self.store_xtset_results(&info, is_xtset && info.panel_var.is_empty());
            if !quiet && !noquery {
                Self::print_xtset_info(&info);
            }
            return Ok(());
        }

        // Setting panel and/or time variable
        let (info, tdelta_val) = {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let (pcol, tcol) = if names.len() == 1 {
                if is_xtset {
                    (Some(ds.column_index(&names[0])?), None)
                } else {
                    (None, Some(ds.column_index(&names[0])?))
                }
            } else if names.len() == 2 {
                (
                    Some(ds.column_index(&names[0])?),
                    Some(ds.column_index(&names[1])?),
                )
            } else {
                return Err(rc_err(103, "too many variables specified"));
            };

            if let Some(pc) = pcol {
                if crate::xt::is_string_var(&ds.variables[pc]) {
                    let vn = ds.variables[pc].name.clone();
                    return Err(rc_err(
                        109,
                        format!(
                            "string variables not allowed in varlist\n{vn} is a string variable"
                        ),
                    ));
                }
            }
            if let Some(tc) = tcol {
                if crate::xt::is_string_var(&ds.variables[tc]) {
                    let vn = ds.variables[tc].name.clone();
                    return Err(rc_err(
                        109,
                        format!(
                            "string variables not allowed in varlist\n{vn} is a string variable"
                        ),
                    ));
                }
            }

            // Validate numeric types and time values BEFORE mutating variable
            // formats, row order, or dataset characteristics.
            let fmt_for_unit = tcol
                .map(|tc| {
                    fmt_override
                        .as_deref()
                        .unwrap_or(&ds.variables[tc].format)
                        .to_string()
                })
                .unwrap_or_default();
            let tdelta_val = {
                if let Some(tc) = tcol {
                    let (unit, _, _) = time_unit_info_from_fmt(&fmt_for_unit);
                    let delta_v = match &delta_raw {
                        Some(raw) => Self::parse_xt_delta(raw, unit)?,
                        None => 1.0,
                    };
                    let mut order: Vec<usize> = (0..ds.row_count()).collect();
                    order.sort_by(|&a, &b| {
                        let po = match pcol {
                            Some(pc) => crate::dataset::compare_cells(
                                &ds.rows[a][pc],
                                &ds.rows[b][pc],
                            ),
                            None => std::cmp::Ordering::Equal,
                        };
                        po.then_with(|| {
                            crate::dataset::compare_cells(&ds.rows[a][tc], &ds.rows[b][tc])
                        })
                    });
                    if delta_raw.is_none() {
                        for &r in &order {
                            if let Some(tv) = ds.rows[r][tc].as_number() {
                                if (tv - tv.round()).abs() > 1e-9 {
                                    return Err(rc_err(
                                        451,
                                        "time variable must contain only integer values",
                                    ));
                                }
                            }
                        }
                    }
                    let mut cur_pk: Option<crate::xt::PanelKey> = None;
                    let mut prev_t: Option<f64> = None;
                    for &r in &order {
                        let tv_opt = ds.rows[r][tc].as_number();
                        if let Some(pc) = pcol {
                            let Some(pk) = crate::xt::PanelKey::from_cell(&ds.rows[r][pc]) else {
                                continue;
                            };
                            let Some(tv) = tv_opt else {
                                continue;
                            };
                            if cur_pk.as_ref() == Some(&pk) {
                                if let Some(prev) = prev_t {
                                    let diff = tv - prev;
                                    if diff.abs() <= 1e-12 * delta_v.max(1.0) {
                                        return Err(rc_err(
                                            451,
                                            "repeated time values within panel",
                                        ));
                                    }
                                    if diff < delta_v - 1e-9 * delta_v {
                                        return Err(rc_err(
                                            451,
                                            "time values with period less than delta() found",
                                        ));
                                    }
                                    let ratio = diff / delta_v;
                                    if (ratio - ratio.round()).abs() > 1e-6 {
                                        return Err(rc_err(
                                            451,
                                            "time values with period less than delta() or not multiples of delta() found",
                                        ));
                                    }
                                }
                                prev_t = Some(tv);
                            } else {
                                cur_pk = Some(pk);
                                prev_t = Some(tv);
                            }
                        } else if let Some(tv) = tv_opt {
                            if let Some(prev) = prev_t {
                                let diff = tv - prev;
                                if diff.abs() <= 1e-12 * delta_v.max(1.0) {
                                    return Err(rc_err(451, "repeated time values in sample"));
                                }
                                if diff < delta_v - 1e-9 * delta_v {
                                    return Err(rc_err(
                                        451,
                                        "time values with period less than delta() found",
                                    ));
                                }
                                let ratio = diff / delta_v;
                                if (ratio - ratio.round()).abs() > 1e-6 {
                                    return Err(rc_err(
                                        451,
                                        "time values with period less than delta() or not multiples of delta() found",
                                    ));
                                }
                            }
                            prev_t = Some(tv);
                        }
                    }
                    delta_v
                } else {
                    1.0
                }
            };

            {
                if let (Some(tc), Some(ref fmt)) = (tcol, &fmt_override) {
                    ds.variables[tc].format = fmt.clone();
                }
                if let Some(tc) = tcol {
                    let mut keys = Vec::new();
                    if let Some(pc) = pcol {
                        keys.push((pc, true));
                    }
                    keys.push((tc, true));
                    // In Stata, `xtset panelvar timevar` sorts by (panel, time), whereas
                    // `xtset panelvar` (without timevar) preserves observation order.
                    ds.sort_rows(&keys);
                }
            }

            let info = if let Some(pc) = pcol {
                analyze_xtset(ds, pc, tcol, tdelta_val, fmt_override.as_deref())
            } else {
                let tc = tcol.unwrap();
                let (u, u1, tsfmt) = time_unit_info_from_fmt(&fmt_for_unit);
                let mut tmin = f64::INFINITY;
                let mut tmax = f64::NEG_INFINITY;
                let mut prev_t: Option<f64> = None;
                let mut gaps = false;
                for row in &ds.rows {
                    if let Some(v) = row[tc].as_number() {
                        if v < tmin {
                            tmin = v;
                        }
                        if v > tmax {
                            tmax = v;
                        }
                        if let Some(pt) = prev_t {
                            if v - pt > tdelta_val * (1.0 + 1e-9) {
                                gaps = true;
                            }
                        }
                        prev_t = Some(v);
                    }
                }
                let tmins = crate::expression::format_with_stata_fmt(tmin, &tsfmt);
                let tmaxs = crate::expression::format_with_stata_fmt(tmax, &tsfmt);
                XtsetInfo {
                    panel_var: String::new(),
                    time_var: Some(ds.variables[tc].name.clone()),
                    balanced: "",
                    imin: f64::NAN,
                    imax: f64::NAN,
                    tmin,
                    tmax,
                    tdelta: tdelta_val,
                    tdeltas: crate::xt::format_tdeltas(tdelta_val, u),
                    tsfmt,
                    unit: u,
                    unit1: u1,
                    tmins: if tmins.is_empty() && tmin.is_finite() {
                        format!("{tmin}")
                    } else {
                        tmins
                    },
                    tmaxs: if tmaxs.is_empty() && tmax.is_finite() {
                        format!("{tmax}")
                    } else {
                        tmaxs
                    },
                    gaps: Some(if gaps { 1 } else { 0 }),
                    n_panels: 0,
                    has_dups: false,
                }
            };

            // Sync characteristics
            ds.characteristics.retain(|c| {
                !(matches!(
                    c.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(
                    c.name(),
                    "iis" | "tis" | "_TSpanel" | "_TStvar" | "_TSdelta" | "_TSitrvl"
                ))
            });
            if !info.panel_var.is_empty() {
                Self::set_ds_char(ds, "iis", &info.panel_var);
                Self::set_ds_char(ds, "_TSpanel", &info.panel_var);
            }
            if let Some(ref tv) = info.time_var {
                Self::set_ds_char(ds, "tis", tv);
                Self::set_ds_char(ds, "_TStvar", tv);
                Self::set_ds_char(ds, "_TSdelta", &format!("{tdelta_val}"));
            }
            (info, tdelta_val)
        };

        let _ = tdelta_val;
        self.panel_var = if info.panel_var.is_empty() {
            None
        } else {
            Some(info.panel_var.clone())
        };
        self.time_var = info.time_var.clone();
        self.store_xtset_results(&info, is_xtset);
        if !quiet && !noquery {
            Self::print_xtset_info(&info);
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xtdescribe_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut pvar_opt: Option<String> = None;
        let mut tvar_opt: Option<String> = None;
        let mut max_patterns = 9usize;
        let mut width = 100usize;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["t"]) {
                tvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["patterns", "p"]) {
                max_patterns = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid patterns({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["width", "w"]) {
                width = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid width({inner})")))?;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pvar = self.resolve_xt_panel_var(pvar_opt.as_deref())?;
        let tvar = self.resolve_xt_time_var(tvar_opt.as_deref());
        let delta = self.resolve_xt_delta();
        let (_, qualifiers) = split_qualifiers(main)?;
        let res = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&pvar)?;
            let tcol = match &tvar {
                Some(tv) if tvar_opt.is_some() => Some(ds.column_index(tv)?),
                Some(tv) => ds.variable_index(tv),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tdeltas = if let Some(tc) = tcol {
                let (u, _, _) = time_unit_info_from_fmt(&ds.variables[tc].format);
                crate::xt::format_tdeltas(delta, u)
            } else {
                String::new()
            };
            compute_xtdescribe(ds, pcol, tcol, &mask, delta, &tdeltas, max_patterns, width)
        };

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(res.n_panels as f64));
        self.r_results
            .insert("sum".to_string(), Cell::Number(res.total_obs as f64));
        if res.n_panels > 0 {
            self.r_results
                .insert("min".to_string(), Cell::Number(res.t_quantiles[0]));
            self.r_results
                .insert("p5".to_string(), Cell::Number(res.t_quantiles[1]));
            self.r_results
                .insert("p25".to_string(), Cell::Number(res.t_quantiles[2]));
            self.r_results
                .insert("p50".to_string(), Cell::Number(res.t_quantiles[3]));
            self.r_results
                .insert("p75".to_string(), Cell::Number(res.t_quantiles[4]));
            self.r_results
                .insert("p95".to_string(), Cell::Number(res.t_quantiles[5]));
            self.r_results
                .insert("max".to_string(), Cell::Number(res.t_quantiles[6]));
            self.r_results
                .insert("mean".to_string(), Cell::Number(res.mean_t));
            self.r_results
                .insert("sd".to_string(), Cell::Number(res.sd_t));
        }

        if !quiet {
            let p_range = format!("{}, {}, ..., {}", res.pmin, res.p2, res.pmax);
            println!(
                "{:>10}:  {:<42} n = {:>10}",
                res.pvar, p_range, res.n_panels
            );
            if let Some(ref tv) = res.tvar {
                let t_range = format!("{}, {}, ..., {}", res.t1, res.t2, res.tmax);
                println!("{:>10}:  {:<42} T = {:>10}", tv, t_range, res.t_max_obs);
                println!(
                    "           Delta({tv}) = {}",
                    res.tdeltas
                );
                println!("           Span({tv})  = {} periods", res.span);
                if res.has_dups {
                    println!(
                        "           ({pvar}*{tv} does not uniquely identify observations)"
                    );
                } else {
                    println!(
                        "           ({pvar}*{tv} uniquely identifies each observation)"
                    );
                }
            }
            println!();
            println!(
                "Distribution of T_i:   min      5%     25%       50%       75%     95%     max"
            );
            println!(
                "                    {:>6.0}  {:>6.0}  {:>6.0}    {:>6.0}    {:>6.0}  {:>6.0}  {:>6.0}",
                res.t_quantiles[0],
                res.t_quantiles[1],
                res.t_quantiles[2],
                res.t_quantiles[3],
                res.t_quantiles[4],
                res.t_quantiles[5],
                res.t_quantiles[6],
            );
            if res.tvar.is_some() {
                let pat_hdr = if res.per_col > 1 {
                    "Pattern*"
                } else {
                    "Pattern"
                };
                println!();
                println!("     Freq.  Percent    Cum.   {pat_hdr}");
                println!();
                for (freq, pct, cum, pat) in &res.patterns {
                    println!("{freq:>9}  {pct:>7.2}  {cum:>6.2}   {pat}");
                }
                if res.other_freq > 0 {
                    println!(
                        "{:>9}  {:>7.2}  {:>6.2}   (other patterns)",
                        res.other_freq, res.other_pct, 100.00
                    );
                }
                println!();
                println!(
                    "{:>9}  {:>7.2}          {}",
                    res.n_panels, 100.00, res.total_pattern
                );
                if res.per_col > 1 {
                    println!("*Each column represents {} periods.", res.per_col);
                }
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xtsum(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut pvar_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pvar = self.resolve_xt_panel_var(pvar_opt.as_deref())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let stats_vec = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&pvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let vcols = if var_str.trim().is_empty() {
                (0..ds.variables.len())
                    .filter(|&i| !crate::xt::is_string_var(&ds.variables[i]))
                    .collect::<Vec<_>>()
            } else {
                let cols = expand_varlist_columns(ds, &var_str)?;
                for &c in &cols {
                    if crate::xt::is_string_var(&ds.variables[c]) {
                        return Err(rc_err(
                            109,
                            format!("type mismatch: {} is a string variable", ds.variables[c].name),
                        ));
                    }
                }
                cols
            };
            vcols
                .into_iter()
                .filter(|&c| !crate::xt::is_string_var(&ds.variables[c]))
                .map(|c| compute_xtsum_var(ds, pcol, c, &mask))
                .collect::<Vec<_>>()
        };

        if let Some(last) = stats_vec.last() {
            self.r_results.clear();
            self.r_results
                .insert("N".to_string(), Cell::Number(last.n_obs as f64));
            self.r_results
                .insert("n".to_string(), Cell::Number(last.n_panels as f64));
            self.r_results
                .insert("Tbar".to_string(), Cell::Number(last.t_bar));
            self.r_results
                .insert("mean".to_string(), Cell::Number(last.mean));
            self.r_results
                .insert("sd".to_string(), Cell::Number(last.sd));
            self.r_results
                .insert("min".to_string(), Cell::Number(last.min));
            self.r_results
                .insert("max".to_string(), Cell::Number(last.max));
            self.r_results
                .insert("sd_b".to_string(), Cell::Number(last.sd_b));
            self.r_results
                .insert("min_b".to_string(), Cell::Number(last.min_b));
            self.r_results
                .insert("max_b".to_string(), Cell::Number(last.max_b));
            self.r_results
                .insert("sd_w".to_string(), Cell::Number(last.sd_w));
            self.r_results
                .insert("min_w".to_string(), Cell::Number(last.min_w));
            self.r_results
                .insert("max_w".to_string(), Cell::Number(last.max_w));
        }

        if !quiet {
            println!();
            println!(
                "{:<12}{:>8} | {:>10} {:>10} {:>10} {:>10} | {:>14}",
                "Variable", "", "Mean", "Std. dev.", "Min", "Max", "Observations"
            );
            println!("{:-<12}{:-<9}+{:-<45}+{:-<16}", "", "", "", "");
            for s in &stats_vec {
                let nm = if s.name.len() > 11 {
                    &s.name[..11]
                } else {
                    &s.name
                };
                println!(
                    "{nm:<12}{:>8} | {:>10} {:>10} {:>10} {:>10} |     N = {:>6}",
                    "overall",
                    coef_table::fmt_g(s.mean, 10),
                    coef_table::fmt_g(s.sd, 10),
                    coef_table::fmt_g(s.min, 10),
                    coef_table::fmt_g(s.max, 10),
                    s.n_obs,
                );
                println!(
                    "{:<12}{:>8} | {:>10} {:>10} {:>10} {:>10} |     n = {:>6}",
                    "",
                    "between",
                    "",
                    coef_table::fmt_g(s.sd_b, 10),
                    coef_table::fmt_g(s.min_b, 10),
                    coef_table::fmt_g(s.max_b, 10),
                    s.n_panels,
                );
                let tbar_label = if (s.t_bar - s.t_bar.round()).abs() < 1e-9 && s.n_panels > 0 {
                    format!("    T = {:>6.0}", s.t_bar)
                } else {
                    format!("T-bar = {:>7.5}", s.t_bar)
                };
                println!(
                    "{:<12}{:>8} | {:>10} {:>10} {:>10} {:>10} | {tbar_label}",
                    "",
                    "within",
                    "",
                    coef_table::fmt_g(s.sd_w, 10),
                    coef_table::fmt_g(s.min_w, 10),
                    coef_table::fmt_g(s.max_w, 10),
                );
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xttab(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut pvar_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pvar = self.resolve_xt_panel_var(pvar_opt.as_deref())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&var_str);
        if vars.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        if vars.len() > 1 {
            return Err(rc_err(103, "too many variables specified"));
        }
        let res = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&pvar)?;
            let vcol = ds.column_index(&vars[0])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            compute_xttab(ds, pcol, vcol, &mask)
        };

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("n_panels".to_string(), Cell::Number(res.n_panels as f64));
        let k = res.rows.len();
        let mut mat_data = Vec::with_capacity(k * 5);
        for row in &res.rows {
            mat_data.push(row.overall_freq as f64);
            mat_data.push(row.overall_pct);
            mat_data.push(row.between_freq as f64);
            mat_data.push(row.between_pct);
            mat_data.push(row.within_pct);
        }
        self.r_matrices.insert(
            "results".to_string(),
            StataMatrix {
                rows: k,
                cols: 5,
                data: mat_data,
                row_names: res.rows.iter().map(|r| r.label.clone()).collect(),
                col_names: vec![
                    "o_freq".into(),
                    "o_pct".into(),
                    "b_freq".into(),
                    "b_pct".into(),
                    "w_pct".into(),
                ],
                row_eqs: vec![String::new(); k],
                col_eqs: vec![String::new(); 5],
            },
        );

        if !quiet {
            println!();
            println!(
                "{:>14} | {:>16} {:>16} {:>10}",
                "", "Overall", "Between", "Within"
            );
            println!(
                "{:>14} | {:>7} {:>8} {:>7} {:>8} {:>10}",
                res.var_name, "Freq.", "Percent", "Freq.", "Percent", "Percent"
            );
            println!("{:-<15}+{:-<46}", "", "");
            for row in &res.rows {
                println!(
                    "{:>14} | {:>7} {:>8.2} {:>7} {:>8.2} {:>10.2}",
                    row.label,
                    row.overall_freq,
                    row.overall_pct,
                    row.between_freq,
                    row.between_pct,
                    row.within_pct
                );
            }
            println!("{:-<15}+{:-<46}", "", "");
            println!(
                "{:>14} | {:>7} {:>8.2} {:>7} {:>8.2} {:>10.2}",
                "Total",
                res.total_obs,
                100.00,
                res.total_between,
                res.total_between_pct,
                res.total_within_pct
            );
            println!("{:>35}(n = {})", "", res.n_panels);
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xttrans(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut pvar_opt: Option<String> = None;
        let mut tvar_opt: Option<String> = None;
        let mut show_freq = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("freq") || opt.eq_ignore_ascii_case("f") {
                show_freq = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["t"]) {
                tvar_opt = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pvar = self.resolve_xt_panel_var(pvar_opt.as_deref())?;
        let tvar = self.resolve_xt_time_var(tvar_opt.as_deref());
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&var_str);
        if vars.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        if vars.len() > 1 {
            return Err(rc_err(103, "too many variables specified"));
        }
        let res = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&pvar)?;
            let tcol = match &tvar {
                Some(tv) if tvar_opt.is_some() => Some(ds.column_index(tv)?),
                Some(tv) => ds.variable_index(tv),
                None => None,
            };
            let vcol = ds.column_index(&vars[0])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            compute_xttrans(ds, pcol, tcol, vcol, &mask)
        };

        self.r_results.clear();
        self.r_results
            .insert("n_trans".to_string(), Cell::Number(res.n_trans as f64));
        self.r_results
            .insert("n_rows".to_string(), Cell::Number(res.labels.len() as f64));
        self.r_results
            .insert("n_cols".to_string(), Cell::Number(res.labels.len() as f64));

        if !quiet {
            let m = res.labels.len();
            println!();
            print!("{:>14} |", res.var_name);
            for lbl in &res.labels {
                print!(" {lbl:>9}");
            }
            println!("     Total");
            let rule_w = 10 * (m + 1) + 2;
            println!("{:-<15}+{:-<w$}", "", "", w = rule_w);
            for i in 0..m {
                if show_freq {
                    print!("{:>14} |", res.labels[i]);
                    for j in 0..m {
                        print!(" {:>9}", fmt_commas(res.counts[i][j]));
                    }
                    println!(" {:>9}", fmt_commas(res.row_totals[i]));
                    print!("{:>14} |", "");
                } else {
                    print!("{:>14} |", res.labels[i]);
                }
                let rt = res.row_totals[i].max(1) as f64;
                for j in 0..m {
                    let pct = 100.0 * (res.counts[i][j] as f64) / rt;
                    print!(" {pct:>9.2}");
                }
                let row_pct_tot = if res.row_totals[i] > 0 { 100.00 } else { 0.00 };
                println!(" {row_pct_tot:>9.2}");
            }
            println!("{:-<15}+{:-<w$}", "", "", w = rule_w);
            if show_freq {
                print!("{:>14} |", "Total");
                for j in 0..m {
                    print!(" {:>9}", fmt_commas(res.col_totals[j]));
                }
                println!(" {:>9}", fmt_commas(res.n_trans));
                print!("{:>14} |", "");
            } else {
                print!("{:>14} |", "Total");
            }
            let nt = res.n_trans.max(1) as f64;
            for j in 0..m {
                let pct = 100.0 * (res.col_totals[j] as f64) / nt;
                print!(" {pct:>9.2}");
            }
            println!(" {:>9.2}", 100.00);
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xtdata(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut is_fe = false;
        let mut is_be = false;
        let mut is_re = false;
        let mut clear = false;
        let mut nodouble = false;
        let mut ratio_opt: Option<f64> = None;
        let mut pvar_opt: Option<String> = None;
        let mut constant_name = "constant".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "fe" {
                is_fe = true;
            } else if low == "be" {
                is_be = true;
            } else if low == "re" {
                is_re = true;
            } else if low == "clear" {
                clear = true;
            } else if low == "nodouble" {
                nodouble = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["ratio", "r"]) {
                let r = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid ratio({inner})")))?;
                if !r.is_finite() || r < 0.0 {
                    return Err(rc_err(198, format!("invalid ratio({inner})")));
                }
                ratio_opt = Some(r);
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["constant"]) {
                constant_name = inner.trim().to_string();
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let n_modes = usize::from(is_fe) + usize::from(is_be) + usize::from(is_re);
        if n_modes == 0 {
            return Err(rc_err(198, "xtdata requires one of fe, be, or re"));
        }
        if n_modes > 1 {
            return Err(rc_err(198, "only one of fe, be, or re may be specified"));
        }
        // When variable list is specified in `xtdata`, keep non-missing complete sample for `re` only
        if self.data_changed && !clear {
            return Err(rc_err(4, "no; dataset in memory has changed since last saved"));
        }
        let pvar = self.resolve_xt_panel_var(pvar_opt.as_deref())?;
        let tvar = self.resolve_xt_time_var(None);
        let (var_str, qualifiers) = split_qualifiers(main)?;

        let new_ds_and_theta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&pvar)?;
            let tcol = tvar.as_ref().and_then(|tv| ds.variable_index(tv));
            let mask = self.selected_mask(ds, &qualifiers)?;
            let target_cols: Vec<usize> = if var_str.trim().is_empty() {
                (0..ds.variables.len())
                    .filter(|&c| {
                        c != pcol
                            && Some(c) != tcol
                            && !crate::xt::is_string_var(&ds.variables[c])
                    })
                    .collect()
            } else {
                let cols = expand_varlist_columns(ds, &var_str)?;
                for &c in &cols {
                    if crate::xt::is_string_var(&ds.variables[c]) {
                        return Err(rc_err(
                            109,
                            format!("type mismatch: {} is a string variable", ds.variables[c].name),
                        ));
                    }
                }
                cols
            };
            let _idx = crate::xt::build_panel_index(ds, pcol, tcol, &mask);

            let mut out = ds.clone();
            let mut thetas: Vec<f64> = Vec::new();

            if is_be {
                let mut keep_cols = vec![pcol];
                for &c in &target_cols {
                    if !keep_cols.contains(&c) {
                        keep_cols.push(c);
                    }
                }
                // Stata's `xtdata varlist, be` drops observations missing on ANY
                // numeric variable in varlist before computing panel means.
                let be_rows: Vec<bool> = (0..ds.row_count())
                    .map(|r| {
                        mask[r]
                            && !ds.rows[r][pcol].is_missing()
                            && target_cols.iter().all(|&c| {
                                crate::xt::is_string_var(&ds.variables[c])
                                    || ds.rows[r][c].as_number().is_some()
                            })
                    })
                    .collect();
                let be_idx = crate::xt::build_panel_index(ds, pcol, tcol, &be_rows);
                let mut new_rows = Vec::with_capacity(be_idx.panels.len());
                for (_, grp) in &be_idx.panels {
                    if grp.is_empty() {
                        continue;
                    }
                    let mut row = ds.rows[grp[0]].clone();
                    for &c in &target_cols {
                        if crate::xt::is_string_var(&ds.variables[c]) {
                            continue;
                        }
                        let mut sum = 0.0;
                        let mut cnt = 0usize;
                        for &r in grp {
                            if let Some(v) = ds.rows[r][c].as_number() {
                                sum += v;
                                cnt += 1;
                            }
                        }
                        row[c] = if cnt > 0 {
                            Cell::Number(sum / cnt as f64)
                        } else {
                            Cell::Missing
                        };
                    }
                    new_rows.push(row);
                }
                out.rows = new_rows;
                for &c in &target_cols {
                    if !nodouble && !crate::xt::is_string_var(&ds.variables[c]) {
                        out.variables[c].storage_type = VariableType::Double;
                    }
                }
                out.retain_variables(&keep_cols)?;
            } else if is_fe {
                // Stata's `xtdata, fe` applies casewise deletion across all variables
                // being converted before computing grand and panel means.
                let complete_rows: Vec<bool> = (0..ds.row_count())
                    .map(|r| {
                        mask[r]
                            && !ds.rows[r][pcol].is_missing()
                            && target_cols.iter().all(|&c| {
                                crate::xt::is_string_var(&ds.variables[c])
                                    || ds.rows[r][c].as_number().is_some()
                            })
                    })
                    .collect();
                let c_idx = crate::xt::build_panel_index(ds, pcol, tcol, &complete_rows);
                for &c in &target_cols {
                    if crate::xt::is_string_var(&ds.variables[c]) {
                        continue;
                    }
                    if !nodouble {
                        out.variables[c].storage_type = VariableType::Double;
                    }
                    let mut g_sum = 0.0;
                    let mut g_cnt = 0usize;
                    for &r in &c_idx.rows {
                        if let Some(v) = ds.rows[r][c].as_number() {
                            g_sum += v;
                            g_cnt += 1;
                        }
                    }
                    let grand = if g_cnt > 0 { g_sum / g_cnt as f64 } else { 0.0 };
                    for (_, grp) in &c_idx.panels {
                        let mut p_sum = 0.0;
                        let mut p_cnt = 0usize;
                        for &r in grp {
                            if let Some(v) = ds.rows[r][c].as_number() {
                                p_sum += v;
                                p_cnt += 1;
                            }
                        }
                        let pm = if p_cnt > 0 { p_sum / p_cnt as f64 } else { 0.0 };
                        for &r in grp {
                            if let Some(v) = ds.rows[r][c].as_number() {
                                out.rows[r][c] = Cell::Number(v - pm + grand);
                            }
                        }
                    }
                }
                let mut kept_rows = Vec::with_capacity(c_idx.rows.len());
                for (r, &keep) in complete_rows.iter().enumerate() {
                    if keep {
                        kept_rows.push(out.rows[r].clone());
                    }
                }
                out.rows = kept_rows;
                if !var_str.trim().is_empty() {
                    let mut keep_cols = vec![pcol];
                    if let Some(tc) = tcol {
                        if !keep_cols.contains(&tc) {
                            keep_cols.push(tc);
                        }
                    }
                    for &c in &target_cols {
                        if !keep_cols.contains(&c) {
                            keep_cols.push(c);
                        }
                    }
                    out.retain_variables(&keep_cols)?;
                }
            } else {
                // Random-effects quasi-demeaning: x_it - theta_i * xbar_i
                // Using Stata convention: ratio = sigma_u / sigma_e (or estimated via Swamy-Arora if omitted).
                let ratio = ratio_opt.ok_or_else(|| rc_err(198, "option ratio() required"))?;
                let ratio_sq = ratio * ratio;
                // Identify listwise complete sample across target vars when varlist omitted
                let complete_rows: Vec<bool> = (0..ds.row_count())
                    .map(|r| {
                        mask[r]
                            && !ds.rows[r][pcol].is_missing()
                            && target_cols.iter().all(|&c| {
                                crate::xt::is_string_var(&ds.variables[c])
                                    || ds.rows[r][c].as_number().is_some()
                            })
                    })
                    .collect();
                let c_idx = crate::xt::build_panel_index(ds, pcol, tcol, &complete_rows);
                // Compute panel-specific theta_i using listwise T_i
                let mut row_theta = vec![f64::NAN; ds.row_count()];
                for (_, grp) in &c_idx.panels {
                    let ti = grp.len() as f64;
                    let theta_i = 1.0 - 1.0 / (1.0 + ti * ratio_sq).sqrt();
                    thetas.push(theta_i);
                    for &r in grp {
                        row_theta[r] = theta_i;
                    }
                }
                for &c in &target_cols {
                    if crate::xt::is_string_var(&ds.variables[c]) {
                        continue;
                    }
                    if !nodouble {
                        out.variables[c].storage_type = VariableType::Double;
                    }
                    for (_, grp) in &c_idx.panels {
                        let ti = grp.len() as f64;
                        let theta_i = 1.0 - 1.0 / (1.0 + ti * ratio_sq).sqrt();
                        let pm = grp
                            .iter()
                            .filter_map(|&r| ds.rows[r][c].as_number())
                            .sum::<f64>()
                            / ti.max(1.0);
                        for &r in grp {
                            if let Some(v) = ds.rows[r][c].as_number() {
                                out.rows[r][c] = Cell::Number(v - theta_i * pm);
                            }
                        }
                    }
                }
                // Filter to complete rows if we have incomplete rows
                let const_vals: Vec<Cell> = row_theta
                    .iter()
                    .map(|&th| {
                        if th.is_finite() {
                            Cell::Number(1.0 - th)
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                let mut kept_names: Vec<String> = Vec::new();
                if var_str.trim().is_empty() {
                    if out.variable_index(&constant_name).is_some() {
                        return Err(rc_err(
                            110,
                            format!("variable {constant_name} already defined"),
                        ));
                    }
                } else {
                    kept_names.push(ds.variables[pcol].name.clone());
                    if let Some(tc) = tcol {
                        let tn = ds.variables[tc].name.clone();
                        if !kept_names.iter().any(|n| n.eq_ignore_ascii_case(&tn)) {
                            kept_names.push(tn);
                        }
                    }
                    for &c in &target_cols {
                        let nm = ds.variables[c].name.clone();
                        if !kept_names.iter().any(|n| n.eq_ignore_ascii_case(&nm)) {
                            kept_names.push(nm);
                        }
                    }
                    if kept_names.iter().any(|n| n.eq_ignore_ascii_case(&constant_name)) {
                        return Err(rc_err(
                            110,
                            format!("variable {constant_name} already defined"),
                        ));
                    }
                    kept_names.push(constant_name.clone());
                }
                let _ = out.drop_variable(&constant_name);
                let const_type = if nodouble { VariableType::Float } else { VariableType::Double };
                out.add_variable(constant_name.clone(), const_type, const_vals)?;
                // Keep only rows in complete sample (matching Stata's xtdata, re behavior)
                if c_idx.rows.len() < ds.row_count() {
                    let mut ri = 0usize;
                    out.rows.retain(|_| {
                        let keep = complete_rows[ri];
                        ri += 1;
                        keep
                    });
                }
                if !kept_names.is_empty() {
                    let keep_cols: Vec<usize> = kept_names
                        .iter()
                        .filter_map(|nm| out.variable_index(nm))
                        .collect();
                    out.retain_variables(&keep_cols)?;
                }
                thetas.sort_by(|a, b| a.total_cmp(b));
            }
            (out, thetas)
        };

        let (mut new_ds, thetas) = new_ds_and_theta;
        if is_be {
            self.time_var = None;
            new_ds.characteristics.retain(|ch| {
                !matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) || !matches!(ch.name(), "_TStvar" | "tis" | "_TSdelta")
            });
        }
        self.dataset = Some(new_ds);
        self.sync_xt_ts_after_var_drop();
        self.e_sample = None;
        self.clear_xt_sample_masks();
        if let Some(ref mut reg) = self.last_regression {
            reg.sample_mask.clear();
        }
        self.data_changed = true;
        if is_re && !quiet && !thetas.is_empty() {
            println!();
            println!("{:^50}", "theta");
            println!("{:-<50}", "");
            println!(
                "{:>9} {:>9} {:>10} {:>9} {:>9}",
                "min", "5%", "median", "95%", "max"
            );
            println!(
                "{:>9.4} {:>9.4} {:>10.4} {:>9.4} {:>9.4}",
                thetas[0],
                crate::xt::stata_quantile(&thetas, 5.0),
                crate::xt::stata_quantile(&thetas, 50.0),
                crate::xt::stata_quantile(&thetas, 95.0),
                thetas[thetas.len() - 1],
            );
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xtline(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut overlay = false;
        let mut pvar_opt: Option<String> = None;
        let mut tvar_opt: Option<String> = None;
        let mut title_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "overlay" || low == "overla" || low == "over" {
                overlay = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["t"]) {
                tvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["title", "ti"]) {
                title_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if parse_paren_option(
                &opt,
                &[
                    "tlabel", "ylabel", "xlabel", "tline", "yline", "xtitle", "ytitle",
                    "subtitle", "note", "caption", "byopts", "legend", "scheme", "name",
                    "saving", "addplot", "lcolor", "lpattern", "lwidth",
                ],
            )
            .is_some()
                || low == "nodraw"
                || low == "replace"
            {
                // accepted graph options
            } else {
                // Ignore unknown display options gracefully if gui noop, else fail cleanly
                if !self.options.allow_gui_noop {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }
        }
        let pvar = self.resolve_xt_panel_var(pvar_opt.as_deref())?;
        let tvar = self
            .resolve_xt_time_var(tvar_opt.as_deref())
            .ok_or_else(|| rc_err(459, "time variable not set"))?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let svg = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pcol = ds.column_index(&pvar)?;
            let tcol = ds.column_index(&tvar)?;
            let ycols = expand_varlist_columns(ds, &var_str)?;
            if ycols.is_empty() {
                return Err(rc_err(100, "varlist required"));
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let idx = crate::xt::build_panel_index(ds, pcol, Some(tcol), &mask);
            let mut panels = Vec::with_capacity(idx.panels.len());
            for (pk, grp) in &idx.panels {
                let ptitle = match pk {
                    crate::xt::PanelKey::Num(_, bits) => {
                        let v = f64::from_bits(*bits);
                        if let Some(s) = crate::xt::value_label_text(ds, pcol, v) {
                            s
                        } else if (v - v.round()).abs() < 1e-9 {
                            format!("{}", v.round() as i64)
                        } else {
                            format!("{v}")
                        }
                    }
                    crate::xt::PanelKey::Str(s) => s.clone(),
                };
                let mut series = Vec::with_capacity(ycols.len());
                for &yc in &ycols {
                    let mut pts = Vec::new();
                    for &r in grp {
                        if let (Some(tx), Some(yv)) =
                            (ds.rows[r][tcol].as_number(), ds.rows[r][yc].as_number())
                        {
                            pts.push((tx, yv));
                        }
                    }
                    let vlabel = if ycols.len() > 1 {
                        ds.variables[yc].name.clone()
                    } else {
                        String::new()
                    };
                    series.push((vlabel, pts));
                }
                panels.push(XtlinePanel {
                    title: ptitle,
                    series,
                });
            }
            let xtitle = if !ds.variables[tcol].label.is_empty() {
                ds.variables[tcol].label.as_str()
            } else {
                ds.variables[tcol].name.as_str()
            };
            let ytitle = if ycols.len() == 1 {
                if !ds.variables[ycols[0]].label.is_empty() {
                    ds.variables[ycols[0]].label.as_str()
                } else {
                    ds.variables[ycols[0]].name.as_str()
                }
            } else {
                ""
            };
            render_xtline_svg(
                &panels,
                overlay,
                title_opt.as_deref(),
                xtitle,
                ytitle,
                &ds.variables[tcol].format,
            )
        };
        self.last_graph_svg = Some(svg);
        let _ = quiet;
        Ok(())
    }
}
