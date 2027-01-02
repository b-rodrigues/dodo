//! Interpreter handlers for Stata 19 `[XT]` panel unit-root (`xtunitroot`)
//! and panel cointegration (`xtcointtest`) commands.

use super::*;
use crate::output::println;
use crate::xt::tests_ur_coint::{
    cross_sectional_demean, run_breitung, run_fisher, run_hadri, run_ht, run_ips, run_kao,
    run_llc, run_pedroni, run_westerlund, DetSpec, KernelLagMode, KernelType, LagSpec,
    PanelSeries,
};
use crate::xt::build_panel_index;

fn parse_lag_spec(raw: &str, default_max: usize, allow_zero_ic: bool) -> Result<LagSpec, String> {
    let toks: Vec<&str> = raw.split_whitespace().collect();
    if toks.is_empty() {
        return Err(format!("invalid lags({raw})"));
    }
    if toks.len() == 1 {
        let n = toks[0]
            .parse::<usize>()
            .map_err(|_| rc_err(198, format!("invalid lags({raw})")))?;
        return Ok(LagSpec::Fixed(n));
    }
    let crit = toks[0].to_ascii_lowercase();
    let pmax = toks[1]
        .parse::<usize>()
        .map_err(|_| rc_err(198, format!("invalid lags({raw})")))?;
    let _ = allow_zero_ic;
    if pmax == 0 {
        return Err(rc_err(198, format!("invalid lags({raw})")));
    }
    let _ = default_max;
    match crit.as_str() {
        "aic" => Ok(LagSpec::Aic(pmax)),
        "bic" | "sic" => Ok(LagSpec::Bic(pmax)),
        "hqic" | "hq" => Ok(LagSpec::Hqic(pmax)),
        _ => Err(rc_err(198, format!("invalid lags({raw})"))),
    }
}

fn parse_kernel_spec(
    raw: &str,
    default_mode: KernelLagMode,
    allow_llc: bool,
    allow_nwest: bool,
) -> Result<(KernelType, KernelLagMode), String> {
    let cleaned = raw.replace(',', " ");
    let toks: Vec<&str> = cleaned.split_whitespace().collect();
    if toks.is_empty() {
        return Err(rc_err(198, format!("invalid kernel({raw})")));
    }
    let kern = KernelType::parse(toks[0]).map_err(|e| rc_err(198, e))?;
    if toks.len() == 1 {
        return Ok((kern, default_mode));
    }
    let arg = toks[1].to_ascii_lowercase();
    if arg == "nwest" || arg == "nw" {
        if !allow_nwest {
            return Err(rc_err(198, "kernel(..., nwest) not allowed here"));
        }
        Ok((kern, KernelLagMode::Nwest))
    } else if arg == "llc" {
        if allow_llc {
            Ok((kern, KernelLagMode::Llc))
        } else {
            Err(rc_err(198, "kernel(..., llc) not allowed here"))
        }
    } else {
        let m = arg
            .parse::<usize>()
            .map_err(|_| rc_err(198, format!("invalid kernel({raw})")))?;
        if m == 0 {
            return Err(rc_err(198, "kernel() lags must be a positive integer"));
        }
        Ok((kern, KernelLagMode::Fixed(m)))
    }
}

fn format_periods(n_t: f64) -> String {
    if (n_t - n_t.round()).abs() < 1e-9 {
        format!("{}", n_t.round() as i64)
    } else {
        format!("{n_t:.2}")
    }
}

fn row_matrix(vals: &[f64], colnames: &[&str]) -> StataMatrix {
    StataMatrix {
        rows: 1,
        cols: vals.len(),
        data: vals.to_vec(),
        row_names: vec!["r1".to_string()],
        row_eqs: vec!["_".to_string()],
        col_names: colnames.iter().map(|s| s.to_string()).collect(),
        col_eqs: vec!["_".to_string(); vals.len()],
    }
}

impl Interpreter {
    /// Extract sorted `PanelSeries` for `y_var` and optional `x_vars`, checking gaps/balance.
    fn extract_panel_series(
        &self,
        y_var: &str,
        x_vars: &[String],
        qualifiers: &Qualifiers,
        require_balanced: bool,
        require_no_gaps: bool,
    ) -> Result<(Vec<PanelSeries>, bool), String> {
        let pv = self.resolve_xt_panel_var(None)?;
        let tv = self
            .resolve_xt_time_var(None)
            .ok_or_else(|| rc_err(459, "time variable not set; use xtset panelvar timevar"))?;
        let delta = self.resolve_xt_delta();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let pcol = ds.column_index(&pv)?;
        let tcol = ds.column_index(&tv)?;
        let ts_vals = |name: &str| -> Result<Vec<Option<f64>>, String> {
            if crate::dataset::parse_ts_op(name.trim()).is_some() {
                let (_, _, v) = crate::interpreter::fin_cmds::eval_var_or_ts_col(
                    ds,
                    &tv,
                    Some(&pv),
                    delta,
                    name,
                )?;
                Ok(v)
            } else {
                let c = ds.column_index(name)?;
                if crate::interpreter::parser::is_string_type(ds.variables[c].storage_type) {
                    return Err(rc_err(109, "type mismatch"));
                }
                Ok(ds.rows.iter().map(|r| r[c].as_number()).collect())
            }
        };
        let yvals = ts_vals(y_var)?;
        let xvals: Vec<Vec<Option<f64>>> =
            x_vars.iter().map(|xv| ts_vals(xv)).collect::<Result<_, _>>()?;

        let mut mask = self.selected_mask(ds, qualifiers)?;
        for (r, keep) in mask.iter_mut().enumerate() {
            if !*keep {
                continue;
            }
            if ds.rows[r][tcol].as_number().is_none() || yvals[r].is_none() {
                *keep = false;
                continue;
            }
            for xv in &xvals {
                if xv[r].is_none() {
                    *keep = false;
                    break;
                }
            }
        }

        let idx = build_panel_index(ds, pcol, Some(tcol), &mask);
        if idx.panels.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let mut panels = Vec::with_capacity(idx.panels.len());
        let mut has_gaps = false;
        for (_, grp) in &idx.panels {
            let mut times = Vec::with_capacity(grp.len());
            let mut y = Vec::with_capacity(grp.len());
            let mut xs = vec![Vec::with_capacity(grp.len()); xvals.len()];
            for &r in grp {
                let tv_val = ds.rows[r][tcol].as_number().unwrap();
                if let Some(&prev) = times.last() {
                    let diff = tv_val - prev;
                    if diff <= 1e-12 {
                        return Err(rc_err(451, "repeated time values within panel"));
                    }
                    if diff > delta * (1.0 + 1e-6) {
                        has_gaps = true;
                    }
                }
                times.push(tv_val);
                y.push(yvals[r].unwrap());
                for (k, xv) in xvals.iter().enumerate() {
                    xs[k].push(xv[r].unwrap());
                }
            }
            panels.push(PanelSeries { times, y, xs });
        }

        if require_no_gaps && has_gaps {
            return Err(rc_err(498, "sample may not contain gaps"));
        }

        let first_t = &panels[0].times;
        let balanced = panels.iter().all(|p| {
            p.times.len() == first_t.len()
                && p.times
                    .iter()
                    .zip(first_t.iter())
                    .all(|(a, b)| (a - b).abs() <= crate::xt::time_grid_tol(*b, delta))
        });
        if require_balanced && !balanced {
            return Err(rc_err(498, "panel must be strongly balanced"));
        }

        Ok((panels, balanced))
    }

    pub(in crate::interpreter) fn exec_xtunitroot(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (head, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(&head);
        if toks.len() < 2 {
            return Err(rc_err(
                198,
                "syntax is xtunitroot {llc|ht|breitung|ips|fisher|hadri} varname [if] [in] [, options]",
            ));
        }
        if toks.len() > 2 {
            return Err(rc_err(103, "too many variables specified"));
        }
        let sub = toks[0].to_ascii_lowercase();
        let varname = toks[1].clone();

        self.r_results.clear();
        self.r_matrices.clear();

        match sub.as_str() {
            "llc" => {
                let mut trend = false;
                let mut noconstant = false;
                let mut demean = false;
                let mut lag_spec = LagSpec::Fixed(1);
                let mut kernel = KernelType::Bartlett;
                let mut kernel_lag_mode = KernelLagMode::Llc;

                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if is_noconstant_opt(&low) {
                        noconstant = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                        lag_spec = parse_lag_spec(&inner, 10, true)?;
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "kern"]) {
                        let (k, m) = parse_kernel_spec(&inner, KernelLagMode::Llc, true, true)?;
                        kernel = k;
                        kernel_lag_mode = m;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if trend && noconstant {
                    return Err(rc_err(198, "trend and noconstant may not be combined"));
                }
                let det = if noconstant {
                    DetSpec::NoConstant
                } else if trend {
                    DetSpec::Trend
                } else {
                    DetSpec::Constant
                };
                let (mut panels, _) =
                    self.extract_panel_series(&varname, &[], &qualifiers, true, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res = run_llc(&panels, det, lag_spec, kernel, kernel_lag_mode)
                    .map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Levin-Lin-Chu unit-root test for {varname}");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: Panels contain unit roots", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: Panels are stationary", res.n_t
                    );
                    println!();
                    let asymp = if det == DetSpec::NoConstant {
                        "Asymptotics: sqrt(N)/T -> 0"
                    } else {
                        "Asymptotics: N/T -> 0"
                    };
                    println!("{:<50}{asymp}", "AR parameter: Common");
                    println!(
                        "{:<50}{}",
                        if det == DetSpec::NoConstant {
                            "Panel means:  Not included"
                        } else {
                            "Panel means:  Included"
                        },
                        if demean {
                            "Cross-sectional means removed"
                        } else {
                            ""
                        }
                    );
                    println!(
                        "Time trend:   {}",
                        if det == DetSpec::Trend {
                            "Included"
                        } else {
                            "Not included"
                        }
                    );
                    println!();
                    match lag_spec {
                        LagSpec::Fixed(k) => {
                            let lbl = if k == 1 { "lag" } else { "lags" };
                            println!("ADF regressions: {k} {lbl}");
                        }
                        _ => {
                            let crit = lag_spec.method_title().unwrap_or("AIC");
                            println!(
                                "ADF regressions: {:.2} lags average (chosen by {crit})",
                                res.adf_lagm
                            );
                        }
                    }
                    match kernel_lag_mode {
                        KernelLagMode::Fixed(k) => {
                            let lbl = if k == 1 { "lag" } else { "lags" };
                            println!(
                                "LR variance:     {} kernel, {k} {lbl}",
                                kernel.display_title()
                            );
                        }
                        KernelLagMode::Llc => {
                            println!(
                                "LR variance:     {} kernel, {:.2} lags average (chosen by LLC)",
                                kernel.display_title(),
                                res.hac_lagm
                            );
                        }
                        KernelLagMode::Nwest => {
                            println!(
                                "LR variance:     {} kernel, {:.2} lags average (chosen by Newey-West)",
                                kernel.display_title(),
                                res.hac_lagm
                            );
                        }
                    }
                    println!("{:-<78}", "");
                    println!("{:<28}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    println!("  {:<26}{:>14.4}", "Unadjusted t", res.td);
                    println!("  {:<26}{:>14.4}{:>14.4}", "Adjusted t*", res.tds, res.p_tds);
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t as f64));
                self.r_results
                    .insert("sig_adj".to_string(), Cell::Number(res.sig_adj));
                self.r_results
                    .insert("mu_adj".to_string(), Cell::Number(res.mu_adj));
                self.r_results
                    .insert("delta".to_string(), Cell::Number(res.delta));
                self.r_results
                    .insert("se_delta".to_string(), Cell::Number(res.se_delta));
                self.r_results
                    .insert("Var_ep".to_string(), Cell::Number(res.var_ep));
                self.r_results
                    .insert("sbar".to_string(), Cell::Number(res.sbar));
                self.r_results
                    .insert("ttilde".to_string(), Cell::Number(res.ttilde));
                self.r_results.insert("td".to_string(), Cell::Number(res.td));
                self.r_results
                    .insert("p_td".to_string(), Cell::Number(res.p_td));
                self.r_results
                    .insert("tds".to_string(), Cell::Number(res.tds));
                self.r_results
                    .insert("p_tds".to_string(), Cell::Number(res.p_tds));
                self.r_results
                    .insert("hac_lagm".to_string(), Cell::Number(res.hac_lagm));
                if let Some(hl) = res.hac_lags {
                    self.r_results
                        .insert("hac_lags".to_string(), Cell::Number(hl as f64));
                }
                self.r_results
                    .insert("adf_lagm".to_string(), Cell::Number(res.adf_lagm));
                if let Some(al) = res.adf_lags {
                    self.r_results
                        .insert("adf_lags".to_string(), Cell::Number(al as f64));
                }
                self.r_results
                    .insert("test".to_string(), Cell::String("llc".to_string()));
                self.r_results.insert(
                    "hac_kernel".to_string(),
                    Cell::String(kernel.as_str().to_string()),
                );
                self.r_results.insert(
                    "hac_method".to_string(),
                    Cell::String(kernel_lag_mode.method_name().to_string()),
                );
                if let Some(am) = lag_spec.method_name() {
                    self.r_results
                        .insert("adf_method".to_string(), Cell::String(am.to_string()));
                }
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(det.as_str().to_string()),
                );
            }
            "ht" => {
                let mut trend = false;
                let mut noconstant = false;
                let mut demean = false;
                let mut altt = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if is_noconstant_opt(&low) {
                        noconstant = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if low == "altt" {
                        altt = true;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if trend && noconstant {
                    return Err(rc_err(198, "trend and noconstant may not be combined"));
                }
                let det = if noconstant {
                    DetSpec::NoConstant
                } else if trend {
                    DetSpec::Trend
                } else {
                    DetSpec::Constant
                };
                let (mut panels, _) =
                    self.extract_panel_series(&varname, &[], &qualifiers, true, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res = run_ht(&panels, det, altt).map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Harris-Tzavalis unit-root test for {varname}");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: Panels contain unit roots", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: Panels are stationary", res.n_t
                    );
                    println!();
                    println!(
                        "{:<50}Asymptotics: N -> Infinity",
                        "AR parameter: Common"
                    );
                    println!(
                        "{:<50}             T Fixed",
                        if det == DetSpec::NoConstant {
                            "Panel means:  Not included"
                        } else {
                            "Panel means:  Included"
                        }
                    );
                    println!(
                        "{:<50}{}",
                        if det == DetSpec::Trend {
                            "Time trend:   Included"
                        } else {
                            "Time trend:   Not included"
                        },
                        if demean {
                            "Cross-sectional means removed"
                        } else {
                            ""
                        }
                    );
                    println!("{:-<78}", "");
                    println!("{:<20}{:>14}{:>14}{:>14}", "", "Statistic", "z", "p-value");
                    println!("{:-<78}", "");
                    println!(
                        "  {:<18}{:>14.4}{:>14.4}{:>14.4}",
                        "rho", res.rho, res.z, res.p
                    );
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t as f64));
                self.r_results
                    .insert("rho".to_string(), Cell::Number(res.rho));
                self.r_results
                    .insert("mean_rho".to_string(), Cell::Number(res.mean_rho));
                self.r_results
                    .insert("Var_rho".to_string(), Cell::Number(res.var_rho));
                self.r_results.insert("z".to_string(), Cell::Number(res.z));
                self.r_results.insert("p".to_string(), Cell::Number(res.p));
                self.r_results
                    .insert("test".to_string(), Cell::String("ht".to_string()));
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                if altt {
                    self.r_results
                        .insert("altt".to_string(), Cell::String("altt".to_string()));
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(det.as_str().to_string()),
                );
            }
            "breitung" | "breit" => {
                let mut trend = false;
                let mut noconstant = false;
                let mut demean = false;
                let mut robust = false;
                let mut lags: usize = 0;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if is_noconstant_opt(&low) {
                        noconstant = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if low == "robust" || low == "rob" {
                        robust = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                        lags = inner
                            .trim()
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid lags({inner})")))?;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if trend && noconstant {
                    return Err(rc_err(198, "trend and noconstant may not be combined"));
                }
                let det = if noconstant {
                    DetSpec::NoConstant
                } else if trend {
                    DetSpec::Trend
                } else {
                    DetSpec::Constant
                };
                let (mut panels, _) =
                    self.extract_panel_series(&varname, &[], &qualifiers, true, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res = run_breitung(&panels, det, lags, robust).map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Breitung unit-root test for {varname}");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: Panels contain unit roots", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: Panels are stationary", res.n_t
                    );
                    println!();
                    println!(
                        "{:<50}Asymptotics: T,N -> Infinity",
                        "AR parameter: Common"
                    );
                    println!(
                        "{:<50}             sequentially",
                        if det == DetSpec::NoConstant {
                            "Panel means:  Not included"
                        } else {
                            "Panel means:  Included"
                        }
                    );
                    println!(
                        "{:<50}{}",
                        if det == DetSpec::Trend {
                            "Time trend:   Included"
                        } else {
                            "Time trend:   Not included"
                        },
                        if demean {
                            "Cross-sectional means removed"
                        } else {
                            ""
                        }
                    );
                    if lags == 0 {
                        println!("Prewhitening: Not performed");
                    } else {
                        println!("Prewhitening: {lags} lags");
                    }
                    println!("{:-<78}", "");
                    println!("{:<28}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    if let (Some(lr), Some(plr)) = (res.lrobust, res.p_lrobust) {
                        println!("  {:<26}{:>14.4}{:>14.4}", "lambda*", lr, plr);
                        println!("{:-<78}", "");
                        println!("  * Lambda robust to cross-sectional correlation");
                    } else {
                        println!("  {:<26}{:>14.4}{:>14.4}", "lambda", res.lambda, res.p);
                        println!("{:-<78}", "");
                    }
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t as f64));
                self.r_results
                    .insert("lambda".to_string(), Cell::Number(res.lambda));
                self.r_results.insert("p".to_string(), Cell::Number(res.p));
                if let (Some(lr), Some(plr)) = (res.lrobust, res.p_lrobust) {
                    self.r_results
                        .insert("lrobust".to_string(), Cell::Number(lr));
                    self.r_results
                        .insert("p_lrobust".to_string(), Cell::Number(plr));
                    self.r_results
                        .insert("robust".to_string(), Cell::String("robust".to_string()));
                }
                self.r_results
                    .insert("lags".to_string(), Cell::Number(res.lags as f64));
                self.r_results
                    .insert("test".to_string(), Cell::String("breitung".to_string()));
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(det.as_str().to_string()),
                );
            }
            "ips" => {
                let mut trend = false;
                let mut demean = false;
                let mut lag_spec: Option<LagSpec> = None;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                        let ls = parse_lag_spec(&inner, 8, true)?;
                        match ls {
                            LagSpec::Fixed(k) if k > 8 => {
                                return Err(rc_err(
                                    198,
                                    "lags() may not exceed 8 for xtunitroot ips",
                                ));
                            }
                            LagSpec::Aic(pmax) | LagSpec::Bic(pmax) | LagSpec::Hqic(pmax)
                                if pmax > 8 =>
                            {
                                return Err(rc_err(
                                    198,
                                    "maximum lags may not exceed 8 for xtunitroot ips",
                                ));
                            }
                            _ => {}
                        }
                        lag_spec = Some(ls);
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let det = if trend {
                    DetSpec::Trend
                } else {
                    DetSpec::Constant
                };
                let (mut panels, _) =
                    self.extract_panel_series(&varname, &[], &qualifiers, false, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res = run_ips(&panels, det, lag_spec).map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Im-Pesaran-Shin unit-root test for {varname}");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: All panels contain unit roots", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: Some panels are stationary",
                        format_periods(res.n_t)
                    );
                    println!();
                    println!(
                        "{:<50}Asymptotics: T,N -> Infinity",
                        "AR parameter: Panel-specific"
                    );
                    println!(
                        "{:<50}             sequentially",
                        "Panel means:  Included"
                    );
                    println!(
                        "{:<50}{}",
                        if trend {
                            "Time trend:   Included"
                        } else {
                            "Time trend:   Not included"
                        },
                        if demean {
                            "Cross-sectional means removed"
                        } else {
                            ""
                        }
                    );
                    match lag_spec {
                        None => println!("ADF regressions: No lags included"),
                        Some(LagSpec::Fixed(k)) => println!("ADF regressions: {k} lags"),
                        Some(ls) => {
                            let crit = ls.method_title().unwrap_or("AIC");
                            println!(
                                "ADF regressions: {:.2} lags average (chosen by {crit})",
                                res.lagm.unwrap_or(0.0)
                            );
                        }
                    }
                    println!("{:-<78}", "");
                    if let (Some(wt), Some(pwt)) = (res.wtbar, res.p_wtbar) {
                        println!("{:<28}{:>14}{:>14}", "", "Statistic", "p-value");
                        println!("{:-<78}", "");
                        println!("  {:<26}{:>14.4}{:>14.4}", "W-t-bar", wt, pwt);
                    } else {
                        println!(
                            "{:<20}{:>12}{:>12}  Fixed-N exact critical values",
                            "", "Statistic", "p-value"
                        );
                        println!(
                            "{:<44}{:>10}{:>10}{:>10}",
                            "", "1%", "5%", "10%"
                        );
                        println!("{:-<78}", "");
                        if let (Some(tb), Some(c1), Some(c5), Some(c10)) =
                            (res.tbar, res.cv_1, res.cv_5, res.cv_10)
                        {
                            println!(
                                "  {:<18}{:>12.4}{:>12}{:>10.3}{:>10.3}{:>10.3}",
                                "t-bar", tb, "", c1, c5, c10
                            );
                        } else if let Some(tb) = res.tbar {
                            println!("  {:<18}{:>12.4}", "t-bar", tb);
                        }
                        if let Some(ttb) = res.ttildebar {
                            println!("  {:<18}{:>12.4}", "t-tilde-bar", ttb);
                        }
                        if let (Some(ztb), Some(pztb)) = (res.zttildebar, res.p_zttildebar) {
                            println!("  {:<18}{:>12.4}{:>12.4}", "Z-t-tilde-bar", ztb, pztb);
                        }
                    }
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t));
                if let Some(v) = res.tbar {
                    self.r_results.insert("tbar".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.cv_1 {
                    self.r_results.insert("cv_1".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.cv_5 {
                    self.r_results.insert("cv_5".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.cv_10 {
                    self.r_results.insert("cv_10".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.zt {
                    self.r_results.insert("zt".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.ttildebar {
                    self.r_results
                        .insert("ttildebar".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.zttildebar {
                    self.r_results
                        .insert("zttildebar".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.p_zttildebar {
                    self.r_results
                        .insert("p_zttildebar".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.wtbar {
                    self.r_results.insert("wtbar".to_string(), Cell::Number(v));
                }
                if let Some(v) = res.p_wtbar {
                    self.r_results
                        .insert("p_wtbar".to_string(), Cell::Number(v));
                }
                if let Some(l) = res.lags {
                    self.r_results
                        .insert("lags".to_string(), Cell::Number(l as f64));
                }
                if let Some(lm) = res.lagm {
                    self.r_results.insert("lagm".to_string(), Cell::Number(lm));
                }
                self.r_results
                    .insert("test".to_string(), Cell::String("ips".to_string()));
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                if let Some(ls) = lag_spec {
                    if let Some(am) = ls.method_name() {
                        self.r_results
                            .insert("adf_method".to_string(), Cell::String(am.to_string()));
                    }
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(det.as_str().to_string()),
                );
            }
            "fisher" => {
                let mut use_dfuller = false;
                let mut use_pperron = false;
                let mut demean = false;
                let mut trend = false;
                let mut drift = false;
                let mut noconstant = false;
                let mut lags: Option<usize> = None;
                let mut passed_opts: Vec<String> = Vec::new();
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "dfuller" || low == "dfull" || low == "df" {
                        use_dfuller = true;
                    } else if low == "pperron" || low == "pperr" || low == "pp" {
                        use_pperron = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if low == "trend" {
                        trend = true;
                        passed_opts.push("trend".to_string());
                    } else if low == "drift" {
                        drift = true;
                        passed_opts.push("drift".to_string());
                    } else if is_noconstant_opt(&low) {
                        noconstant = true;
                        passed_opts.push("noconstant".to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                        let l = inner
                            .trim()
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid lags({inner})")))?;
                        lags = Some(l);
                        passed_opts.push(format!("lags({l})"));
                    } else if low == "regress" || low == "reg" {
                        // accepted, no effect
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if use_dfuller == use_pperron {
                    return Err(rc_err(
                        198,
                        "xtunitroot fisher requires exactly one of dfuller or pperron",
                    ));
                }
                let lags = lags.ok_or_else(|| {
                    rc_err(198, "xtunitroot fisher requires lags(#)")
                })?;
                if trend && noconstant {
                    return Err(rc_err(198, "trend and noconstant may not be combined"));
                }
                if drift && use_pperron {
                    return Err(rc_err(198, "option drift not allowed with pperron"));
                }
                if drift && (trend || noconstant) {
                    return Err(rc_err(
                        198,
                        "option drift may not be combined with trend or noconstant",
                    ));
                }
                let det = if noconstant {
                    DetSpec::NoConstant
                } else if trend {
                    DetSpec::Trend
                } else {
                    DetSpec::Constant
                };
                let delta = self.resolve_xt_delta();
                let (mut panels, _) =
                    self.extract_panel_series(&varname, &[], &qualifiers, false, false)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res = run_fisher(&panels, use_pperron, det, drift, lags, delta)
                    .map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Fisher-type unit-root test for {varname}");
                    println!(
                        "Based on {}",
                        if use_pperron {
                            "Phillips-Perron tests"
                        } else {
                            "augmented Dickey-Fuller tests"
                        }
                    );
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: All panels contain unit roots", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: At least one panel is stationary",
                        format_periods(res.n_t)
                    );
                    println!();
                    println!(
                        "{:<50}Asymptotics: T -> Infinity",
                        "AR parameter: Panel-specific"
                    );
                    println!(
                        "{}",
                        if noconstant {
                            "Panel means:  Not included"
                        } else {
                            "Panel means:  Included"
                        }
                    );
                    println!(
                        "{:<50}{}",
                        if trend {
                            "Time trend:   Included"
                        } else {
                            "Time trend:   Not included"
                        },
                        if demean {
                            "Cross-sectional means removed"
                        } else {
                            ""
                        }
                    );
                    if drift {
                        println!(
                            "{:<50}ADF regressions: {lags} lags",
                            "Drift term:   Included"
                        );
                    } else if use_pperron {
                        println!("Newey-West lags: {lags} lags");
                    } else {
                        println!("ADF regressions: {lags} lags");
                    }
                    println!("{:-<78}", "");
                    println!("{:<36}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    let p_lbl = format!("Inverse chi-squared({})", res.df_p);
                    let l_lbl = format!("Inverse logit t({})", res.df_l);
                    println!(
                        "  {:<28}{:<6}{:>14.4}{:>14.4}",
                        p_lbl, "P", res.p_stat, res.p_p
                    );
                    println!(
                        "  {:<28}{:<6}{:>14.4}{:>14.4}",
                        "Inverse normal", "Z", res.z_stat, res.p_z
                    );
                    println!(
                        "  {:<28}{:<6}{:>14.4}{:>14.4}",
                        l_lbl, "L*", res.l_stat, res.p_l
                    );
                    println!(
                        "  {:<28}{:<6}{:>14.4}{:>14.4}",
                        "Modified inv. chi-squared", "Pm", res.pm_stat, res.p_pm
                    );
                    println!("{:-<78}", "");
                    println!("  P statistic requires number of panels to be finite.");
                    println!("  Other statistics are suitable for finite or infinite number of panels.");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t));
                self.r_results
                    .insert("P".to_string(), Cell::Number(res.p_stat));
                self.r_results
                    .insert("df_P".to_string(), Cell::Number(res.df_p as f64));
                self.r_results
                    .insert("p_P".to_string(), Cell::Number(res.p_p));
                self.r_results
                    .insert("Z".to_string(), Cell::Number(res.z_stat));
                self.r_results
                    .insert("p_Z".to_string(), Cell::Number(res.p_z));
                self.r_results
                    .insert("L".to_string(), Cell::Number(res.l_stat));
                self.r_results
                    .insert("df_L".to_string(), Cell::Number(res.df_l as f64));
                self.r_results
                    .insert("p_L".to_string(), Cell::Number(res.p_l));
                self.r_results
                    .insert("Pm".to_string(), Cell::Number(res.pm_stat));
                self.r_results
                    .insert("p_Pm".to_string(), Cell::Number(res.p_pm));
                self.r_results
                    .insert("test".to_string(), Cell::String("fisher".to_string()));
                self.r_results.insert(
                    "urtest".to_string(),
                    Cell::String(if use_pperron { "pperron" } else { "dfuller" }.to_string()),
                );
                self.r_results.insert(
                    "options".to_string(),
                    Cell::String(passed_opts.join(" ")),
                );
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
            }
            "hadri" => {
                let mut trend = false;
                let mut demean = false;
                let mut robust = false;
                let mut kernel_opt: Option<(KernelType, usize)> = None;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if low == "robust" || low == "rob" {
                        robust = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "kern"]) {
                        let (k, m) = parse_kernel_spec(&inner, KernelLagMode::Fixed(1), false, false)?;
                        let lags = match m {
                            KernelLagMode::Fixed(v) => v,
                            _ => {
                                return Err(rc_err(198, "kernel() requires a positive integer lag"))
                            }
                        };
                        kernel_opt = Some((k, lags));
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let (mut panels, _) =
                    self.extract_panel_series(&varname, &[], &qualifiers, true, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res =
                    run_hadri(&panels, trend, robust, kernel_opt).map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Hadri LM test for {varname}");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: All panels are stationary", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: Some panels contain unit roots", res.n_t
                    );
                    println!();
                    println!(
                        "{:<50}Asymptotics: T, N -> Infinity",
                        if trend {
                            "Time trend:         Included"
                        } else {
                            "Time trend:         Not included"
                        }
                    );
                    println!(
                        "{:<50}             sequentially",
                        if robust || kernel_opt.is_some() {
                            "Heteroskedasticity: Robust"
                        } else {
                            "Heteroskedasticity: Not robust"
                        }
                    );
                    if let Some((kern, m)) = kernel_opt {
                        let lbl = if m == 1 { "lag" } else { "lags" };
                        let lr_str =
                            format!("LR variance:        {} kernel, {m} {lbl}", kern.display_title());
                        println!(
                            "{lr_str:<50}{}",
                            if demean {
                                "Cross-sectional means removed"
                            } else {
                                ""
                            }
                        );
                    } else if demean {
                        println!("{:<50}Cross-sectional means removed", "");
                    }
                    println!("{:-<78}", "");
                    println!("{:<28}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    println!("  {:<26}{:>14.4}{:>14.4}", "z", res.z, res.p);
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t as f64));
                self.r_results
                    .insert("mu".to_string(), Cell::Number(res.mu));
                self.r_results
                    .insert("var".to_string(), Cell::Number(res.var));
                self.r_results.insert("z".to_string(), Cell::Number(res.z));
                self.r_results.insert("p".to_string(), Cell::Number(res.p));
                if let Some(m) = res.lags {
                    self.r_results
                        .insert("lags".to_string(), Cell::Number(m as f64));
                }
                self.r_results
                    .insert("test".to_string(), Cell::String("hadri".to_string()));
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                if robust {
                    self.r_results
                        .insert("robust".to_string(), Cell::String("robust".to_string()));
                }
                if let Some((kern, _)) = kernel_opt {
                    self.r_results.insert(
                        "kernel".to_string(),
                        Cell::String(kern.as_str().to_string()),
                    );
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(if trend { "trend" } else { "constant" }.to_string()),
                );
            }
            other => {
                return Err(rc_err(198, format!("unknown xtunitroot test: {other}")));
            }
        }
        Ok(())
    }

    pub(in crate::interpreter) fn exec_xtcointtest(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (head, qualifiers) = split_qualifiers(main)?;
        let toks = split_names(&head);
        if toks.len() < 3 {
            return Err(rc_err(
                198,
                "syntax is xtcointtest {kao|pedroni|westerlund} depvar indepvars [if] [in] [, options]",
            ));
        }
        let sub = toks[0].to_ascii_lowercase();
        let depvar = toks[1].clone();
        let indepvars = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let indep_raw = toks[2..].join(" ");
            let cols = expand_varlist_columns(ds, &indep_raw)?;
            if cols.is_empty() {
                return Err(rc_err(111, "no independent variables found"));
            }
            cols.into_iter()
                .map(|c| ds.variables[c].name.clone())
                .collect::<Vec<_>>()
        };

        self.r_results.clear();
        self.r_matrices.clear();

        match sub.as_str() {
            "kao" => {
                let mut lag_spec = LagSpec::Fixed(1);
                let mut kernel = KernelType::Bartlett;
                let mut kernel_lag_mode = KernelLagMode::Nwest;
                let mut demean = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "demean" || low == "dem" {
                        demean = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                        lag_spec = parse_lag_spec(&inner, 10, false)?;
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "kern"]) {
                        let (k, m) = parse_kernel_spec(&inner, KernelLagMode::Nwest, false, true)?;
                        kernel = k;
                        kernel_lag_mode = m;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let (mut panels, _) =
                    self.extract_panel_series(&depvar, &indepvars, &qualifiers, false, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res =
                    run_kao(&panels, lag_spec, kernel, kernel_lag_mode).map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Kao test for cointegration");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: No cointegration", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: All panels are cointegrated",
                        format_periods(res.n_t)
                    );
                    println!();
                    println!("Cointegrating vector: Same");
                    println!(
                        "{:<50}Kernel:           {}",
                        "Panel means:          Included",
                        kernel.display_title()
                    );
                    let lags_lbl = match kernel_lag_mode {
                        KernelLagMode::Nwest | KernelLagMode::Llc => {
                            format!("{:.2} (Newey-West)", res.hac_lagm)
                        }
                        KernelLagMode::Fixed(k) => format!("{k}"),
                    };
                    println!(
                        "{:<50}Lags:             {lags_lbl}",
                        "Time trend:           Not included"
                    );
                    println!(
                        "{:<50}Augmented lags:   {}",
                        "AR parameter:         Same", res.adf_lags
                    );
                    if demean {
                        println!("Cross-sectional means removed");
                    }
                    println!("{:-<78}", "");
                    println!("{:<46}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    let labels = [
                        "Modified Dickey-Fuller t",
                        "Dickey-Fuller t",
                        "Augmented Dickey-Fuller t",
                        "Unadjusted modified Dickey-Fuller t",
                        "Unadjusted Dickey-Fuller t",
                    ];
                    for (i, lbl) in labels.iter().enumerate() {
                        println!("  {lbl:<44}{:>14.4}{:>14.4}", res.stats[i], res.pvals[i]);
                    }
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t));
                self.r_results
                    .insert("hac_lagm".to_string(), Cell::Number(res.hac_lagm));
                self.r_results
                    .insert("adf_lags".to_string(), Cell::Number(res.adf_lags as f64));
                self.r_results
                    .insert("test".to_string(), Cell::String("kao".to_string()));
                self.r_results.insert(
                    "hac_kernel".to_string(),
                    Cell::String(kernel.as_str().to_string()),
                );
                self.r_results.insert(
                    "hac_method".to_string(),
                    Cell::String(kernel_lag_mode.method_name().to_string()),
                );
                if let Some(am) = lag_spec.method_name() {
                    self.r_results
                        .insert("adf_method".to_string(), Cell::String(am.to_string()));
                }
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String("constant".to_string()),
                );
                let cols = ["mdf", "df", "adf", "umdf", "udf"];
                self.r_matrices
                    .insert("stats".to_string(), row_matrix(&res.stats, &cols));
                self.r_matrices
                    .insert("p".to_string(), row_matrix(&res.pvals, &cols));
            }
            "pedroni" => {
                let mut same_ar = false;
                let mut trend = false;
                let mut noconstant = false;
                let mut demean = false;
                let mut lag_spec = LagSpec::Fixed(1);
                let mut kernel = KernelType::Bartlett;
                let mut kernel_lag_mode = KernelLagMode::Nwest;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if is_noconstant_opt(&low) {
                        noconstant = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["ar"]) {
                        let a = inner.trim().to_ascii_lowercase();
                        if a == "same" {
                            same_ar = true;
                        } else if a == "panelspecific" || a == "panel" || a == "ps" {
                            same_ar = false;
                        } else {
                            return Err(rc_err(198, format!("invalid ar({inner})")));
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                        lag_spec = parse_lag_spec(&inner, 10, false)?;
                    } else if let Some(inner) = parse_paren_option(&opt, &["kernel", "kern"]) {
                        let (k, m) = parse_kernel_spec(&inner, KernelLagMode::Nwest, false, true)?;
                        kernel = k;
                        kernel_lag_mode = m;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                if trend && noconstant {
                    return Err(rc_err(198, "trend and noconstant may not be combined"));
                }
                let det = if noconstant {
                    DetSpec::NoConstant
                } else if trend {
                    DetSpec::Trend
                } else {
                    DetSpec::Constant
                };
                let (mut panels, _) =
                    self.extract_panel_series(&depvar, &indepvars, &qualifiers, false, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res = run_pedroni(&panels, det, same_ar, lag_spec, kernel, kernel_lag_mode)
                    .map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Pedroni test for cointegration");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: No cointegration", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        "Ha: All panels are cointegrated",
                        format_periods(res.n_t)
                    );
                    println!();
                    println!("Cointegrating vector: Panel specific");
                    println!(
                        "{:<50}Kernel:           {}",
                        if noconstant {
                            "Panel means:          Not included"
                        } else {
                            "Panel means:          Included"
                        },
                        kernel.display_title()
                    );
                    let lags_lbl = match kernel_lag_mode {
                        KernelLagMode::Nwest | KernelLagMode::Llc => {
                            format!("{:.2} (Newey-West)", res.hac_lagm)
                        }
                        KernelLagMode::Fixed(k) => format!("{k}"),
                    };
                    println!(
                        "{:<50}Lags:             {lags_lbl}",
                        if trend {
                            "Time trend:           Included"
                        } else {
                            "Time trend:           Not included"
                        }
                    );
                    println!(
                        "{:<50}Augmented lags:   {}",
                        if same_ar {
                            "AR parameter:         Same"
                        } else {
                            "AR parameter:         Panel specific"
                        },
                        format_periods(res.adf_lags)
                    );
                    if demean {
                        println!("Cross-sectional means removed");
                    }
                    println!("{:-<78}", "");
                    println!("{:<46}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    let labels: Vec<&str> = if same_ar {
                        vec![
                            "Modified variance ratio",
                            "Modified Phillips-Perron t",
                            "Phillips-Perron t",
                            "Augmented Dickey-Fuller t",
                        ]
                    } else {
                        vec![
                            "Modified Phillips-Perron t",
                            "Phillips-Perron t",
                            "Augmented Dickey-Fuller t",
                        ]
                    };
                    for (i, lbl) in labels.iter().enumerate() {
                        println!("  {lbl:<44}{:>14.4}{:>14.4}", res.stats[i], res.pvals[i]);
                    }
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t));
                self.r_results
                    .insert("hac_lagm".to_string(), Cell::Number(res.hac_lagm));
                self.r_results
                    .insert("adf_lags".to_string(), Cell::Number(res.adf_lags));
                self.r_results
                    .insert("test".to_string(), Cell::String("pedroni".to_string()));
                self.r_results.insert(
                    "hac_kernel".to_string(),
                    Cell::String(kernel.as_str().to_string()),
                );
                self.r_results.insert(
                    "hac_method".to_string(),
                    Cell::String(kernel_lag_mode.method_name().to_string()),
                );
                if let Some(am) = lag_spec.method_name() {
                    self.r_results
                        .insert("adf_method".to_string(), Cell::String(am.to_string()));
                }
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(det.as_str().to_string()),
                );
                let cols: Vec<&str> = if same_ar {
                    vec!["mvr", "mpp", "pp", "adf"]
                } else {
                    vec!["mpp", "pp", "adf"]
                };
                self.r_matrices
                    .insert("stats".to_string(), row_matrix(&res.stats, &cols));
                self.r_matrices
                    .insert("p".to_string(), row_matrix(&res.pvals, &cols));
            }
            "westerlund" | "wester" => {
                let mut trend = false;
                let mut demean = false;
                let mut allpanels = false;
                for opt in split_option_tokens(options) {
                    let low = opt.to_ascii_lowercase();
                    if low == "trend" {
                        trend = true;
                    } else if low == "demean" || low == "dem" {
                        demean = true;
                    } else if low == "allpanels" || low == "allpanel" || low == "all" {
                        allpanels = true;
                    } else if low == "somepanels" || low == "somepanel" || low == "some" {
                        allpanels = false;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let (mut panels, _) =
                    self.extract_panel_series(&depvar, &indepvars, &qualifiers, false, true)?;
                if demean {
                    cross_sectional_demean(&mut panels);
                }
                let res =
                    run_westerlund(&panels, trend, allpanels).map_err(|e| rc_err(498, e))?;

                if !quiet {
                    println!("Westerlund test for cointegration");
                    println!("{:-<78}", "");
                    println!(
                        "{:<50}Number of panels  = {:>8}",
                        "H0: No cointegration", res.n_g
                    );
                    println!(
                        "{:<50}Number of periods = {:>8}",
                        if allpanels {
                            "Ha: All panels are cointegrated"
                        } else {
                            "Ha: Some panels are cointegrated"
                        },
                        format_periods(res.n_t)
                    );
                    println!();
                    println!("Cointegrating vector: Panel specific");
                    println!("Panel means:          Included");
                    println!(
                        "Time trend:           {}",
                        if trend { "Included" } else { "Not included" }
                    );
                    println!(
                        "AR parameter:         {}",
                        if allpanels { "Same" } else { "Panel specific" }
                    );
                    if demean {
                        println!("Cross-sectional means removed");
                    }
                    println!("{:-<78}", "");
                    println!("{:<46}{:>14}{:>14}", "", "Statistic", "p-value");
                    println!("{:-<78}", "");
                    println!("  {:<44}{:>14.4}{:>14.4}", "Variance ratio", res.stat, res.p);
                    println!("{:-<78}", "");
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(res.n_obs as f64));
                self.r_results
                    .insert("N_g".to_string(), Cell::Number(res.n_g as f64));
                self.r_results
                    .insert("N_t".to_string(), Cell::Number(res.n_t));
                self.r_results
                    .insert("stat".to_string(), Cell::Number(res.stat));
                self.r_results.insert("p".to_string(), Cell::Number(res.p));
                self.r_results
                    .insert("test".to_string(), Cell::String("westerlund".to_string()));
                if demean {
                    self.r_results
                        .insert("demean".to_string(), Cell::String("demean".to_string()));
                }
                self.r_results.insert(
                    "deterministics".to_string(),
                    Cell::String(if trend { "trend" } else { "constant" }.to_string()),
                );
            }
            other => {
                return Err(rc_err(198, format!("unknown xtcointtest test: {other}")));
            }
        }
        Ok(())
    }
}
