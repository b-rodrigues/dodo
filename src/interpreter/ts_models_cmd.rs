//! Interpreter handlers for time-series models used by `[FIN]`:
//! `arima`, `arimasoc`, `arch`, `estat archlm`, and `predict` after `arima`/`arch`.

use std::collections::HashMap;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Cell;
use crate::errors::rc_err;
use crate::expression::format_with_stata_fmt_in_dir;
use crate::matrix::StataMatrix;
use crate::ts_models::{
    compute_archlm, compute_arimasoc, fit_arch, fit_arima, predict_arch_series,
    predict_arima_series, ArchDist, ArchFit, ArimaFit,
};

use super::fin_cmds::{
    eval_var_or_ts_col as eval_var_col_pub, make_b_v_matrices as make_bv_pub,
    make_r_table as make_rtab_pub, opt_name_and_arg as opt_name_arg_pub,
    print_multi_eq_table as print_coef_table_pub, split_top_comma as split_top_comma_pub,
    split_top_options as split_top_opts_pub,
};
use super::parser::split_qualifiers;
use super::{split_names, Interpreter};

#[derive(Debug, Clone)]
pub(crate) struct LastArimaState {
    pub(super) fit: ArimaFit,
    pub(super) depvar: String,
    pub(super) tvar: String,
    #[allow(dead_code)]
    pub(super) tfmt: String,
}

#[derive(Debug, Clone)]
pub(super) struct LastArchState {
    pub(super) fit: ArchFit,
    pub(super) depvar: String,
    pub(super) tvar: String,
    #[allow(dead_code)]
    pub(super) tfmt: String,
}

fn parse_lag_numlist(s: &str) -> Result<Vec<usize>, String> {
    let mut out = Vec::new();
    for ns in super::parse_numlist(s)? {
        let v: usize = ns.parse().map_err(|_| rc_err(198, format!("invalid lag '{ns}'")))?;
        if v == 0 {
            return Err(rc_err(198, "lag must be a positive integer"));
        }
        out.push(v);
    }
    Ok(out)
}

fn fmt_t(val: f64, tfmt: &str, cwd: &std::path::Path) -> String {
    if !tfmt.is_empty() && tfmt.starts_with('%') {
        format_with_stata_fmt_in_dir(val, tfmt, Some(cwd))
    } else {
        super::coef_table::fmt_g(val, 10)
    }
}

impl Interpreter {
    pub(super) fn exec_arima(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmdline = format!("arima {}", rest.trim());
        let (main, options_raw) = split_top_comma_pub(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let tvar = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "time variable not set; use tsset"))?;

        let mut ar_lags = Vec::new();
        let mut ma_lags = Vec::new();
        let mut d_order = 0usize;
        let mut noconstant = false;
        let mut level = self.level;
        let mut max_iter = 300usize;

        for tok in split_top_opts_pub(options_raw) {
            let (nm, arg) = opt_name_arg_pub(&tok);
            match nm.as_str() {
                "ar" => {
                    if let Some(s) = arg {
                        ar_lags = parse_lag_numlist(&s)?;
                    }
                }
                "ma" => {
                    if let Some(s) = arg {
                        ma_lags = parse_lag_numlist(&s)?;
                    }
                }
                "arima" => {
                    if let Some(s) = arg {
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
                "level" | "l" => {
                    if let Some(s) = arg {
                        level = s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({s})")))?;
                    }
                }
                "iterate" | "iter" => {
                    if let Some(s) = arg {
                        max_iter = s.parse::<usize>().unwrap_or(300).max(1);
                    }
                }
                "nolog" | "log" | "condition" => {}
                "vce" => {}
                other => return Err(rc_err(198, format!("option {other} not allowed in arima"))),
            }
        }

        let (depvar, exog_names, y_vec, exog_mat, sample_mask, tmin, tmax, tfmt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let toks = split_names(&var_part);
            if toks.is_empty() {
                return Err(rc_err(198, "arima requires a dependent variable"));
            }
            let dep_tok = if d_order > 0 && !toks[0].contains('.') {
                format!("D{d_order}.{}", toks[0])
            } else {
                toks[0].clone()
            };
            let (depvar, _, y_all) = eval_var_col_pub(ds, &tvar, &dep_tok)?;
            let mut exog_cols = Vec::new();
            let mut exog_names = Vec::new();
            for t in &toks[1..] {
                let (en, _, ev) = eval_var_col_pub(ds, &tvar, t)?;
                exog_names.push(en);
                exog_cols.push(ev);
            }
            let t_col = ds.column_index(&tvar)?;
            let tfmt = ds.variables[t_col].format.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut order = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                let Some(yv) = y_all[r] else { continue; };
                let mut erow = Vec::with_capacity(exog_cols.len());
                let mut ok = true;
                for ec in &exog_cols {
                    match ec[r] { Some(v) => erow.push(v), None => { ok = false; break; } }
                }
                if ok {
                    order.push((tv, r, yv, erow));
                }
            }
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            if order.len() < 3 {
                return Err(rc_err(2000, "insufficient observations for arima"));
            }
            let tmin = order.first().unwrap().0;
            let tmax = order.last().unwrap().0;
            let mut sample_mask = vec![false; ds.row_count()];
            let mut y_vec = Vec::with_capacity(order.len());
            let mut exog_mat = Vec::with_capacity(order.len());
            for (_, r, yv, er) in order {
                sample_mask[r] = true;
                y_vec.push(yv);
                exog_mat.push(er);
            }
            (depvar, exog_names, y_vec, exog_mat, sample_mask, tmin, tmax, tfmt)
        };

        let fit = fit_arima(&depvar, &y_vec, &exog_names, &exog_mat, d_order, &ar_lags, &ma_lags, !noconstant, max_iter)
            .map_err(|e| rc_err(498, e))?;

        let (b_mat, v_mat) = make_bv_pub(&fit.b, &fit.v, &fit.param_labels);
        let r_tab = make_rtab_pub(&fit.b, &fit.v, &fit.param_labels, level, None);

        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String("arima".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(cmdline));
        self.e_results.insert("depvar".to_string(), Cell::String(depvar.clone()));
        self.e_results.insert("N".to_string(), Cell::Number(fit.n_obs as f64));
        self.e_results.insert("k".to_string(), Cell::Number(fit.k_params as f64));
        self.e_results.insert("df_m".to_string(), Cell::Number(fit.df_m as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(fit.ll));
        self.e_results.insert("sigma".to_string(), Cell::Number(fit.sigma));
        self.e_results.insert("chi2".to_string(), Cell::Number(fit.wald_chi2));
        self.e_results.insert("p".to_string(), Cell::Number(fit.wald_p));
        self.e_results.insert("tmin".to_string(), Cell::Number(tmin));
        self.e_results.insert("tmax".to_string(), Cell::Number(tmax));
        self.e_results.insert("ar_max".to_string(), Cell::Number(ar_lags.iter().copied().max().unwrap_or(0) as f64));
        self.e_results.insert("ma_max".to_string(), Cell::Number(ma_lags.iter().copied().max().unwrap_or(0) as f64));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_sample = Some(sample_mask);
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for (j, (eq, col)) in fit.param_labels.iter().enumerate() {
            let key = format!("{eq}:{col}");
            bmap.insert(key.clone(), fit.b[j]);
            semap.insert(key, fit.v[j][j].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.last_regression = None;
        self.last_capm = None;
        self.last_arch = None;
        self.last_arima = Some(LastArimaState {
            fit: fit.clone(),
            depvar: depvar.clone(),
            tvar,
            tfmt: tfmt.clone(),
        });
        self.r_matrices.insert("table".to_string(), r_tab);

        if !quiet && !self.options.quiet {
            println!("ARIMA regression");
            println!(
                "Sample: {} thru {:<20}Number of obs   = {:>10}",
                fmt_t(tmin, &tfmt, &self.cwd),
                fmt_t(tmax, &tfmt, &self.cwd),
                fit.n_obs
            );
            if fit.df_m > 0 {
                println!("{:>44}Wald chi2({:<2})   = {:>10.2}", "", fit.df_m, fit.wald_chi2);
            }
            println!(
                "Log likelihood = {:<27.3}Prob > chi2     = {:>10.4}",
                fit.ll,
                if fit.df_m > 0 { fit.wald_p } else { f64::NAN }
            );
            // Display labels matching Stata's L1./L2. and /sigma formatting
            let disp_labels: Vec<(String, String)> = fit
                .param_labels
                .iter()
                .map(|(eq, col)| {
                    if eq == "ARMA" {
                        if let Some(lag_s) = col.strip_suffix(".ar") {
                            ("ARMA ar".to_string(), format!("{lag_s}."))
                        } else if let Some(lag_s) = col.strip_suffix(".ma") {
                            ("ARMA ma".to_string(), format!("{lag_s}."))
                        } else {
                            (eq.clone(), col.clone())
                        }
                    } else if eq == "/" && col == "sigma" {
                        ("".to_string(), "/sigma".to_string())
                    } else {
                        (eq.clone(), col.clone())
                    }
                })
                .collect();
            print_coef_table_pub(&fit.b, &fit.v, &disp_labels, level, "OPG", "z", None, false, &depvar);
            println!("Note: The test of the variance against zero is one sided, and the two-sided");
            println!("      confidence interval is truncated at zero.");
        }
        Ok(())
    }

    pub(super) fn exec_predict_arima(&mut self, rest: &str) -> Result<(), String> {
        let st = self
            .last_arima
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_raw) = split_top_comma_pub(rest.trim());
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
        for tok in split_top_opts_pub(opts_raw) {
            let (nm, _) = opt_name_arg_pub(&tok);
            match nm.as_str() {
                "xb" | "y" => want_resid = false,
                "residuals" | "residual" | "resid" | "res" => want_resid = true,
                _ => {}
            }
        }

        let cells = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let t_col = ds.column_index(&st.tvar)?;
            let (_, _, y_all_raw) = eval_var_col_pub(ds, &st.tvar, &st.depvar)?;
            let mut exog_cols = Vec::new();
            for en in &st.fit.exog_names {
                exog_cols.push(eval_var_col_pub(ds, &st.tvar, en)?.2);
            }
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .filter_map(|r| ds.rows[r][t_col].as_number().map(|tv| (tv, r)))
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let y_ord: Vec<f64> = order.iter().map(|&(_, r)| y_all_raw[r].unwrap_or(f64::NAN)).collect();
            let exog_ord: Vec<Vec<f64>> = order
                .iter()
                .map(|&(_, r)| exog_cols.iter().map(|ec| ec[r].unwrap_or(f64::NAN)).collect())
                .collect();
            let (preds, _ses) = predict_arima_series(&st.fit, &y_ord, &exog_ord);
            let mut out = vec![Cell::Missing; ds.row_count()];
            for (pos, &(_, r)) in order.iter().enumerate() {
                if !mask[r] { continue; }
                let val = if want_resid {
                    if y_ord[pos].is_finite() { y_ord[pos] - preds[pos] } else { f64::NAN }
                } else {
                    preds[pos]
                };
                if val.is_finite() {
                    out[r] = Cell::Number(val);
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

    pub(super) fn exec_arimasoc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_top_comma_pub(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let tvar = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "time variable not set; use tsset"))?;

        let mut max_ar = 2usize;
        let mut max_ma = 2usize;
        let mut n_override: Option<usize> = None;
        let mut noconstant = false;
        for tok in split_top_opts_pub(options_raw) {
            let (nm, arg) = opt_name_arg_pub(&tok);
            match nm.as_str() {
                "maxar" => {
                    if let Some(s) = arg {
                        max_ar = s.parse().map_err(|_| rc_err(198, format!("invalid maxar({s})")))?;
                    }
                }
                "maxma" => {
                    if let Some(s) = arg {
                        max_ma = s.parse().map_err(|_| rc_err(198, format!("invalid maxma({s})")))?;
                    }
                }
                "n" => {
                    if let Some(s) = arg {
                        n_override = Some(s.parse().map_err(|_| rc_err(198, format!("invalid n({s})")))?);
                    }
                }
                "arimaopts" => {
                    if let Some(inner) = arg {
                        for ao in split_top_opts_pub(&inner) {
                            if ao.eq_ignore_ascii_case("noconstant") || ao.eq_ignore_ascii_case("nocons") {
                                noconstant = true;
                            }
                        }
                    }
                }
                other => return Err(rc_err(198, format!("option {other} not allowed in arimasoc"))),
            }
        }

        let (depvar, exog_names, y_vec, exog_mat, tmin, tmax, tfmt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let toks = split_names(&var_part);
            if toks.is_empty() {
                return Err(rc_err(198, "arimasoc requires a dependent variable"));
            }
            let (depvar, _, y_all) = eval_var_col_pub(ds, &tvar, &toks[0])?;
            let mut exog_names = Vec::new();
            let mut exog_cols = Vec::new();
            for t in &toks[1..] {
                let (en, _, ev) = eval_var_col_pub(ds, &tvar, t)?;
                exog_names.push(en);
                exog_cols.push(ev);
            }
            let t_col = ds.column_index(&tvar)?;
            let tfmt = ds.variables[t_col].format.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut order = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                let Some(yv) = y_all[r] else { continue; };
                let mut erow = Vec::with_capacity(exog_cols.len());
                let mut ok = true;
                for ec in &exog_cols {
                    match ec[r] { Some(v) => erow.push(v), None => { ok = false; break; } }
                }
                if ok {
                    order.push((tv, yv, erow));
                }
            }
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            if order.len() < 3 {
                return Err(rc_err(2000, "insufficient observations for arimasoc"));
            }
            let tmin = order.first().unwrap().0;
            let tmax = order.last().unwrap().0;
            let y_vec: Vec<f64> = order.iter().map(|x| x.1).collect();
            let exog_mat: Vec<Vec<f64>> = order.into_iter().map(|x| x.2).collect();
            (depvar, exog_names, y_vec, exog_mat, tmin, tmax, tfmt)
        };

        let rows = compute_arimasoc(&depvar, &y_vec, &exog_names, &exog_mat, max_ar, max_ma, n_override, !noconstant)
            .map_err(|e| rc_err(498, e))?;

        let best_ll = rows.iter().max_by(|a, b| a.ll.total_cmp(&b.ll)).unwrap();
        let best_aic = rows.iter().min_by(|a, b| a.aic.total_cmp(&b.aic)).unwrap();
        let best_bic = rows.iter().min_by(|a, b| a.bic.total_cmp(&b.bic)).unwrap();
        let best_hqic = rows.iter().min_by(|a, b| a.hqic.total_cmp(&b.hqic)).unwrap();

        let mut tdata = Vec::with_capacity(rows.len() * 5);
        let mut rnames = Vec::with_capacity(rows.len());
        for row in &rows {
            tdata.push(row.ll);
            tdata.push(row.df as f64);
            tdata.push(row.aic);
            tdata.push(row.bic);
            tdata.push(row.hqic);
            rnames.push(format!("ARMA({},{})", row.p, row.q));
        }
        let mut tmat = StataMatrix::new(rows.len(), 5, tdata);
        tmat.row_names = rnames;
        tmat.col_names = vec!["LL".into(), "df".into(), "AIC".into(), "BIC".into(), "HQIC".into()];

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("N".to_string(), Cell::Number(y_vec.len() as f64));
        self.r_results.insert("maxar".to_string(), Cell::Number(max_ar as f64));
        self.r_results.insert("maxma".to_string(), Cell::Number(max_ma as f64));
        self.r_results.insert("ll_model".to_string(), Cell::String(format!("ARMA({},{})", best_ll.p, best_ll.q)));
        self.r_results.insert("aic_model".to_string(), Cell::String(format!("ARMA({},{})", best_aic.p, best_aic.q)));
        self.r_results.insert("bic_model".to_string(), Cell::String(format!("ARMA({},{})", best_bic.p, best_bic.q)));
        self.r_results.insert("hqic_model".to_string(), Cell::String(format!("ARMA({},{})", best_hqic.p, best_hqic.q)));
        self.r_matrices.insert("table".to_string(), tmat);

        if !quiet && !self.options.quiet {
            println!("Fitting models ({}): {} done", rows.len(), ".".repeat(rows.len()));
            println!("Lag-order selection criteria");
            println!(
                "Sample: {} thru {:<20}Number of obs = {}",
                fmt_t(tmin, &tfmt, &self.cwd),
                fmt_t(tmax, &tfmt, &self.cwd),
                y_vec.len()
            );
            println!();
            println!("       Model |          LL     df        AIC         BIC        HQIC");
            println!("-------------+------------------------------------------------------");
            for row in &rows {
                println!(
                    "{:>12} | {:>11.3} {:>6} {:>10.3}  {:>10.3}  {:>10.3}",
                    format!("ARMA({},{})", row.p, row.q),
                    row.ll,
                    row.df,
                    row.aic,
                    row.bic,
                    row.hqic
                );
            }
            println!();
            println!("Selected (max) LL:   ARMA({},{})", best_ll.p, best_ll.q);
            println!("Selected (min) AIC:  ARMA({},{})", best_aic.p, best_aic.q);
            println!("Selected (min) BIC:  ARMA({},{})", best_bic.p, best_bic.q);
            println!("Selected (min) HQIC: ARMA({},{})", best_hqic.p, best_hqic.q);
        }
        Ok(())
    }

    pub(super) fn exec_arch(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmdline = format!("arch {}", rest.trim());
        let (main, options_raw) = split_top_comma_pub(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let tvar = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "time variable not set; use tsset"))?;

        let mut ar_lags = Vec::new();
        let mut ma_lags = Vec::new();
        let mut arch_lags = Vec::new();
        let mut garch_lags = Vec::new();
        let mut dist = ArchDist::Normal;
        let mut noconstant = false;
        let mut level = self.level;
        let mut max_iter = 400usize;
        let mut arch0_fixed: Option<f64> = None;

        for tok in split_top_opts_pub(options_raw) {
            let (nm, arg) = opt_name_arg_pub(&tok);
            match nm.as_str() {
                "ar" => { if let Some(s) = arg { ar_lags = parse_lag_numlist(&s)?; } }
                "ma" => { if let Some(s) = arg { ma_lags = parse_lag_numlist(&s)?; } }
                "arch" => { if let Some(s) = arg { arch_lags = parse_lag_numlist(&s)?; } }
                "garch" => { if let Some(s) = arg { garch_lags = parse_lag_numlist(&s)?; } }
                "distribution" | "dist" => {
                    if let Some(s) = arg {
                        let parts: Vec<&str> = s.split_whitespace().collect();
                        let dn = parts.first().copied().unwrap_or("normal").to_ascii_lowercase();
                        let sh = parts.get(1).and_then(|x| x.parse::<f64>().ok());
                        dist = match dn.as_str() {
                            "normal" | "gaussian" | "gauss" => ArchDist::Normal,
                            "t" | "student" => ArchDist::StudentT(sh),
                            "ged" => ArchDist::Ged(sh),
                            other => return Err(rc_err(198, format!("unknown distribution '{other}'"))),
                        };
                    }
                }
                "arch0" => {
                    if let Some(s) = arg {
                        if s.eq_ignore_ascii_case("zero") {
                            arch0_fixed = Some(0.0);
                        } else if let Ok(v) = s.parse::<f64>() {
                            arch0_fixed = Some(v.max(0.0));
                        }
                    }
                }
                "noconstant" | "nocons" | "noconst" => noconstant = true,
                "level" | "l" => {
                    if let Some(s) = arg {
                        level = s.parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({s})")))?;
                    }
                }
                "iterate" | "iter" => {
                    if let Some(s) = arg {
                        max_iter = s.parse::<usize>().unwrap_or(400).max(1);
                    }
                }
                "nolog" | "log" | "vce" => {}
                other => return Err(rc_err(198, format!("option {other} not allowed in arch"))),
            }
        }

        let (depvar, exog_names, y_vec, exog_mat, sample_mask, tmin, tmax, tfmt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let toks = split_names(&var_part);
            if toks.is_empty() {
                return Err(rc_err(198, "arch requires a dependent variable"));
            }
            let (depvar, _, y_all) = eval_var_col_pub(ds, &tvar, &toks[0])?;
            let mut exog_names = Vec::new();
            let mut exog_cols = Vec::new();
            for t in &toks[1..] {
                let (en, _, ev) = eval_var_col_pub(ds, &tvar, t)?;
                exog_names.push(en);
                exog_cols.push(ev);
            }
            let t_col = ds.column_index(&tvar)?;
            let tfmt = ds.variables[t_col].format.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut order = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                let Some(yv) = y_all[r] else { continue; };
                let mut erow = Vec::with_capacity(exog_cols.len());
                let mut ok = true;
                for ec in &exog_cols {
                    match ec[r] { Some(v) => erow.push(v), None => { ok = false; break; } }
                }
                if ok {
                    order.push((tv, r, yv, erow));
                }
            }
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            if order.len() < 5 {
                return Err(rc_err(2000, "insufficient observations for arch"));
            }
            let tmin = order.first().unwrap().0;
            let tmax = order.last().unwrap().0;
            let mut sample_mask = vec![false; ds.row_count()];
            let mut y_vec = Vec::with_capacity(order.len());
            let mut exog_mat = Vec::with_capacity(order.len());
            for (_, r, yv, er) in order {
                sample_mask[r] = true;
                y_vec.push(yv);
                exog_mat.push(er);
            }
            (depvar, exog_names, y_vec, exog_mat, sample_mask, tmin, tmax, tfmt)
        };

        let fit = fit_arch(
            &depvar,
            &y_vec,
            &exog_names,
            &exog_mat,
            !noconstant,
            &ar_lags,
            &ma_lags,
            &arch_lags,
            &garch_lags,
            dist,
            arch0_fixed,
            max_iter,
        )
        .map_err(|e| rc_err(498, e))?;

        let (b_mat, v_mat) = make_bv_pub(&fit.b, &fit.v, &fit.param_labels);
        let r_tab = make_rtab_pub(&fit.b, &fit.v, &fit.param_labels, level, None);

        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String("arch".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(cmdline));
        self.e_results.insert("depvar".to_string(), Cell::String(depvar.clone()));
        self.e_results.insert("N".to_string(), Cell::Number(fit.n_obs as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(fit.ll));
        self.e_results.insert("chi2".to_string(), Cell::Number(fit.wald_chi2));
        self.e_results.insert("p".to_string(), Cell::Number(fit.wald_p));
        self.e_results.insert("tmin".to_string(), Cell::Number(tmin));
        self.e_results.insert("tmax".to_string(), Cell::Number(tmax));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_sample = Some(sample_mask);
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for (j, (eq, col)) in fit.param_labels.iter().enumerate() {
            let key = format!("{eq}:{col}");
            bmap.insert(key.clone(), fit.b[j]);
            semap.insert(key, fit.v[j][j].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.last_regression = None;
        self.last_capm = None;
        self.last_arima = None;
        self.last_arch = Some(LastArchState {
            fit: fit.clone(),
            depvar: depvar.clone(),
            tvar,
            tfmt: tfmt.clone(),
        });
        self.r_matrices.insert("table".to_string(), r_tab);

        if !quiet && !self.options.quiet {
            let title = if !ar_lags.is_empty() || !ma_lags.is_empty() {
                "ARCH family regression -- AR disturbances"
            } else {
                "ARCH family regression"
            };
            println!("{title}");
            println!(
                "Sample: {} thru {:<20}Number of obs   = {:>10}",
                fmt_t(tmin, &tfmt, &self.cwd),
                fmt_t(tmax, &tfmt, &self.cwd),
                fit.n_obs
            );
            if fit.df_m > 0 {
                println!("{:>44}Wald chi2({:<2})   = {:>10.2}", "", fit.df_m, fit.wald_chi2);
            }
            println!(
                "Log likelihood = {:<27.3}Prob > chi2     = {:>10.4}",
                fit.ll,
                if fit.df_m > 0 { fit.wald_p } else { f64::NAN }
            );
            let disp_labels: Vec<(String, String)> = fit
                .param_labels
                .iter()
                .map(|(eq, col)| {
                    if eq == "ARMA" {
                        if let Some(lag_s) = col.strip_suffix(".ar") {
                            ("ARMA ar".to_string(), format!("{lag_s}."))
                        } else if let Some(lag_s) = col.strip_suffix(".ma") {
                            ("ARMA ma".to_string(), format!("{lag_s}."))
                        } else {
                            (eq.clone(), col.clone())
                        }
                    } else if eq == "ARCH" {
                        if let Some(lag_s) = col.strip_suffix(".arch") {
                            ("ARCH arch".to_string(), format!("{lag_s}."))
                        } else if let Some(lag_s) = col.strip_suffix(".garch") {
                            ("ARCH garch".to_string(), format!("{lag_s}."))
                        } else {
                            (eq.clone(), col.clone())
                        }
                    } else {
                        (eq.clone(), col.clone())
                    }
                })
                .collect();
            print_coef_table_pub(&fit.b, &fit.v, &disp_labels, level, "OPG", "z", None, false, &depvar);
        }
        Ok(())
    }

    pub(super) fn exec_predict_arch(&mut self, rest: &str) -> Result<(), String> {
        let st = self
            .last_arch
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_raw) = split_top_comma_pub(rest.trim());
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
        let mut mode = "xb";
        for tok in split_top_opts_pub(opts_raw) {
            let (nm, _) = opt_name_arg_pub(&tok);
            match nm.as_str() {
                "xb" | "y" => mode = "xb",
                "variance" | "var" => mode = "variance",
                "residuals" | "residual" | "resid" | "res" => mode = "residuals",
                _ => {}
            }
        }
        let cells = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let t_col = ds.column_index(&st.tvar)?;
            let (_, _, y_all_raw) = eval_var_col_pub(ds, &st.tvar, &st.depvar)?;
            let mut exog_cols = Vec::new();
            for en in &st.fit.exog_names {
                exog_cols.push(eval_var_col_pub(ds, &st.tvar, en)?.2);
            }
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .filter_map(|r| ds.rows[r][t_col].as_number().map(|tv| (tv, r)))
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let y_ord: Vec<f64> = order.iter().map(|&(_, r)| y_all_raw[r].unwrap_or(f64::NAN)).collect();
            let exog_ord: Vec<Vec<f64>> = order
                .iter()
                .map(|&(_, r)| exog_cols.iter().map(|ec| ec[r].unwrap_or(f64::NAN)).collect())
                .collect();
            let (yhat, h, resid) = predict_arch_series(&st.fit, &y_ord, &exog_ord);
            let mut out = vec![Cell::Missing; ds.row_count()];
            for (pos, &(_, r)) in order.iter().enumerate() {
                if !mask[r] { continue; }
                let val = match mode {
                    "variance" => h[pos],
                    "residuals" => resid[pos],
                    _ => yhat[pos],
                };
                if val.is_finite() {
                    out[r] = Cell::Number(val);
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

    pub(super) fn exec_estat_archlm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_, opts_raw) = split_top_comma_pub(rest.trim());
        let mut lags = vec![1usize];
        for tok in split_top_opts_pub(opts_raw) {
            let (nm, arg) = opt_name_arg_pub(&tok);
            if matches!(nm.as_str(), "lags" | "lag") {
                if let Some(s) = arg {
                    lags = parse_lag_numlist(&s)?;
                }
            }
        }
        let (reg_mat, ts_ds_owned) = self.materialize_ts_for_reg(&reg)?;
        let resids: Vec<f64> = {
            let ds_ref = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let ds = ts_ds_owned.as_ref().unwrap_or(ds_ref);
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut obs: Vec<(f64, f64)> = Vec::new();
            for (r, &in_s) in reg_mat.sample_mask.iter().enumerate() {
                if !in_s { continue; }
                let Some(e) = reg_mat.predict_residual(ds, r) else { continue; };
                let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                obs.push((tv, e));
            }
            obs.sort_by(|a, b| a.0.total_cmp(&b.0));
            obs.into_iter().map(|(_, e)| e).collect()
        };
        let rows = compute_archlm(&resids, &lags).map_err(|e| rc_err(498, e))?;
        let mut arch_mat = StataMatrix::new(1, rows.len(), rows.iter().map(|r| r.chi2).collect());
        arch_mat.col_names = rows.iter().map(|r| format!("{}", r.lag)).collect();
        let mut df_mat = StataMatrix::new(1, rows.len(), rows.iter().map(|r| r.df as f64).collect());
        df_mat.col_names = arch_mat.col_names.clone();
        let mut p_mat = StataMatrix::new(1, rows.len(), rows.iter().map(|r| r.p).collect());
        p_mat.col_names = arch_mat.col_names.clone();

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert(
            "lags".to_string(),
            Cell::String(rows.iter().map(|r| r.lag.to_string()).collect::<Vec<_>>().join(" ")),
        );
        self.r_matrices.insert("arch".to_string(), arch_mat);
        self.r_matrices.insert("df".to_string(), df_mat);
        self.r_matrices.insert("p".to_string(), p_mat);

        if !quiet && !self.options.quiet {
            println!("LM test for autoregressive conditional heteroskedasticity (ARCH)");
            println!();
            println!("    lags(p)  |        chi2        df      Prob > chi2");
            println!("-------------+----------------------------------------");
            for r in &rows {
                println!("{:>12} | {:>11.3} {:>9} {:>16.4}", r.lag, r.chi2, r.df, r.p);
            }
            println!("------------------------------------------------------");
            println!("        H0: no ARCH effects   vs.   H1: ARCH(p) disturbance");
        }
        Ok(())
    }
}
