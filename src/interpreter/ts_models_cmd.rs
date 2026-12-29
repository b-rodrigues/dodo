//! Interpreter handlers for time-series models used by `[FIN]`:
//! `arima`, `arimasoc`, `arch`, `estat archlm`, and `predict` after `arima`/`arch`.

use std::collections::HashMap;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Cell;
use crate::errors::rc_err;
use crate::output::println;
use crate::expression::format_with_stata_fmt_in_dir;
use crate::matrix::StataMatrix;
use crate::ts_models::{
    compute_archlm, compute_arimasoc, diff_grid, fit_arch, fit_arima, integrate_grid,
    predict_arch_series_from, predict_arima_series, ArchDist, ArchFit, ArimaFit,
};

use super::fin_cmds::{
    eval_var_or_ts_col as eval_var_col_pub, get_ts_delta, make_b_v_matrices as make_bv_pub,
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
    pub(super) exog_names: Vec<String>,
    pub(super) d_order: usize,
    pub(super) tvar: String,
    pub(super) delta: f64,
    #[allow(dead_code)]
    pub(super) tfmt: String,
}

#[derive(Debug, Clone)]
pub(crate) struct LastArchState {
    pub(super) fit: ArchFit,
    pub(super) depvar: String,
    pub(super) tvar: String,
    pub(super) delta: f64,
    pub(super) tmin: f64,
    #[allow(dead_code)]
    pub(super) tfmt: String,
}

pub(super) struct TsGrid {
    pub(super) y: Vec<f64>,
    pub(super) exog: Vec<Vec<f64>>,
    pub(super) row_idx: Vec<Option<usize>>,
    pub(super) tmin: f64,
    pub(super) tmax: f64,
    pub(super) has_gaps: bool,
}

const MAX_TS_GRID_LEN: usize = 1_000_000;

/// Place time-sorted `(tv, row_idx, yv, exog_row)` observations onto a regular grid stepping by `delta`.
pub(super) fn build_ts_grid(
    obs: &[(f64, usize, f64, Vec<f64>)],
    n_exog: usize,
    delta: f64,
) -> Result<TsGrid, String> {
    if obs.is_empty() {
        return Err(rc_err(2000, "insufficient observations"));
    }
    let eff_delta = if delta > 0.0 && delta.is_finite() { delta } else { 1.0 };
    let tmin = obs.first().unwrap().0;
    let tmax = obs.last().unwrap().0;
    let n_grid_f = ((tmax - tmin) / eff_delta).round() + 1.0;
    if !n_grid_f.is_finite() || n_grid_f < 1.0 || n_grid_f > (MAX_TS_GRID_LEN as f64) {
        return Err(rc_err(498, "time grid size exceeds limit"));
    }
    let n_grid = n_grid_f as usize;
    let mut y = vec![f64::NAN; n_grid];
    let mut exog = vec![vec![f64::NAN; n_exog]; n_grid];
    let mut row_idx: Vec<Option<usize>> = vec![None; n_grid];
    let mut prev_t: Option<f64> = None;
    for &(tv, r, yv, ref er) in obs {
        if let Some(pt) = prev_t {
            if (tv - pt).abs() < 1e-9 {
                return Err(rc_err(451, "repeated time values in sample"));
            }
        }
        prev_t = Some(tv);
        let pos_f = (tv - tmin) / eff_delta;
        let pos_r = pos_f.round();
        if (pos_f - pos_r).abs() > 1e-6 || pos_r < 0.0 || (pos_r as usize) >= n_grid {
            return Err(rc_err(451, "time values do not align with delta"));
        }
        let idx = pos_r as usize;
        if row_idx[idx].is_some() {
            return Err(rc_err(451, "repeated time values in sample"));
        }
        row_idx[idx] = Some(r);
        y[idx] = yv;
        if n_exog > 0 {
            exog[idx] = er.clone();
        }
    }
    let has_gaps = row_idx.iter().any(|x| x.is_none());
    Ok(TsGrid {
        y,
        exog,
        row_idx,
        tmin,
        tmax,
        has_gaps,
    })
}

/// Build a regular time grid spanning all dataset rows with numeric time values (missing values stay NaN).
fn build_full_ds_ts_grid(
    ds: &crate::dataset::Dataset,
    tvar: &str,
    delta: f64,
    y_all: &[Option<f64>],
    exog_cols: &[Vec<Option<f64>>],
) -> Result<TsGrid, String> {
    let t_col = ds.column_index(tvar)?;
    let n_exog = exog_cols.len();
    let mut order: Vec<(f64, usize, f64, Vec<f64>)> = Vec::new();
    for r in 0..ds.row_count() {
        let Some(tv) = ds.rows[r][t_col].as_number() else {
            continue;
        };
        let yv = y_all[r].unwrap_or(f64::NAN);
        let er: Vec<f64> = exog_cols.iter().map(|ec| ec[r].unwrap_or(f64::NAN)).collect();
        order.push((tv, r, yv, er));
    }
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    build_ts_grid(&order, n_exog, delta)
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
        if self.panel_var.is_some() {
            return Err(rc_err(451, "sample may not include multiple panels"));
        }
        let delta = get_ts_delta(self);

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

        let (depvar, eq_depvar, exog_names, y_grid, exog_grid, sample_mask, tmin, tmax, tfmt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let toks = split_names(&var_part);
            if toks.is_empty() {
                return Err(rc_err(198, "arima requires a dependent variable"));
            }
            let (depvar, _, y_all) = eval_var_col_pub(ds, &tvar, None, delta, &toks[0])?;
            let eq_depvar = if d_order == 0 {
                depvar.clone()
            } else if d_order == 1 {
                format!("D.{depvar}")
            } else {
                format!("D{d_order}.{depvar}")
            };
            let mut exog_cols = Vec::new();
            let mut exog_names = Vec::new();
            for t in &toks[1..] {
                let (en, _, ev) = eval_var_col_pub(ds, &tvar, None, delta, t)?;
                exog_names.push(en);
                exog_cols.push(ev);
            }
            let t_col = ds.column_index(&tvar)?;
            let tfmt = ds.variables[t_col].format.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut order = Vec::new();
            for r in 0..ds.row_count() {
                let Some(tv) = ds.rows[r][t_col].as_number() else { continue; };
                if !mask[r] {
                    continue;
                }
                let yv = y_all[r].unwrap_or(f64::NAN);
                let erow: Vec<f64> = exog_cols.iter().map(|ec| ec[r].unwrap_or(f64::NAN)).collect();
                order.push((tv, r, yv, erow));
            }
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let grid = build_ts_grid(&order, exog_cols.len(), delta)?;
            let y_diff = diff_grid(&grid.y, d_order);
            let mut exog_diff = vec![vec![f64::NAN; exog_cols.len()]; grid.y.len()];
            for j in 0..exog_cols.len() {
                let col_j: Vec<f64> = grid.exog.iter().map(|row| row[j]).collect();
                let col_d = diff_grid(&col_j, d_order);
                for t in 0..grid.y.len() {
                    exog_diff[t][j] = col_d[t];
                }
            }
            let mut sample_mask = vec![false; ds.row_count()];
            let mut first_valid: Option<usize> = None;
            let mut last_valid: Option<usize> = None;
            for t in 0..grid.y.len() {
                let ok = y_diff[t].is_finite() && exog_diff[t].iter().all(|v| v.is_finite());
                if ok {
                    if let Some(r) = grid.row_idx[t] {
                        sample_mask[r] = true;
                        if first_valid.is_none() {
                            first_valid = Some(t);
                        }
                        last_valid = Some(t);
                    }
                }
            }
            let (Some(lo), Some(hi)) = (first_valid, last_valid) else {
                return Err(rc_err(2000, "insufficient observations for arima"));
            };
            let n_valid = sample_mask.iter().filter(|&&b| b).count();
            if n_valid < 3 {
                return Err(rc_err(2000, "insufficient observations for arima"));
            }
            let tmin = grid.tmin + (lo as f64) * delta;
            let tmax = grid.tmin + (hi as f64) * delta;
            (
                depvar,
                eq_depvar,
                exog_names,
                y_diff[lo..=hi].to_vec(),
                exog_diff[lo..=hi].to_vec(),
                sample_mask,
                tmin,
                tmax,
                tfmt,
            )
        };

        let fit = fit_arima(&eq_depvar, &y_grid, &exog_names, &exog_grid, d_order, &ar_lags, &ma_lags, !noconstant, max_iter)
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
        self.last_dsge = None;
        self.last_choice_model = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_erm = None;
        self.last_arima = Some(LastArimaState {
            fit: fit.clone(),
            depvar: depvar.clone(),
            exog_names: exog_names.clone(),
            d_order,
            tvar,
            delta,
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
            print_coef_table_pub(&fit.b, &fit.v, &disp_labels, level, "OPG", "z", None, false, &eq_depvar);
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
        let mut want_xb = false;
        for tok in split_top_opts_pub(opts_raw) {
            let (nm, _) = opt_name_arg_pub(&tok);
            match nm.as_str() {
                "xb" => {
                    want_resid = false;
                    want_xb = true;
                }
                "y" => {
                    want_resid = false;
                    want_xb = false;
                }
                "residuals" | "residual" | "resid" | "res" => want_resid = true,
                _ => {}
            }
        }

        let cells = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (_, _, y_all_raw) = eval_var_col_pub(ds, &st.tvar, None, st.delta, &st.depvar)?;
            let mut exog_cols = Vec::new();
            for en in &st.exog_names {
                exog_cols.push(eval_var_col_pub(ds, &st.tvar, None, st.delta, en)?.2);
            }
            let grid = build_full_ds_ts_grid(ds, &st.tvar, st.delta, &y_all_raw, &exog_cols)?;
            let y_diff = diff_grid(&grid.y, st.d_order);
            let mut exog_diff = vec![vec![f64::NAN; exog_cols.len()]; grid.y.len()];
            for j in 0..exog_cols.len() {
                let col_j: Vec<f64> = grid.exog.iter().map(|row| row[j]).collect();
                let col_d = diff_grid(&col_j, st.d_order);
                for t in 0..grid.y.len() {
                    exog_diff[t][j] = col_d[t];
                }
            }
            let (diff_preds, _ses) = predict_arima_series(&st.fit, &y_diff, &exog_diff);
            let level_preds = if !want_resid && !want_xb && st.d_order > 0 {
                integrate_grid(&diff_preds, &grid.y, st.d_order)
            } else {
                diff_preds.clone()
            };
            let mut out = vec![Cell::Missing; ds.row_count()];
            for pos in 0..grid.row_idx.len() {
                let Some(r) = grid.row_idx[pos] else { continue; };
                if !mask[r] { continue; }
                let val = if want_resid {
                    if y_diff[pos].is_finite() { y_diff[pos] - diff_preds[pos] } else { f64::NAN }
                } else {
                    level_preds[pos]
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
        if self.panel_var.is_some() {
            return Err(rc_err(451, "sample may not include multiple panels"));
        }
        let delta = get_ts_delta(self);

        let mut max_ar = 2usize;
        let mut max_ma = 2usize;
        let mut n_override: Option<usize> = None;
        let mut noconstant = false;
        let mut d_order = 0usize;
        let mut max_iter = 300usize;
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
                            let (anm, aarg) = opt_name_arg_pub(&ao);
                            match anm.as_str() {
                                "noconstant" | "nocons" | "noconst" => noconstant = true,
                                "iterate" | "iter" => {
                                    if let Some(s) = aarg {
                                        max_iter = s.parse::<usize>().unwrap_or(300).max(1);
                                    }
                                }
                                "arima" => {
                                    if let Some(s) = aarg {
                                        let parts: Vec<usize> = s.split(',').filter_map(|x| x.trim().parse().ok()).collect();
                                        if parts.len() != 3 {
                                            return Err(rc_err(198, format!("invalid arima({s})")));
                                        }
                                        d_order = parts[1];
                                    }
                                }
                                _ => {}
                            }
                        }
                    }
                }
                other => return Err(rc_err(198, format!("option {other} not allowed in arimasoc"))),
            }
        }

        let (depvar, exog_names, y_vec, exog_mat, n_obs_valid, tmin, tmax, tfmt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let toks = split_names(&var_part);
            if toks.is_empty() {
                return Err(rc_err(198, "arimasoc requires a dependent variable"));
            }
            let (depvar, _, y_all) = eval_var_col_pub(ds, &tvar, None, delta, &toks[0])?;
            let mut exog_names = Vec::new();
            let mut exog_cols = Vec::new();
            for t in &toks[1..] {
                let (en, _, ev) = eval_var_col_pub(ds, &tvar, None, delta, t)?;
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
                let yv = y_all[r].unwrap_or(f64::NAN);
                let erow: Vec<f64> = exog_cols.iter().map(|ec| ec[r].unwrap_or(f64::NAN)).collect();
                order.push((tv, r, yv, erow));
            }
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let grid = build_ts_grid(&order, exog_cols.len(), delta)?;
            let y_work = diff_grid(&grid.y, d_order);
            let mut exog_work = vec![vec![f64::NAN; exog_cols.len()]; grid.y.len()];
            for j in 0..exog_cols.len() {
                let col_j: Vec<f64> = grid.exog.iter().map(|row| row[j]).collect();
                let col_d = diff_grid(&col_j, d_order);
                for t in 0..grid.y.len() {
                    exog_work[t][j] = col_d[t];
                }
            }
            let mut first_valid: Option<usize> = None;
            let mut last_valid: Option<usize> = None;
            let mut n_valid = 0usize;
            for t in 0..y_work.len() {
                let ok = y_work[t].is_finite() && exog_work[t].iter().all(|v| v.is_finite());
                if ok {
                    if first_valid.is_none() { first_valid = Some(t); }
                    last_valid = Some(t);
                    n_valid += 1;
                }
            }
            let (Some(lo), Some(hi)) = (first_valid, last_valid) else {
                return Err(rc_err(2000, "insufficient observations for arimasoc"));
            };
            if n_valid < 3 {
                return Err(rc_err(2000, "insufficient observations for arimasoc"));
            }
            let tmin = grid.tmin + (lo as f64) * delta;
            let tmax = grid.tmin + (hi as f64) * delta;
            (depvar, exog_names, y_work[lo..=hi].to_vec(), exog_work[lo..=hi].to_vec(), n_valid, tmin, tmax, tfmt)
        };

        let rows = compute_arimasoc(&depvar, &y_vec, &exog_names, &exog_mat, d_order, max_ar, max_ma, n_override, !noconstant, max_iter)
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
        self.r_results.insert("N".to_string(), Cell::Number(n_obs_valid as f64));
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
                n_obs_valid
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
        if self.panel_var.is_some() {
            return Err(rc_err(451, "sample may not include multiple panels"));
        }
        let delta = get_ts_delta(self);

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
            let (depvar, _, y_all) = eval_var_col_pub(ds, &tvar, None, delta, &toks[0])?;
            let mut exog_names = Vec::new();
            let mut exog_cols = Vec::new();
            for t in &toks[1..] {
                let (en, _, ev) = eval_var_col_pub(ds, &tvar, None, delta, t)?;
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
            let grid = build_ts_grid(&order, exog_cols.len(), delta)?;
            if grid.has_gaps {
                return Err(rc_err(498, "sample may not contain gaps"));
            }
            let mut sample_mask = vec![false; ds.row_count()];
            for r in grid.row_idx.iter().flatten() {
                sample_mask[*r] = true;
            }
            (depvar, exog_names, grid.y, grid.exog, sample_mask, grid.tmin, grid.tmax, tfmt)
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
        self.last_dsge = None;
        self.last_choice_model = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_erm = None;
        self.last_arch = Some(LastArchState {
            fit: fit.clone(),
            depvar: depvar.clone(),
            tvar,
            delta,
            tmin,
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
            let (_, _, y_all_raw) = eval_var_col_pub(ds, &st.tvar, None, st.delta, &st.depvar)?;
            let mut exog_cols = Vec::new();
            for en in &st.fit.exog_names {
                exog_cols.push(eval_var_col_pub(ds, &st.tvar, None, st.delta, en)?.2);
            }
            let grid = build_full_ds_ts_grid(ds, &st.tvar, st.delta, &y_all_raw, &exog_cols)?;
            let eff_delta = if st.delta > 0.0 && st.delta.is_finite() { st.delta } else { 1.0 };
            let start_idx = (((st.tmin - grid.tmin) / eff_delta).round().max(0.0) as usize).min(grid.y.len());
            let (yhat, h, resid) = predict_arch_series_from(&st.fit, &grid.y, &grid.exog, start_idx);
            let mut out = vec![Cell::Missing; ds.row_count()];
            for pos in 0..grid.row_idx.len() {
                let Some(r) = grid.row_idx[pos] else { continue; };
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
        if self.panel_var.is_some() {
            return Err(rc_err(451, "sample may not include multiple panels"));
        }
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
            if self.time_var.is_some() {
                let grid_obs: Vec<(f64, usize, f64, Vec<f64>)> = obs
                    .iter()
                    .enumerate()
                    .map(|(idx, &(tv, e))| (tv, idx, e, Vec::new()))
                    .collect();
                let grid = build_ts_grid(&grid_obs, 0, get_ts_delta(self))?;
                grid.y
            } else {
                obs.into_iter().map(|(_, e)| e).collect()
            }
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
