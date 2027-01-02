#![allow(clippy::needless_range_loop)]
//! Interpreter handlers for `stcrreg` (Fine–Gray competing-risks regression) and postestimation.

use std::collections::BTreeSet;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Cell;
use crate::interpreter::coef_table::{fmt_g, fmt_int_commas};
use crate::interpreter::parser::split_weight_clause;
use crate::interpreter::{
    parse_numlist, parse_paren_option, rc_err, split_comma, split_names, split_option_tokens,
    split_qualifiers, Interpreter,
};
use crate::output::println;
use crate::regression::{expand_rhs_design, normal_inv_cdf};
use crate::st::cox::two_sided_p;
use crate::st::crreg::{fit_stcrreg, CrObs, StcrregMeta};
use crate::st::{cell_key, require_st_cols, st_id_col, StModelState, StSettings};

use super::cox::eval_design_term;

fn parse_compete_spec(raw: &str) -> Result<(String, Vec<f64>), String> {
    let s = raw.trim();
    if let Some((v, rhs)) = s.split_once("==") {
        let vals = parse_numlist(rhs.trim())?
            .into_iter()
            .filter_map(|x| x.parse::<f64>().ok())
            .collect();
        Ok((v.trim().to_string(), vals))
    } else {
        Ok((s.to_string(), Vec::new()))
    }
}

fn print_cr_table(meta: &StcrregMeta, level: f64, noshr: bool) {
    let zcrit = normal_inv_cdf(0.5 + level / 200.0);
    let df_m = meta.term_names.len();
    println!();
    println!("Competing-risks regression");
    println!();
    println!(
        "{:<40} {:>16} = {:>10.2}",
        format!("No. of obs        = {:>10}", fmt_int_commas(meta.n_obs)),
        format!("Wald chi2({df_m})"),
        meta.chi2
    );
    println!(
        "{:<40} {:>16} = {:>10.4}",
        format!("No. of subjects   = {:>10}", fmt_int_commas(meta.n_sub)),
        "Prob > chi2",
        meta.p_chi2
    );
    println!("No. failed        = {:>10}", fmt_int_commas(meta.n_fail));
    println!("No. competing     = {:>10}", fmt_int_commas(meta.n_compete));
    println!("No. censored      = {:>10}", fmt_int_commas(meta.n_censor));
    println!("Log pseudolikelihood = {:>11.6}", meta.log_lik);
    println!();
    if let Some(ref cv) = meta.cluster_var {
        println!(
            "(Std. err. adjusted for {} clusters in {cv})",
            fmt_int_commas(meta.n_clusters)
        );
    } else if meta.n_obs > meta.n_sub {
        println!(
            "(Std. err. adjusted for {} clusters in id)",
            fmt_int_commas(meta.n_sub)
        );
    }
    let hdr = if noshr { "Coefficient" } else { "SHR" };
    println!("{}", "-".repeat(78));
    println!(
        "{:>12} | {:>10} {:>10} {:>7} {:>7}    [{level:.0}% conf. interval]",
        "_t", hdr, "Std. err.", "z", "P>|z|"
    );
    println!("{}+{}", "-".repeat(13), "-".repeat(64));
    let n_main = df_m.saturating_sub(meta.tvc_names.len());
    for i in 0..df_m {
        if i == n_main && !meta.tvc_names.is_empty() {
            println!("{:>12} |", "tvc");
        }
        let b = meta.beta[i];
        let se = meta.v_mat[i][i].max(0.0).sqrt();
        let z = if se > 0.0 && se.is_finite() { b / se } else { 0.0 };
        let (db, dse, lo, hi) = if noshr {
            (b, se, b - zcrit * se, b + zcrit * se)
        } else {
            let e = b.exp();
            (e, e * se, (b - zcrit * se).exp(), (b + zcrit * se).exp())
        };
        println!(
            "{:>12} | {:>10} {:>10} {:>7.2} {:>7.3}    {:>10} {:>10}",
            meta.term_names[i],
            fmt_g(db, 9),
            fmt_g(dse, 9),
            z,
            two_sided_p(z),
            fmt_g(lo, 9),
            fmt_g(hi, 9),
        );
    }
    println!("{}", "-".repeat(78));
    if !meta.tvc_names.is_empty() {
        let te = meta.texp.as_deref().unwrap_or("_t");
        println!("Note: Variables in tvc equation interacted with {te}.");
    }
}

impl Interpreter {
    pub(in crate::interpreter) fn exec_stcrreg(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut compete_raw: Option<String> = None;
        let mut tvc_vars: Vec<String> = Vec::new();
        let mut texp: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut noshr = false;
        let mut shr_opt = false;
        let mut cluster_var: Option<String> = None;

        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["compete", "comp"]) {
                compete_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["tvc"]) {
                tvc_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["texp"]) {
                texp = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner.trim().to_string());
            } else if low == "noshr" {
                noshr = true;
            } else if low == "shr" {
                shr_opt = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let mut toks = inner.split_whitespace();
                let vt = toks.next().unwrap_or("").to_ascii_lowercase();
                if vt == "cluster" || vt == "cl" {
                    cluster_var = toks.next().map(|s| s.to_string());
                }
            } else if matches!(low.as_str(), "nolog" | "noshow" | "log")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(rc_err(198, format!("stcrreg option not implemented: {opt}")));
            }
        }

        let (main_nw, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let rhs_tokens = split_names(varlist_str.trim());

        if rhs_tokens.is_empty() && compete_raw.is_none() {
            if let Some(StModelState::Stcrreg(ref m)) = self.last_st_model {
                if !quiet {
                    let eff = if shr_opt { false } else if noshr { true } else { m.noshr };
                    print_cr_table(m, self.level, eff);
                }
                return Ok(());
            }
        }
        let compete_raw = compete_raw
            .ok_or_else(|| rc_err(198, "stcrreg requires compete() option"))?;
        let (compete_var, compete_vals) = parse_compete_spec(&compete_raw)?;

        let meta = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let (st_col, d_col, t_col, t0_col) = require_st_cols(ds)?;
            let comp_col = ds.column_index(&compete_var)?;
            let id_col = st_id_col(ds);
            let cl_col = match &cluster_var {
                Some(cv) => Some(ds.column_index(cv)?),
                None => id_col,
            };
            let settings = StSettings::read(ds);
            let w_col = settings
                .as_ref()
                .and_then(|s| s.weight_var.as_deref())
                .and_then(|w| ds.variable_index(w));
            let off_col = match &offset_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };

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

            let (main_names, main_terms) = if rhs_tokens.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                expand_rhs_design(ds, &rhs_tokens, &candidate_rows)?
            };
            let (tvc_names, tvc_terms) = if tvc_vars.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                expand_rhs_design(ds, &tvc_vars, &candidate_rows)?
            };

            let mut subj_set = BTreeSet::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let mut obs = Vec::new();
            let mut n_fail = 0usize;
            let mut n_compete = 0usize;
            let mut n_censor = 0usize;
            let mut cl_set = BTreeSet::new();
            let is_iweight = settings
                .as_ref()
                .and_then(|s| s.weight_type.as_deref())
                .is_some_and(|wt| wt.starts_with('i') || wt.starts_with('f'));
            let eff_cluster_var = cluster_var.clone().or_else(|| {
                id_col.map(|ic| ds.variables[ic].name.clone())
            });

            for &r in &candidate_rows {
                let mut xm = Vec::with_capacity(main_terms.len());
                let mut ok = true;
                for tm in &main_terms {
                    let v = eval_design_term(ds, r, tm);
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    xm.push(v);
                }
                if !ok {
                    continue;
                }
                let mut xt = Vec::with_capacity(tvc_terms.len());
                for tm in &tvc_terms {
                    let v = eval_design_term(ds, r, tm);
                    if !v.is_finite() {
                        ok = false;
                        break;
                    }
                    xt.push(v);
                }
                if !ok {
                    continue;
                }
                let w = match w_col {
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(v) if v > 0.0 => v,
                        _ => continue,
                    },
                    None => 1.0,
                };
                let offset = match off_col {
                    Some(oc) => match ds.rows[r][oc].as_number() {
                        Some(v) => v,
                        None => continue,
                    },
                    None => 0.0,
                };
                let t0 = ds.rows[r][t0_col].as_number().unwrap();
                let t = ds.rows[r][t_col].as_number().unwrap();
                let is_fail = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
                let cv = ds.rows[r][comp_col].as_number();
                let is_comp = !is_fail
                    && match cv {
                        Some(v) if compete_vals.is_empty() => v != 0.0,
                        Some(v) => compete_vals.iter().any(|&c| (c - v).abs() <= 1e-12),
                        None => false,
                    };
                let status = if is_fail {
                    n_fail += 1;
                    1u8
                } else if is_comp {
                    n_compete += 1;
                    2u8
                } else {
                    n_censor += 1;
                    0u8
                };
                let id_k = match id_col {
                    Some(ic) => cell_key(&ds.rows[r][ic]),
                    None => r.to_string(),
                };
                let cl_k = match cl_col {
                    Some(cc) => cell_key(&ds.rows[r][cc]),
                    None => r.to_string(),
                };
                cl_set.insert(cl_k.clone());
                subj_set.insert(id_k.clone());
                sample_mask[r] = true;
                obs.push(CrObs {
                    row_idx: r,
                    id_key: id_k,
                    cluster_key: cl_k,
                    t0,
                    t,
                    status,
                    w,
                    x_main: xm,
                    x_tvc_base: xt,
                    offset,
                });
            }
            if obs.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }
            // For multiple-record data, non-final non-event rows are TVC transitions (status = 3), NOT censored!
            if id_col.is_some() {
                let mut max_t_by_id: std::collections::BTreeMap<String, (f64, usize)> =
                    std::collections::BTreeMap::new();
                for (i, o) in obs.iter().enumerate() {
                    max_t_by_id
                        .entry(o.id_key.clone())
                        .and_modify(|e| {
                            if o.t >= e.0 - 1e-12 {
                                *e = (o.t, i);
                            }
                        })
                        .or_insert((o.t, i));
                }
                for (i, o) in obs.iter_mut().enumerate() {
                    let is_last = max_t_by_id.get(&o.id_key).is_some_and(|e| e.1 == i);
                    if !is_last && o.status == 0 {
                        o.status = 3;
                    }
                }
                let mut subj_st: std::collections::BTreeMap<&str, u8> =
                    std::collections::BTreeMap::new();
                for o in &obs {
                    let e = subj_st.entry(o.id_key.as_str()).or_insert(0);
                    if o.status == 1 {
                        *e = 1;
                    } else if o.status == 2 && *e == 0 {
                        *e = 2;
                    }
                }
                n_fail = subj_st.values().filter(|&&v| v == 1).count();
                n_compete = subj_st.values().filter(|&&v| v == 2).count();
                n_censor = subj_st.values().filter(|&&v| v == 0).count();
            }
            let (n_obs_disp, n_sub_disp) = if is_iweight {
                let tot_w: f64 = obs.iter().map(|o| o.w).sum();
                let wf: f64 = obs.iter().filter(|o| o.status == 1).map(|o| o.w).sum();
                let wc: f64 = obs.iter().filter(|o| o.status == 2).map(|o| o.w).sum();
                let w0: f64 = obs.iter().filter(|o| o.status == 0).map(|o| o.w).sum();
                n_fail = wf.round() as usize;
                n_compete = wc.round() as usize;
                n_censor = w0.round() as usize;
                (tot_w.round() as usize, tot_w.round() as usize)
            } else {
                (obs.len(), subj_set.len())
            };
            let n_clusters = cl_set.len();
            let p_main = main_names.len();
            let p_tvc = tvc_names.len();
            let fit = fit_stcrreg(&obs, ds.row_count(), p_main, p_tvc, texp.as_deref())?;
            let mut all_names = main_names;
            all_names.extend(tvc_names.iter().cloned());
            let tot_w: f64 = obs.iter().map(|o| o.w).sum();
            let mut mean_x = vec![0.0_f64; p_main];
            for o in &obs {
                for j in 0..p_main {
                    mean_x[j] += o.w * o.x_main[j];
                }
            }
            if tot_w > 0.0 {
                for m in &mut mean_x {
                    *m /= tot_w;
                }
            }
            let risk: f64 = obs.iter().map(|o| (o.t - o.t0) * o.w).sum();
            StcrregMeta {
                compete_var,
                compete_vals,
                term_names: all_names,
                tvc_vars,
                tvc_names,
                texp,
                offset_var,
                beta: fit.beta,
                v_mat: fit.v_mat,
                n_obs: n_obs_disp,
                n_sub: n_sub_disp,
                n_fail,
                n_compete,
                n_censor,
                risk,
                log_lik: fit.ll,
                chi2: fit.chi2,
                p_chi2: fit.p_chi2,
                noshr,
                cluster_var: eff_cluster_var,
                n_clusters,
                sample_mask,
                mean_x,
                base_csh: fit.base_csh,
                base_cif: fit.base_cif,
                xb: fit.xb,
                stdp: fit.stdp,
                dfbeta: fit.dfbeta,
                scores: fit.scores,
                curve_t: fit.curve_t,
                curve_csh: fit.curve_csh,
                curve_cif: fit.curve_cif,
            }
        };

        self.clear_xt_est_state();
        self.e_results.clear();
        self.e_results
            .insert("cmd".to_string(), Cell::String("stcrreg".to_string()));
        self.e_results
            .insert("N".to_string(), Cell::Number(meta.n_obs as f64));
        self.e_results
            .insert("N_sub".to_string(), Cell::Number(meta.n_sub as f64));
        self.e_results
            .insert("N_fail".to_string(), Cell::Number(meta.n_fail as f64));
        self.e_results
            .insert("N_compete".to_string(), Cell::Number(meta.n_compete as f64));
        self.e_results
            .insert("N_censor".to_string(), Cell::Number(meta.n_censor as f64));
        self.e_results
            .insert("ll".to_string(), Cell::Number(meta.log_lik));
        self.e_results
            .insert("chi2".to_string(), Cell::Number(meta.chi2));
        self.e_results
            .insert("p".to_string(), Cell::Number(meta.p_chi2));
        let mut bmap = std::collections::HashMap::new();
        let mut semap = std::collections::HashMap::new();
        for (i, nm) in meta.term_names.iter().enumerate() {
            bmap.insert(nm.clone(), meta.beta[i]);
            semap.insert(nm.clone(), meta.v_mat[i][i].max(0.0).sqrt());
        }
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        self.e_sample = Some(meta.sample_mask.clone());
        let k = meta.beta.len();
        let mut b_mat = crate::interpreter::StataMatrix::new(1, k, meta.beta.clone());
        b_mat.col_names = meta.term_names.clone();
        let mut v_flat = Vec::with_capacity(k * k);
        for row in &meta.v_mat {
            v_flat.extend_from_slice(row);
        }
        let mut vm = crate::interpreter::StataMatrix::new(k, k, v_flat);
        vm.row_names = meta.term_names.clone();
        vm.col_names = meta.term_names.clone();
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
            term_names: meta.term_names.clone(),
            terms: Vec::new(),
            coefs: meta.beta.clone(),
            ses,
            vcov: meta.v_mat.clone(),
            noconstant: true,
            sample_mask: meta.sample_mask.clone(),
            n_obs: meta.n_obs,
            df_m: k,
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
            ll_0: None,
            chi2: Some(meta.chi2),
            r2_p: None,
            rank: k,
            vce: crate::regression::VceMode::Robust,
            n_clust: if meta.n_obs > meta.n_sub {
                Some(meta.n_sub)
            } else {
                None
            },
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: self.e_results.clone(),
        };
        self.last_regression = Some(fitted);
        self.last_me = None;
        if !quiet {
            print_cr_table(&meta, self.level, meta.noshr);
        }
        self.last_st_model = Some(StModelState::Stcrreg(meta));
        Ok(())
    }

    pub(in crate::interpreter) fn exec_stcrreg_predict(
        &mut self,
        meta: &StcrregMeta,
        rest: &str,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, _) = split_qualifiers(main)?;
        let toks = split_names(var_part.trim());
        let stub = toks.last().cloned().unwrap_or_default();
        let mut stat = "shr".to_string();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "shr" | "xb" | "stdp" | "basecsh" | "basecif" | "dfbeta" | "scores" => stat = low,
                _ => {}
            }
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no variables defined"))?;
        let n = ds.row_count();
        if stat == "dfbeta" || stat == "scores" {
            let src = if stat == "dfbeta" { &meta.dfbeta } else { &meta.scores };
            let base = stub.strip_suffix('*').unwrap_or(&stub);
            for (j, col_vals) in src.iter().enumerate() {
                let nm = format!("{base}{}", j + 1);
                let cells: Vec<Cell> = (0..n)
                    .map(|r| {
                        if meta.sample_mask[r] && col_vals[r].is_finite() {
                            Cell::Number(col_vals[r])
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                let _ = ds.drop_variable(&nm);
                ds.add_variable(nm, VariableType::Float, cells)?;
            }
            return Ok(());
        }
        let mut cells = Vec::with_capacity(n);
        let mut miss = 0usize;
        for r in 0..n {
            if !meta.sample_mask[r] {
                cells.push(Cell::Missing);
                miss += 1;
                continue;
            }
            let v = match stat.as_str() {
                "basecsh" => meta.base_csh[r],
                "basecif" => meta.base_cif[r],
                "xb" => meta.xb[r],
                "stdp" => meta.stdp[r],
                _ => meta.xb[r].exp(),
            };
            if v.is_finite() {
                cells.push(Cell::Number(v));
            } else {
                cells.push(Cell::Missing);
                miss += 1;
            }
        }
        let _ = ds.drop_variable(&stub);
        ds.add_variable(stub, VariableType::Float, cells)?;
        if miss > 0 {
            println!("({miss} missing values generated)");
        }
        Ok(())
    }
}
