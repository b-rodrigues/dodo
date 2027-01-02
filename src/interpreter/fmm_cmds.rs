//! Interpreter commands for Stata 19 Finite Mixture Models (`[FMM]`):
//! `fmm`, `fmm:` (standard & hybrid), `estat eform`, `estat lcmean`,
//! `estat lcprob`, `predict` after `fmm`, `margins` after `fmm`,
//! `contrast` after `fmm`, `svy: fmm`, and `lcstats`.

use std::collections::{HashMap, HashSet};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::errors::rc_err;
use crate::fmm::{
    apply_opg_vce, apply_svy_vce, component_cdf_obs, component_survival_obs,
    compute_entropy, compute_vlmr_lmr, delta_method_vcov_free, eval_marginal_class_probs, fit_fmm,
    invlogit, predict_component_vectors, predict_prior_probs, FmmComponentKind, FmmComponentSpec,
    FmmGlmFamily, FmmLink, FmmOptions, FmmParamMeta, FmmResult, FmmSurvivalDist, LcInvariant,
    ParamTransform, StartValuesSpec,
};
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::output::{print, println};
use crate::regression::{
    chi2_sf, expand_rhs_design_with_cons, normal_inv_cdf, DesignTerm,
    FittedRegression, ModelKind, VceMode,
};

use super::coef_table;
use super::parser::{
    parse_paren_option, split_comma, split_names, split_option_tokens, split_qualifiers,
    split_word,
};
use super::table_collect;
use super::Interpreter;

// ============================================================================
// Top-level command entry points
// ============================================================================

struct SvyFmmContext<'a> {
    psu_var: Option<&'a str>,
    strata_var: Option<&'a str>,
    pweight_var: Option<&'a str>,
    subpop_base: Option<&'a [bool]>,
    subpop_mask: Option<&'a [bool]>,
}

impl Interpreter {
    pub(super) fn exec_fmm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Replay mode when there is no colon separating prefix from component spec
        let colon_pos = find_top_level_colon(trimmed);
        let Some(cpos) = colon_pos else {
            return self.exec_fmm_replay(trimmed, quiet);
        };
        let lhs = trimmed[..cpos].trim();
        let rhs = trimmed[cpos + 1..].trim();
        self.exec_fmm_fit(lhs, rhs, None, quiet)
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn exec_fmm_svy(
        &mut self,
        rest: &str,
        psu_var: Option<&str>,
        strata_var: Option<&str>,
        pweight_var: Option<&str>,
        subpop_base: Option<&[bool]>,
        subpop_mask: Option<&[bool]>,
        quiet: bool,
    ) -> Result<(), String> {
        let trimmed = rest.trim();
        let Some(cpos) = find_top_level_colon(trimmed) else {
            return Err(rc_err(198, "svy: fmm requires ':' and component model"));
        };
        let lhs = trimmed[..cpos].trim();
        let rhs = trimmed[cpos + 1..].trim();
        // Disallow vce() and weights under svy:
        if lhs.contains('[') {
            return Err(rc_err(198, "weights are not allowed with the svy prefix"));
        }
        let (_, opts_s) = split_comma(lhs);
        for tok in split_option_tokens(opts_s) {
            if parse_paren_option(&tok, &["vce"]).is_some() {
                return Err(rc_err(198, "vce() is not allowed with the svy prefix"));
            }
        }
        self.exec_fmm_fit(
            lhs,
            rhs,
            Some(SvyFmmContext {
                psu_var,
                strata_var,
                pweight_var,
                subpop_base,
                subpop_mask,
            }),
            quiet,
        )
    }

    fn exec_fmm_replay(&mut self, opts_raw: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_fmm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let opts_str = opts_raw.strip_prefix(',').unwrap_or(opts_raw);
        let disp = parse_fmm_display_opts(opts_str, self.level)?;
        let r_table = build_fmm_r_table(&res, disp.level);
        if !quiet {
            print_fmm_output(&res, self.dataset.as_ref(), &disp, false);
        }
        self.r_results.clear();
        self.r_matrices.insert("table".to_string(), r_table);
        Ok(())
    }

    fn exec_fmm_fit(
        &mut self,
        lhs: &str,
        rhs: &str,
        svy_ctx: Option<SvyFmmContext<'_>>,
        quiet: bool,
    ) -> Result<(), String> {
        let is_svy = svy_ctx.is_some();
        let (lhs_main, lhs_opts) = split_comma(lhs);

        // Extract optional [weight=exp] from lhs_main before qualifiers
        let (lhs_no_w, weight_spec_raw) = extract_bracket_weight(lhs_main);
        let (lhs_head, qualifiers) = split_qualifiers(&lhs_no_w)?;

        // Check if lhs_head contains a class count `#` (standard syntax) or not (hybrid syntax)
        let head_tokens: Vec<&str> = lhs_head.split_whitespace().collect();
        let standard_k: Option<usize> = if let Some(first) = head_tokens.first() {
            let k = first
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid number of classes: {first}")))?;
            if k < 1 {
                return Err(rc_err(198, "number of classes must be at least 1"));
            }
            Some(k)
        } else {
            None
        };

        // Parse fmmopts
        let parsed = parse_fmm_options(lhs_opts, self.level)?;
        let disp = parsed.disp;

        // Parse component specifications from rhs
        let raw_comps = if let Some(k) = standard_k {
            if rhs.trim().starts_with('(') {
                return Err(rc_err(198, "class count not allowed with hybrid syntax"));
            }
            vec![rhs.trim().to_string(); k]
        } else {
            parse_hybrid_components(rhs)?
        };
        let n_classes = raw_comps.len();
        if n_classes == 0 {
            return Err(rc_err(198, "fmm requires at least one component"));
        }

        // Parse each component's model, varlists, and options
        let mut parsed_comps = Vec::with_capacity(n_classes);
        let mut any_comp_lcprob = false;
        let mut any_non_pm = false;
        for rc_str in &raw_comps {
            let pc = parse_single_component(rc_str, standard_k.is_some())?;
            if pc.lcprob.is_some() {
                any_comp_lcprob = true;
            }
            if pc.model != "pointmass" {
                any_non_pm = true;
            }
            parsed_comps.push(pc);
        }
        if !any_non_pm {
            return Err(rc_err(198, "pointmass cannot be the only component in fmm"));
        }
        if any_comp_lcprob && parsed.global_lcprob.is_some() {
            return Err(rc_err(
                198,
                "lcprob() may not be specified in both fmm options and component specifications",
            ));
        }
        // Determine default lcbase per [FMM] fmm:
        //   standard syntax: 1 (0-based 0)
        //   hybrid syntax: first component without lcprob(), else 1
        let lcbase: usize = if let Some(lb) = parsed.lcbase {
            if lb == 0 || lb > n_classes {
                return Err(rc_err(198, format!("invalid lcbase({lb})")));
            }
            lb - 1
        } else if standard_k.is_some() || !any_comp_lcprob {
            0
        } else {
            parsed_comps
                .iter()
                .position(|pc| pc.lcprob.is_none())
                .unwrap_or(0)
        };

        // Check stset requirement if any component is streg
        let needs_st = parsed_comps.iter().any(|pc| pc.model == "streg");
        let (st_t_name, st_t0_name, st_d_name, st_st_name) = if needs_st {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(119, "data not st"))?;
            let has_st = ds.variable_index("_t").is_some()
                && ds.variable_index("_d").is_some()
                && ds.variable_index("_st").is_some();
            if !has_st {
                return Err(rc_err(119, "data not st; you must stset your data before using fmm: streg"));
            }
            ("_t", ds.variable_index("_t0").map(|_| "_t0"), "_d", "_st")
        } else {
            ("", None, "", "")
        };

        // Extract dataset, determine complete-case estimation sample
        let (
            components,
            lcprob_z,
            lcprob_names,
            lcprob_terms,
            lcprob_has_cons,
            sample_mask,
            weights,
            weight_kind,
            weight_exp,
            cluster_ids,
            svy_psu_ids,
            svy_strata_ids,
            svy_design_psus,
            svy_n_obs,
            svy_n_pop,
            svy_n_sub,
            svy_n_subpop,
            st_failures,
            st_time_at_risk,
            startvalues_resolved,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(2000, "no data in memory"))?;
            let n_total = ds.row_count();
            let mut mask = self.selected_mask(ds, &qualifiers)?;
            if let Some(sb) = svy_ctx.as_ref().and_then(|s| s.subpop_base) {
                for (r, m) in mask.iter_mut().enumerate() {
                    if !sb.get(r).copied().unwrap_or(false) {
                        *m = false;
                    }
                }
            }
            let st_col_opt = if needs_st {
                Some(ds.column_index(st_st_name)?)
            } else {
                None
            };

            // Determine weight column/kind
            let (wk, wexpr, wcol): (Option<String>, Option<String>, Option<usize>) =
                if let Some(pw_name) = svy_ctx.as_ref().and_then(|s| s.pweight_var) {
                    (
                        Some("pweight".to_string()),
                        Some(format!("= {pw_name}")),
                        Some(ds.column_index(pw_name)?),
                    )
                } else if is_svy {
                    (None, None, None)
                } else if let Some((kind_s, exp_s)) = weight_spec_raw {
                    let canon = match kind_s.to_ascii_lowercase().as_str() {
                        "fw" | "fwe" | "fwei" | "fweig" | "fweigh" | "fweight" => "fweight",
                        "iw" | "iwe" | "iwei" | "iweig" | "iweigh" | "iweight" => "iweight",
                        "pw" | "pwe" | "pwei" | "pweig" | "pweigh" | "pweight" => "pweight",
                        other => return Err(rc_err(198, format!("weight type {other} not allowed with fmm"))),
                    };
                    let wc = ds.column_index(exp_s.trim())?;
                    (Some(canon.to_string()), Some(format!("= {}", exp_s.trim())), Some(wc))
                } else {
                    (None, None, None)
                };

            // Determine cluster variable column
            let clust_col = match &parsed.vce {
                VceMode::Cluster(cname) => Some(ds.column_index(cname)?),
                _ => None,
            };
            let psu_col = match svy_ctx.as_ref().and_then(|s| s.psu_var) {
                Some(p) if p != "_n" => Some(ds.column_index(p)?),
                _ => None,
            };
            let strata_col = match svy_ctx.as_ref().and_then(|s| s.strata_var) {
                Some(s) => Some(ds.column_index(s)?),
                None => None,
            };
            let svy_subpop = svy_ctx.as_ref().and_then(|s| s.subpop_mask);

            // Filter mask for non-missing weights, cluster, svy vars, offsets, exposures, depvars, rhs, lcprob vars
            let mut req_vars: Vec<String> = Vec::new();
            if let Some(ref gl) = parsed.global_lcprob {
                for tok in gl {
                    collect_base_vars(tok, ds, &mut req_vars);
                }
            }
            for pc in &parsed_comps {
                if pc.model == "streg" {
                    req_vars.push(st_t_name.to_string());
                    req_vars.push(st_d_name.to_string());
                    if let Some(t0n) = st_t0_name {
                        req_vars.push(t0n.to_string());
                    }
                } else if pc.model != "intreg" && !pc.depvars.is_empty() {
                    req_vars.push(pc.depvars[0].clone());
                }
                for tok in &pc.indepvars {
                    collect_base_vars(tok, ds, &mut req_vars);
                }
                for tok in &pc.endog {
                    req_vars.push(tok.clone());
                }
                for tok in &pc.instruments {
                    collect_base_vars(tok, ds, &mut req_vars);
                }
                if let Some(ref lc) = pc.lcprob {
                    for tok in lc {
                        collect_base_vars(tok, ds, &mut req_vars);
                    }
                }
                if let Some(ref ov) = pc.offset {
                    req_vars.push(ov.clone());
                }
                if let Some(ref ev) = pc.exposure {
                    req_vars.push(ev.clone());
                }
                if let Some(ref lv) = pc.ll_var {
                    req_vars.push(lv.clone());
                }
                if let Some(ref uv) = pc.ul_var {
                    req_vars.push(uv.clone());
                }
                if let Some(ref tv) = pc.binom_trials_var {
                    req_vars.push(tv.clone());
                }
            }
            if let StartValuesSpecRaw::ClassId(ref cname) = parsed.startvalues_raw_enum {
                req_vars.push(cname.clone());
            }
            if let StartValuesSpecRaw::ClassPr(ref pnames) = parsed.startvalues_raw_enum {
                for pn in pnames {
                    req_vars.push(pn.clone());
                }
            }

            let req_cols: Vec<usize> = req_vars
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;

            // Check intreg rows: excluded only when BOTH lower and upper are missing
            let intreg_pairs: Vec<(usize, usize)> = parsed_comps
                .iter()
                .filter(|pc| pc.model == "intreg")
                .filter_map(|pc| {
                    if pc.depvars.len() >= 2 {
                        Some((
                            ds.column_index(&pc.depvars[0]).ok()?,
                            ds.column_index(&pc.depvars[1]).ok()?,
                        ))
                    } else {
                        None
                    }
                })
                .collect();

            let mut est_rows = Vec::new();
            let mut svy_nonsub_rows: Vec<(usize, f64)> = Vec::new();
            for (r, is_sel) in mask.iter_mut().enumerate().take(n_total) {
                if !*is_sel {
                    continue;
                }
                let mut ok = true;
                let mut row_w = 1.0;
                if let Some(wc) = wcol {
                    match ds.rows[r][wc].as_number() {
                        Some(w) if w.is_finite() => {
                            if w < 0.0 {
                                return Err(rc_err(402, "negative weights encountered"));
                            }
                            if wk.as_deref() == Some("fweight")
                                && (w - w.round()).abs() > 1e-9
                            {
                                return Err(rc_err(
                                    401,
                                    "may not use noninteger frequency weights",
                                ));
                            }
                            if w == 0.0 {
                                ok = false;
                            } else {
                                row_w = w;
                            }
                        }
                        _ => ok = false,
                    }
                }
                if ok {
                    if let Some(pc) = psu_col {
                        if ds.rows[r][pc].is_missing() {
                            ok = false;
                        }
                    }
                }
                if ok {
                    if let Some(sc) = strata_col {
                        if ds.rows[r][sc].is_missing() {
                            ok = false;
                        }
                    }
                }
                if !ok {
                    *is_sel = false;
                    continue;
                }
                let in_sub = svy_subpop.is_none_or(|sm| sm.get(r).copied().unwrap_or(false));
                if !in_sub {
                    *is_sel = false;
                    if is_svy {
                        svy_nonsub_rows.push((r, row_w));
                    }
                    continue;
                }
                if let Some(st_col) = st_col_opt {
                    if ds.rows[r][st_col].as_number().unwrap_or(0.0) == 0.0 {
                        ok = false;
                    }
                }
                if ok {
                    for &c in &req_cols {
                        if ds.rows[r][c].as_number().is_none() {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok {
                    for &(c1, c2) in &intreg_pairs {
                        if ds.rows[r][c1].as_number().is_none() && ds.rows[r][c2].as_number().is_none() {
                            ok = false;
                            break;
                        }
                    }
                }
                if ok {
                    if let Some(cc) = clust_col {
                        if matches!(ds.rows[r][cc], Cell::Missing | Cell::ExtendedMissing(_)) {
                            ok = false;
                        }
                    }
                }
                if ok {
                    est_rows.push(r);
                } else {
                    *is_sel = false;
                }
            }
            if est_rows.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            // Truncation bound validation/exclusion when all components are truncated
            if parsed_comps.iter().all(|pc| pc.model == "tpoisson") {
                for pc in &parsed_comps {
                    let dc = ds.column_index(&pc.depvars[0])?;
                    let lv_col = match &pc.ll_var {
                        Some(ln) => Some(ds.column_index(ln)?),
                        None => None,
                    };
                    for &r in &est_rows {
                        let yv = ds.rows[r][dc].as_number().unwrap_or(0.0);
                        let lval = if let Some(c) = pc.ll_const {
                            c
                        } else if let Some(lc) = lv_col {
                            ds.rows[r][lc].as_number().unwrap_or(0.0)
                        } else {
                            0.0
                        };
                        if yv <= lval {
                            return Err(rc_err(
                                459,
                                format!("{} has values <= ll()", pc.depvars[0]),
                            ));
                        }
                    }
                }
            } else if parsed_comps.iter().all(|pc| pc.model == "truncreg") {
                type TruncBound = (usize, Option<f64>, Option<usize>, Option<f64>, Option<usize>);
                let mut bounds: Vec<TruncBound> = Vec::with_capacity(parsed_comps.len());
                for pc in &parsed_comps {
                    let dc = ds.column_index(&pc.depvars[0])?;
                    let lc = match &pc.ll_var {
                        Some(ln) => Some(ds.column_index(ln)?),
                        None => None,
                    };
                    let uc = match &pc.ul_var {
                        Some(un) => Some(ds.column_index(un)?),
                        None => None,
                    };
                    bounds.push((dc, pc.ll_const, lc, pc.ul_const, uc));
                }
                let mut kept = Vec::with_capacity(est_rows.len());
                for r in est_rows {
                    let mut in_bounds = true;
                    for &(dc, lconst, lcol, uconst, ucol) in &bounds {
                        let yv = ds.rows[r][dc].as_number().unwrap_or(0.0);
                        let lo = lconst.or_else(|| lcol.and_then(|c| ds.rows[r][c].as_number()));
                        let hi = uconst.or_else(|| ucol.and_then(|c| ds.rows[r][c].as_number()));
                        if lo.is_some_and(|l| yv <= l) || hi.is_some_and(|u| yv >= u) {
                            in_bounds = false;
                            break;
                        }
                    }
                    if in_bounds {
                        kept.push(r);
                    } else {
                        mask[r] = false;
                    }
                }
                if kept.is_empty() {
                    return Err(rc_err(2000, "no observations"));
                }
                est_rows = kept;
            }

            let n = est_rows.len();
            let weights: Vec<f64> = if let Some(wc) = wcol {
                est_rows.iter().map(|&r| ds.rows[r][wc].as_number().unwrap_or(1.0)).collect()
            } else {
                vec![1.0; n]
            };
            let cluster_ids = clust_col.map(|cc| {
                est_rows
                    .iter()
                    .map(|&r| cell_to_group_key(&ds.rows[r][cc]))
                    .collect()
            });
            let psu_key_for_row = |r: usize| -> String {
                match psu_col {
                    Some(cc) => cell_to_group_key(&ds.rows[r][cc]),
                    None => r.to_string(),
                }
            };
            let strata_key_for_row = |r: usize| -> String {
                match strata_col {
                    Some(cc) => cell_to_group_key(&ds.rows[r][cc]),
                    None => "1".to_string(),
                }
            };
            let svy_psu_ids: Option<Vec<String>> = if is_svy {
                Some(est_rows.iter().map(|&r| psu_key_for_row(r)).collect())
            } else {
                None
            };
            let svy_strata_ids: Option<Vec<String>> = if is_svy {
                Some(est_rows.iter().map(|&r| strata_key_for_row(r)).collect())
            } else {
                None
            };
            let (svy_design_psus, svy_n_obs, svy_n_pop, svy_n_sub, svy_n_subpop) = if is_svy {
                let mut dps = Vec::with_capacity(est_rows.len() + svy_nonsub_rows.len());
                for &r in &est_rows {
                    dps.push((strata_key_for_row(r), psu_key_for_row(r)));
                }
                let mut nonsub_w = 0.0;
                for &(r, w) in &svy_nonsub_rows {
                    dps.push((strata_key_for_row(r), psu_key_for_row(r)));
                    nonsub_w += w;
                }
                let sub_w: f64 = weights.iter().sum();
                let n_obs_svy = est_rows.len() + svy_nonsub_rows.len();
                let (ns_opt, nsp_opt) = if svy_subpop.is_some() {
                    (Some(est_rows.len()), Some(sub_w))
                } else {
                    (None, None)
                };
                (dps, Some(n_obs_svy), Some(sub_w + nonsub_w), ns_opt, nsp_opt)
            } else {
                (Vec::new(), None, None, None, None)
            };

            // Build global lcprob design matrix Z
            let gl_tokens = parsed.global_lcprob.clone().unwrap_or_default();
            let (lc_names, lc_terms) = expand_rhs_design_with_cons(ds, &gl_tokens, &est_rows, true)?;
            let lc_z = eval_design_matrix(ds, &lc_terms, &est_rows, true)?;
            let mut lc_names_full = lc_names;
            lc_names_full.push("_cons".to_string());

            // Build per-component specs
            let mut components = Vec::with_capacity(n_classes);
            let mut st_fails_opt = None;
            let mut st_time_opt = None;

            for (c_idx, pc) in parsed_comps.iter().enumerate() {
                let (dep_name, y_vec) = if pc.model == "streg" {
                    let tc = ds.column_index(st_t_name)?;
                    let yv: Vec<f64> = est_rows.iter().map(|&r| ds.rows[r][tc].as_number().unwrap_or(0.0)).collect();
                    ("_t".to_string(), yv)
                } else {
                    let dc = ds.column_index(&pc.depvars[0])?;
                    let yv: Vec<f64> = est_rows
                        .iter()
                        .map(|&r| ds.rows[r][dc].as_number().unwrap_or(f64::NEG_INFINITY))
                        .collect();
                    (pc.depvars[0].clone(), yv)
                };

                let has_cons = !pc.noconstant && pc.model != "ologit" && pc.model != "oprobit" && pc.model != "pointmass";
                let (x_mat, x_names_full, x_terms) = if pc.model == "pointmass" {
                    (vec![vec![]; n], Vec::new(), Vec::new())
                } else if pc.model == "ivregress" {
                    let mut rhs_all = pc.indepvars.clone();
                    rhs_all.extend(pc.endog.iter().cloned());
                    let (mut xn, xt) = expand_rhs_design_with_cons(ds, &rhs_all, &est_rows, has_cons)?;
                    let xm = eval_design_matrix(ds, &xt, &est_rows, has_cons)?;
                    if has_cons {
                        xn.push("_cons".to_string());
                    }
                    (xm, xn, xt)
                } else {
                    let (mut xn, xt) = expand_rhs_design_with_cons(ds, &pc.indepvars, &est_rows, has_cons)?;
                    let xm = eval_design_matrix(ds, &xt, &est_rows, has_cons)?;
                    if has_cons {
                        xn.push("_cons".to_string());
                    }
                    (xm, xn, xt)
                };

                let offset = if let Some(ref ov) = pc.offset {
                    let oc = ds.column_index(ov)?;
                    est_rows.iter().map(|&r| ds.rows[r][oc].as_number().unwrap_or(0.0)).collect()
                } else if let Some(ref ev) = pc.exposure {
                    let ec = ds.column_index(ev)?;
                    est_rows
                        .iter()
                        .map(|&r| ds.rows[r][ec].as_number().unwrap_or(1.0).max(1e-300).ln())
                        .collect()
                } else {
                    vec![0.0; n]
                };
                let offset_name = pc.offset.clone().or_else(|| pc.exposure.as_ref().map(|e| format!("ln({e})")));

                let (comp_lcp_z, comp_lcp_names, comp_lcp_terms, comp_lcp_has_cons) = if let Some(ref cl) = pc.lcprob {
                    if c_idx == lcbase {
                        (None, None, None, true)
                    } else {
                        let (mut ln, lt) = expand_rhs_design_with_cons(ds, cl, &est_rows, true)?;
                        let lz = eval_design_matrix(ds, &lt, &est_rows, true)?;
                        ln.push("_cons".to_string());
                        (Some(lz), Some(ln), Some(lt), true)
                    }
                } else {
                    (None, None, None, true)
                };

                let pointmass_vals_for = |dep: &str| -> Vec<f64> {
                    parsed_comps
                        .iter()
                        .filter(|other| {
                            other.model == "pointmass"
                                && other
                                    .depvars
                                    .first()
                                    .is_some_and(|d| d.eq_ignore_ascii_case(dep))
                        })
                        .map(|other| other.pointmass_val as f64)
                        .collect()
                };
                let check_beta_support = |dep: &str, yv_all: &[f64]| -> Result<(), String> {
                    let pm_vals = pointmass_vals_for(dep);
                    for &yv in yv_all {
                        if !(yv > 0.0 && yv < 1.0)
                            && !pm_vals.iter().any(|&pv| (yv - pv).abs() < 1e-12)
                        {
                            return Err(rc_err(
                                459,
                                format!("{dep} must be strictly between 0 and 1"),
                            ));
                        }
                    }
                    Ok(())
                };

                let kind = match pc.model.as_str() {
                    "regress" => FmmComponentKind::Regress,
                    "betareg" => {
                        check_beta_support(&dep_name, &y_vec)?;
                        FmmComponentKind::Betareg { link: pc.link.unwrap_or(FmmLink::Logit) }
                    }
                    "cloglog" => FmmComponentKind::Cloglog,
                    "logit" => FmmComponentKind::Logit,
                    "probit" => FmmComponentKind::Probit,
                    "poisson" => FmmComponentKind::Poisson,
                    "nbreg" => FmmComponentKind::Nbreg { const_disp: pc.nb_const_disp },
                    "pointmass" => FmmComponentKind::Pointmass { value: pc.pointmass_val },
                    "glm" => {
                        let fam = pc.glm_family.unwrap_or(FmmGlmFamily::Gaussian);
                        if matches!(fam, FmmGlmFamily::Beta) {
                            check_beta_support(&dep_name, &y_vec)?;
                        }
                        let def_link = match fam {
                            FmmGlmFamily::Gaussian => FmmLink::Identity,
                            FmmGlmFamily::Bernoulli | FmmGlmFamily::Beta | FmmGlmFamily::Binomial => FmmLink::Logit,
                            _ => FmmLink::Log,
                        };
                        let trials = if let Some(k) = pc.binom_trials_const {
                            Some(vec![k; n])
                        } else if let Some(ref tv) = pc.binom_trials_var {
                            let tc = ds.column_index(tv)?;
                            Some(est_rows.iter().map(|&r| ds.rows[r][tc].as_number().unwrap_or(1.0)).collect())
                        } else {
                            None
                        };
                        FmmComponentKind::Glm {
                            family: fam,
                            link: pc.link.unwrap_or(def_link),
                            binom_trials: trials,
                            nb_const_disp: pc.nb_const_disp,
                        }
                    }
                    "intreg" => {
                        let uc = ds.column_index(&pc.depvars[1])?;
                        let yu: Vec<f64> = est_rows
                            .iter()
                            .map(|&r| ds.rows[r][uc].as_number().unwrap_or(f64::INFINITY))
                            .collect();
                        FmmComponentKind::Intreg { y_upper: yu }
                    }
                    "ivregress" => {
                        let mut endog_y = Vec::new();
                        for en in &pc.endog {
                            let ec = ds.column_index(en)?;
                            endog_y.push(est_rows.iter().map(|&r| ds.rows[r][ec].as_number().unwrap_or(0.0)).collect());
                        }
                        let mut z_rhs = pc.indepvars.clone();
                        z_rhs.extend(pc.instruments.iter().cloned());
                        let (mut zn, zt) = expand_rhs_design_with_cons(ds, &z_rhs, &est_rows, true)?;
                        let zm = eval_design_matrix(ds, &zt, &est_rows, true)?;
                        zn.push("_cons".to_string());
                        FmmComponentKind::Ivregress {
                            endog_names: pc.endog.clone(),
                            endog_y,
                            z_mat: zm,
                            z_names: zn,
                            z_has_cons: true,
                            z_terms: zt,
                        }
                    }
                    "mlogit" => {
                        let outcomes = sorted_unique(&y_vec);
                        let base_o = pc.baseoutcome.unwrap_or_else(|| {
                            // Stata default: most frequent outcome
                            let mut counts: Vec<(f64, usize)> = outcomes
                                .iter()
                                .map(|&o| (o, y_vec.iter().filter(|&&y| (y - o).abs() < 1e-12).count()))
                                .collect();
                            counts.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal)));
                            counts.first().map(|x| x.0).unwrap_or(0.0)
                        });
                        FmmComponentKind::Mlogit { outcomes, base_outcome: base_o }
                    }
                    "ologit" => FmmComponentKind::Ologit { categories: sorted_unique(&y_vec) },
                    "oprobit" => FmmComponentKind::Oprobit { categories: sorted_unique(&y_vec) },
                    "streg" => {
                        let dist = pc.st_dist.ok_or_else(|| rc_err(198, "distribution() is required with fmm: streg"))?;
                        let dc = ds.column_index(st_d_name)?;
                        let d_vec: Vec<f64> = est_rows.iter().map(|&r| if ds.rows[r][dc].as_number().unwrap_or(0.0) != 0.0 { 1.0 } else { 0.0 }).collect();
                        let t0_vec: Vec<f64> = if let Some(t0n) = st_t0_name {
                            let c0 = ds.column_index(t0n)?;
                            est_rows.iter().map(|&r| ds.rows[r][c0].as_number().unwrap_or(0.0).max(0.0)).collect()
                        } else {
                            vec![0.0; n]
                        };
                        let fails: f64 = d_vec.iter().zip(&weights).map(|(di, wi)| di * wi).sum();
                        let trisk: f64 = y_vec.iter().zip(&t0_vec).zip(&weights).map(|((t, t0), w)| (t - t0).max(0.0) * w).sum();
                        st_fails_opt = Some(fails);
                        st_time_opt = Some(trisk);
                        FmmComponentKind::Streg { dist, aft: pc.st_time, t0: t0_vec, d: d_vec }
                    }
                    "tobit" => {
                        let ll = resolve_bound_vec(ds, &est_rows, pc.ll_const, pc.ll_var.as_deref(), pc.ll_auto, &y_vec, true)?;
                        let ul = resolve_bound_vec(ds, &est_rows, pc.ul_const, pc.ul_var.as_deref(), pc.ul_auto, &y_vec, false)?;
                        FmmComponentKind::Tobit { ll, ul }
                    }
                    "tpoisson" => {
                        let lv = if let Some(c) = pc.ll_const {
                            vec![c; n]
                        } else if let Some(ref ln) = pc.ll_var {
                            let lc = ds.column_index(ln)?;
                            est_rows.iter().map(|&r| ds.rows[r][lc].as_number().unwrap_or(0.0)).collect()
                        } else {
                            vec![0.0; n]
                        };
                        FmmComponentKind::Tpoisson { ll: lv }
                    }
                    "truncreg" => {
                        let ll = resolve_bound_vec(ds, &est_rows, pc.ll_const, pc.ll_var.as_deref(), false, &y_vec, true)?;
                        let ul = resolve_bound_vec(ds, &est_rows, pc.ul_const, pc.ul_var.as_deref(), false, &y_vec, false)?;
                        FmmComponentKind::Truncreg { ll, ul }
                    }
                    other => return Err(rc_err(198, format!("fmm: unsupported model '{other}'"))),
                };

                components.push(FmmComponentSpec {
                    class_idx: c_idx,
                    kind,
                    depvar_name: dep_name,
                    y: y_vec,
                    x: x_mat,
                    x_names: x_names_full,
                    x_terms,
                    has_cons,
                    offset,
                    offset_name,
                    lcprob_z: comp_lcp_z,
                    lcprob_names: comp_lcp_names,
                    lcprob_terms: comp_lcp_terms,
                    lcprob_has_cons: comp_lcp_has_cons,
                    asis: pc.asis,
                });
            }

            // Resolve startvalues() variable references
            let sv_res = match &parsed.startvalues_raw_enum {
                StartValuesSpecRaw::Factor => StartValuesSpec::Factor,
                StartValuesSpecRaw::Zero => StartValuesSpec::Zero,
                StartValuesSpecRaw::RandomId { draws, seed } => StartValuesSpec::RandomId { draws: *draws, seed: *seed },
                StartValuesSpecRaw::RandomPr { draws, seed } => StartValuesSpec::RandomPr { draws: *draws, seed: *seed },
                StartValuesSpecRaw::Jitter { c_mag, v_mag, draws, seed } => StartValuesSpec::Jitter { c_mag: *c_mag, v_mag: *v_mag, draws: *draws, seed: *seed },
                StartValuesSpecRaw::ClassId(cname) => {
                    let cc = ds.column_index(cname)?;
                    let ids: Vec<usize> = est_rows.iter().map(|&r| ds.rows[r][cc].as_number().unwrap_or(0.0).round() as usize).collect();
                    StartValuesSpec::ClassId(ids)
                }
                StartValuesSpecRaw::ClassPr(pnames) => {
                    if pnames.len() != n_classes {
                        return Err(rc_err(198, format!("startvalues(classpr) requires {n_classes} variables")));
                    }
                    let pcols: Vec<usize> = pnames.iter().map(|pn| ds.column_index(pn)).collect::<Result<Vec<_>, _>>()?;
                    let mut prs = vec![vec![0.0; n_classes]; n];
                    for (i, &r) in est_rows.iter().enumerate() {
                        for (c, &pc) in pcols.iter().enumerate() {
                            prs[i][c] = ds.rows[r][pc].as_number().unwrap_or(0.0).max(0.0);
                        }
                    }
                    StartValuesSpec::ClassPr(prs)
                }
            };

            (
                components,
                lc_z,
                lc_names_full,
                lc_terms,
                true,
                mask,
                weights,
                wk,
                wexpr,
                cluster_ids,
                svy_psu_ids,
                svy_strata_ids,
                svy_design_psus,
                svy_n_obs,
                svy_n_pop,
                svy_n_sub,
                svy_n_subpop,
                st_fails_opt,
                st_time_opt,
                sv_res,
            )
        };

        // Resolve linear constraints() into full posted parameter vectors
        let mut resolved_constraints = Vec::new();
        if !parsed.constraint_ids.is_empty() {
            // Build temporary param metadata to match constraint terms
            let tmp_opts = FmmOptions {
                lclabel: parsed.lclabel.clone(),
                lcbase,
                lcinvariant: parsed.lcinvariant,
                vce: VceMode::Oim,
                cluster_ids: None,
                startvalues: StartValuesSpec::Zero,
                em_iterate: 0,
                em_tol: 1e-4,
                em_ltol: 1e-6,
                iterate: 0,
                tol: 1e-6,
                ltol: 1e-7,
                nrtol: 1e-5,
                nonrtol: false,
                difficult: false,
                technique: "nr".to_string(),
                log: false,
                trace: false,
                noestimate: true,
                from: None,
                constraints: Vec::new(),
            };
            let tmp_rng = self.rng_streams.entry(self.rngstream).or_insert_with(|| crate::rng::Mt64::new(crate::rng::DEFAULT_SEED));
            let tmp_res = fit_fmm(
                components.clone(),
                lcprob_z.clone(),
                lcprob_names.clone(),
                lcprob_has_cons,
                parsed.global_lcprob.is_some(),
                tmp_opts,
                sample_mask.clone(),
                weights.clone(),
                weight_kind.clone(),
                weight_exp.clone(),
                st_failures,
                st_time_at_risk,
                is_svy,
                tmp_rng,
                true,
            )?;
            for cid in &parsed.constraint_ids {
                let cstr = self
                    .constraints
                    .get(cid)
                    .ok_or_else(|| rc_err(111, format!("constraint {cid} not defined")))?;
                let pair = parse_fmm_constraint(cstr, &tmp_res.params)
                    .map_err(|e| rc_err(198, format!("constraint {cid}: {e}")))?;
                resolved_constraints.push(pair);
            }
        }

        // Resolve from() matrix name if given
        let from_vec = if let Some(ref fname) = parsed.from_name {
            let m = resolve_matrix(
                fname,
                &self.matrices,
                &self.e_matrices,
                &self.r_matrices,
                self.last_regression.as_ref(),
            )
            .ok_or_else(|| rc_err(111, format!("matrix {fname} not found")))?;
            Some(m.data.clone())
        } else {
            None
        };

        // Determine effective VCE mode
        let use_opg = parsed.is_opg;
        let eff_vce = if is_svy || weight_kind.as_deref() == Some("pweight") {
            VceMode::Robust
        } else if use_opg {
            VceMode::Oim
        } else {
            parsed.vce.clone()
        };

        let fmm_opts = FmmOptions {
            lclabel: parsed.lclabel.clone(),
            lcbase,
            lcinvariant: parsed.lcinvariant,
            vce: eff_vce,
            cluster_ids,
            startvalues: startvalues_resolved,
            em_iterate: parsed.em_iterate,
            em_tol: parsed.em_tol,
            em_ltol: parsed.em_ltol,
            iterate: parsed.iterate,
            tol: parsed.tol,
            ltol: parsed.ltol,
            nrtol: parsed.nrtol,
            nonrtol: parsed.nonrtol,
            difficult: parsed.difficult,
            technique: parsed.technique.clone(),
            log: parsed.log,
            trace: parsed.trace,
            noestimate: parsed.noestimate,
            from: from_vec,
            constraints: resolved_constraints,
        };

        let rng = self
            .rng_streams
            .entry(self.rngstream)
            .or_insert_with(|| crate::rng::Mt64::new(crate::rng::DEFAULT_SEED));

        let mut res = fit_fmm(
            components,
            lcprob_z,
            lcprob_names,
            lcprob_has_cons,
            parsed.global_lcprob.is_some(),
            fmm_opts,
            sample_mask,
            weights,
            weight_kind,
            weight_exp,
            st_failures,
            st_time_at_risk,
            is_svy,
            rng,
            quiet,
        )?;
        res.lcprob_terms = lcprob_terms;
        res.dataset_col_names = self
            .dataset
            .as_ref()
            .map(|ds| ds.variables.iter().map(|v| v.name.clone()).collect())
            .unwrap_or_default();

        if use_opg && !is_svy && !parsed.noestimate {
            apply_opg_vce(&mut res);
        }
        if is_svy && !parsed.noestimate {
            let n = res.n_rows;
            let psu = svy_psu_ids.unwrap_or_else(|| (0..n).map(|i| i.to_string()).collect::<Vec<String>>());
            let strata = svy_strata_ids.unwrap_or_else(|| vec!["1".to_string(); n]);
            apply_svy_vce(&mut res, &psu, &strata, &svy_design_psus);
            res.svy_n_obs = svy_n_obs;
            res.svy_n_pop = svy_n_pop;
            res.svy_n_sub = svy_n_sub;
            res.svy_n_subpop = svy_n_subpop;
        }

        // Store e(), r(table), e(sample), synced FittedRegression, and last_fmm
        let cmdline = if is_svy {
            format!("svy: fmm {lhs} : {rhs}")
        } else {
            format!("fmm {lhs} : {rhs}")
        };
        let r_table = build_fmm_r_table(&res, disp.level);
        self.store_fmm_results(&res, &cmdline, use_opg, r_table.clone());

        if !quiet {
            print_fmm_output(&res, self.dataset.as_ref(), &disp, parsed.noestimate);
        }
        self.r_results.clear();
        self.r_matrices.insert("table".to_string(), r_table);
        Ok(())
    }

    fn store_fmm_results(
        &mut self,
        res: &FmmResult,
        cmdline: &str,
        is_opg: bool,
        _r_table: StataMatrix,
    ) {
        let k = res.b.len();
        let mut eq_seen: Vec<String> = Vec::new();
        for pm in &res.params {
            if !eq_seen.contains(&pm.eq) {
                eq_seen.push(pm.eq.clone());
            }
        }
        let col_names: Vec<String> = res.params.iter().map(|pm| pm.col.clone()).collect();
        let col_eqs: Vec<String> = res.params.iter().map(|pm| pm.eq.clone()).collect();

        let mut e_res = HashMap::new();
        e_res.insert("cmd".to_string(), Cell::String("gsem".to_string()));
        e_res.insert("cmd2".to_string(), Cell::String("fmm".to_string()));
        e_res.insert("prefix".to_string(), Cell::String(if res.is_svy { "svy".to_string() } else { "fmm".to_string() }));
        e_res.insert("cmdline".to_string(), Cell::String(cmdline.to_string()));
        e_res.insert("depvar".to_string(), Cell::String(res.depvar_summary.clone()));
        e_res.insert("eqnames".to_string(), Cell::String(eq_seen.join(" ")));
        e_res.insert("title".to_string(), Cell::String("Finite mixture model".to_string()));
        e_res.insert("lclass".to_string(), Cell::String(res.lclabel.clone()));
        e_res.insert("opt".to_string(), Cell::String("ml".to_string()));
        e_res.insert("which".to_string(), Cell::String("max".to_string()));
        e_res.insert("method".to_string(), Cell::String("ml".to_string()));
        e_res.insert("ml_method".to_string(), Cell::String("lf1".to_string()));
        e_res.insert("user".to_string(), Cell::String("_fmm_eval".to_string()));
        e_res.insert("technique".to_string(), Cell::String("nr".to_string()));
        e_res.insert("properties".to_string(), Cell::String("b V".to_string()));
        e_res.insert("estat_cmd".to_string(), Cell::String("gsem_estat".to_string()));
        e_res.insert("predict".to_string(), Cell::String("gsem_p".to_string()));
        e_res.insert("marginsnotok".to_string(), Cell::String("DENsity DISTribution SURVival CLASSPOSTERiorpr SCores".to_string()));
        e_res.insert("marginsdefault".to_string(), Cell::String("predict(mu)".to_string()));
        e_res.insert(
            "N".to_string(),
            Cell::Number(res.svy_n_obs.map(|n| n as f64).unwrap_or(res.n_obs_eff)),
        );
        if let Some(ns) = res.svy_n_strata {
            e_res.insert("N_strata".to_string(), Cell::Number(ns as f64));
        }
        if let Some(np) = res.svy_n_psu {
            e_res.insert("N_psu".to_string(), Cell::Number(np as f64));
        }
        if let Some(df) = res.svy_df_r {
            e_res.insert("df_r".to_string(), Cell::Number(df as f64));
        }
        if let Some(pop) = res.svy_n_pop {
            e_res.insert("N_pop".to_string(), Cell::Number(pop));
        }
        if let Some(nsub) = res.svy_n_sub {
            e_res.insert("N_sub".to_string(), Cell::Number(nsub as f64));
        }
        if let Some(nsubp) = res.svy_n_subpop {
            e_res.insert("N_subpop".to_string(), Cell::Number(nsubp));
        }
        e_res.insert("k".to_string(), Cell::Number(k as f64));
        e_res.insert("k_eq".to_string(), Cell::Number(eq_seen.len() as f64));

        // k_dv: count distinct outcome variables across non-pointmass components
        let mut dvs: Vec<String> = Vec::new();
        for comp in &res.components {
            if comp.kind.is_pointmass() {
                continue;
            }
            let dn = if matches!(comp.kind, FmmComponentKind::Streg { .. }) {
                "_t".to_string()
            } else {
                comp.depvar_name.clone()
            };
            if !dvs.contains(&dn) {
                dvs.push(dn);
            }
            if let FmmComponentKind::Ivregress { ref endog_names, .. } = comp.kind {
                for en in endog_names {
                    if !dvs.contains(en) {
                        dvs.push(en.clone());
                    }
                }
            }
        }
        e_res.insert("k_dv".to_string(), Cell::Number(dvs.len() as f64));
        e_res.insert("ll".to_string(), Cell::Number(res.ll));
        e_res.insert("rank".to_string(), Cell::Number(res.rank as f64));
        e_res.insert("ic".to_string(), Cell::Number(res.ic as f64));
        e_res.insert("rc".to_string(), Cell::Number(res.rc as f64));
        e_res.insert("converged".to_string(), Cell::Number(if res.converged { 1.0 } else { 0.0 }));

        if let Some(ref wt) = res.weight_kind {
            e_res.insert("wtype".to_string(), Cell::String(wt.clone()));
        }
        if let Some(ref we) = res.weight_exp {
            e_res.insert("wexp".to_string(), Cell::String(we.clone()));
        }

        let vce_str = if res.is_svy {
            "linearized"
        } else if is_opg {
            "opg"
        } else {
            match &res.vce_mode {
                VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => "robust",
                VceMode::Cluster(cv) => {
                    e_res.insert("clustvar".to_string(), Cell::String(cv.clone()));
                    "cluster"
                }
                _ => "oim",
            }
        };
        e_res.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        if vce_str == "robust" || vce_str == "cluster" {
            e_res.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        } else if vce_str == "opg" {
            e_res.insert("vcetype".to_string(), Cell::String("OPG".to_string()));
        } else if vce_str == "linearized" {
            e_res.insert("vcetype".to_string(), Cell::String("Linearized".to_string()));
        }
        if let Some(nc) = res.n_clust {
            e_res.insert("N_clust".to_string(), Cell::Number(nc as f64));
        }

        for (c, comp) in res.components.iter().enumerate() {
            e_res.insert(format!("model{}", c + 1), Cell::String(comp.kind.model_name().to_string()));
            if let Some(ref on) = comp.offset_name {
                e_res.insert(format!("offset{}", c + 1), Cell::String(on.clone()));
            }
        }

        let mut e_mats = HashMap::new();
        let mut b_mat = StataMatrix::new(1, k, res.b.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = col_names.clone();
        b_mat.col_eqs = col_eqs.clone();
        e_mats.insert("b".to_string(), b_mat);

        let v_flat: Vec<f64> = res.vcov.iter().flat_map(|r| r.iter().copied()).collect();
        let mut v_mat = StataMatrix::new(k, k, v_flat);
        v_mat.row_names = col_names.clone();
        v_mat.row_eqs = col_eqs.clone();
        v_mat.col_names = col_names.clone();
        v_mat.col_eqs = col_eqs.clone();
        e_mats.insert("V".to_string(), v_mat);

        let vmb_flat: Vec<f64> = res.vcov_modelbased.iter().flat_map(|r| r.iter().copied()).collect();
        let mut vmb_mat = StataMatrix::new(k, k, vmb_flat);
        vmb_mat.row_names = col_names.clone();
        vmb_mat.row_eqs = col_eqs.clone();
        vmb_mat.col_names = col_names.clone();
        vmb_mat.col_eqs = col_eqs.clone();
        e_mats.insert("V_modelbased".to_string(), vmb_mat);

        let pclass_vec: Vec<f64> = res.params.iter().map(|pm| pm.pclass as usize as f64).collect();
        let mut bp_mat = StataMatrix::new(1, k, pclass_vec);
        bp_mat.col_names = col_names.clone();
        bp_mat.col_eqs = col_eqs.clone();
        e_mats.insert("b_pclass".to_string(), bp_mat);

        let mut g_mat = StataMatrix::new(1, k, res.gradient.clone());
        g_mat.col_names = col_names;
        g_mat.col_eqs = col_eqs;
        e_mats.insert("gradient".to_string(), g_mat);

        let mut ilog_data = vec![0.0; 20];
        for (i, &lv) in res.ilog.iter().take(20).enumerate() {
            ilog_data[i] = lv;
        }
        e_mats.insert("ilog".to_string(), StataMatrix::new(1, 20, ilog_data));

        let mut lk_mat = StataMatrix::new(1, 1, vec![res.n_classes as f64]);
        lk_mat.col_names = vec![res.lclabel.clone()];
        e_mats.insert("lclass_k_levels".to_string(), lk_mat);

        let mut lb_mat = StataMatrix::new(1, 1, vec![(res.lcbase + 1) as f64]);
        lb_mat.col_names = vec![res.lclabel.clone()];
        e_mats.insert("lclass_bases".to_string(), lb_mat);

        e_mats.insert("_N".to_string(), StataMatrix::new(1, res.n_classes, vec![res.n_obs_eff; res.n_classes]));

        if let Some(ref cns) = res.cns_mat {
            let nrows = cns.len();
            let ncols = k + 1;
            let flat: Vec<f64> = cns.iter().flat_map(|r| r.iter().copied()).collect();
            e_mats.insert("Cns".to_string(), StataMatrix::new(nrows, ncols, flat));
        }

        // Ordinal / mlogit category metadata
        for comp in &res.components {
            match &comp.kind {
                FmmComponentKind::Ologit { categories } | FmmComponentKind::Oprobit { categories } => {
                    e_res.insert("k_cat1".to_string(), Cell::Number(categories.len() as f64));
                    e_mats.insert("cat1".to_string(), StataMatrix::new(1, categories.len(), categories.clone()));
                }
                FmmComponentKind::Mlogit { outcomes, .. } => {
                    e_res.insert("k_out1".to_string(), Cell::Number(outcomes.len() as f64));
                    e_mats.insert("out1".to_string(), StataMatrix::new(1, outcomes.len(), outcomes.clone()));
                }
                _ => {}
            }
        }

        // Build coefficient maps for _b[]/_se[], lincom, nlcom, test, testnl
        let (b_map, se_map, reg) = build_fmm_postest_state(res, &e_res);

        self.e_results = e_res;
        self.e_matrices = e_mats;
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(res.sample_mask.clone());
        self.last_regression = Some(reg);
        self.last_me = None;
        self.last_fmm = Some(res.clone());
    }

    #[allow(clippy::too_many_arguments)]
    fn post_fmm_derived_estimates(
        &mut self,
        cmd: &str,
        title: &str,
        extra_strings: &[(&str, &str)],
        ests: &[f64],
        vcov: &[Vec<f64>],
        col_names: &[String],
        col_eqs: &[String],
        res: &FmmResult,
    ) {
        let m = ests.len();
        let mut e_res = HashMap::new();
        e_res.insert("cmd".to_string(), Cell::String(cmd.to_string()));
        e_res.insert(
            "N".to_string(),
            Cell::Number(res.svy_n_obs.map(|n| n as f64).unwrap_or(res.n_obs_eff)),
        );
        if let Some(ns) = res.svy_n_strata {
            e_res.insert("N_strata".to_string(), Cell::Number(ns as f64));
        }
        if let Some(np) = res.svy_n_psu {
            e_res.insert("N_psu".to_string(), Cell::Number(np as f64));
        }
        if let Some(df) = res.svy_df_r {
            e_res.insert("df_r".to_string(), Cell::Number(df as f64));
        }
        if let Some(pop) = res.svy_n_pop {
            e_res.insert("N_pop".to_string(), Cell::Number(pop));
        }
        if let Some(nsub) = res.svy_n_sub {
            e_res.insert("N_sub".to_string(), Cell::Number(nsub as f64));
        }
        if let Some(nsubp) = res.svy_n_subpop {
            e_res.insert("N_subpop".to_string(), Cell::Number(nsubp));
        }
        e_res.insert("title".to_string(), Cell::String(title.to_string()));
        e_res.insert("properties".to_string(), Cell::String("b V".to_string()));
        for &(k, v) in extra_strings {
            e_res.insert(k.to_string(), Cell::String(v.to_string()));
        }
        let mut b_mat = StataMatrix::new(1, m, ests.to_vec());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.col_names = col_names.to_vec();
        b_mat.col_eqs = col_eqs.to_vec();
        let v_flat: Vec<f64> = vcov.iter().flat_map(|r| r.iter().copied()).collect();
        let mut v_mat = StataMatrix::new(m, m, v_flat);
        v_mat.row_names = col_names.to_vec();
        v_mat.row_eqs = col_eqs.to_vec();
        v_mat.col_names = col_names.to_vec();
        v_mat.col_eqs = col_eqs.to_vec();

        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        let mut ses = Vec::with_capacity(m);
        for (i, nm) in col_names.iter().enumerate() {
            let se = vcov[i][i].max(0.0).sqrt();
            ses.push(se);
            b_map.insert(nm.clone(), ests[i]);
            se_map.insert(nm.clone(), se);
            if !col_eqs.get(i).map(|s| s.is_empty()).unwrap_or(true) {
                let full = format!("{}:{nm}", col_eqs[i]);
                b_map.insert(full.clone(), ests[i]);
                se_map.insert(full, se);
            }
            let bn = nm.replace(&format!("1.{}", res.lclabel), &format!("1bn.{}", res.lclabel));
            if bn != *nm {
                b_map.insert(bn.clone(), ests[i]);
                se_map.insert(bn, se);
            }
        }
        let reg = FittedRegression {
            kind: ModelKind::Mlogit,
            depvar_col: 0,
            depvar_name: res.depvar_summary.clone(),
            term_names: col_names.to_vec(),
            terms: Vec::new(),
            coefs: ests.to_vec(),
            ses,
            vcov: vcov.to_vec(),
            noconstant: true,
            sample_mask: res.sample_mask.clone(),
            n_obs: res.n_obs_eff.round() as usize,
            df_m: m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: m,
            vce: res.vce_mode.clone(),
            n_clust: res.n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: e_res.clone(),
        };
        self.e_results = e_res;
        self.e_matrices.clear();
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.e_sample = Some(res.sample_mask.clone());
        self.last_regression = Some(reg);
        self.last_me = None;
        self.last_fmm = None;
    }

    // ========================================================================
    // estat eform / estat lcmean / estat lcprob
    // ========================================================================

    pub(super) fn exec_fmm_estat_eform(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_fmm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_str) = split_comma(rest);
        let disp = parse_fmm_display_opts(opts_str, self.level)?;
        let eq_filter: Vec<String> = split_names(main.trim());

        let zcrit = normal_inv_cdf(0.5 + 0.5 * (disp.level / 100.0));
        let alpha = 1.0 - disp.level / 100.0;

        // Collect selected non-aux non-lcprob indices
        let selected_eqs: Vec<String> = if eq_filter.is_empty() {
            res.components
                .iter()
                .find(|c| !c.kind.is_pointmass())
                .map(|c| {
                    let dep = if matches!(c.kind, FmmComponentKind::Streg { .. }) {
                        "_t".to_string()
                    } else {
                        c.depvar_name.clone()
                    };
                    vec![dep]
                })
                .unwrap_or_default()
        } else {
            eq_filter
        };

        let sel_indices: Vec<usize> = res
            .params
            .iter()
            .enumerate()
            .filter(|(_, pm)| {
                !pm.is_lcprob
                    && !pm.is_aux
                    && selected_eqs.iter().any(|eq| eq.eq_ignore_ascii_case(&pm.eq) || pm.eq.ends_with(&format!(".{eq}")))
            })
            .map(|(j, _)| j)
            .collect();

        if sel_indices.is_empty() {
            return Err(rc_err(303, "equation not found"));
        }

        let m = sel_indices.len();
        let mut rt_data = vec![f64::NAN; 9 * m];
        let mut cnames = Vec::with_capacity(m);
        let mut ceqs = Vec::with_capacity(m);
        for (col_i, &j) in sel_indices.iter().enumerate() {
            let pm = &res.params[j];
            let b = res.b[j];
            let se = res.vcov[j][j].max(0.0).sqrt();
            let eb = b.exp();
            let ese = eb * se;
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            let ll = (b - zcrit * se).exp();
            let ul = (b + zcrit * se).exp();
            rt_data[col_i] = eb;
            rt_data[m + col_i] = ese;
            rt_data[2 * m + col_i] = z;
            rt_data[3 * m + col_i] = p;
            rt_data[4 * m + col_i] = ll;
            rt_data[5 * m + col_i] = ul;
            rt_data[6 * m + col_i] = f64::NAN;
            rt_data[7 * m + col_i] = zcrit;
            rt_data[8 * m + col_i] = 1.0;
            cnames.push(pm.col.clone());
            ceqs.push(pm.eq.clone());
        }
        let mut r_table = StataMatrix::new(9, m, rt_data);
        r_table.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect();
        r_table.col_names = cnames;
        r_table.col_eqs = ceqs;

        if !quiet {
            let _ = alpha;
            let lvl_s = fmt_level(disp.level);
            println!("{:<56} Number of obs = {:>6}", "Finite mixture model", fmt_comma_int(res.n_obs_eff.round() as i64));
            println!("Log likelihood = {}", coef_table::fmt_g(res.ll, 10));
            println!();
            for (c, comp) in res.components.iter().enumerate() {
                if comp.kind.is_pointmass() {
                    continue;
                }
                let dep = if matches!(comp.kind, FmmComponentKind::Streg { .. }) { "_t".to_string() } else { comp.depvar_name.clone() };
                let c_idxs: Vec<usize> = sel_indices.iter().copied().filter(|&j| res.params[j].class_idx == Some(c)).collect();
                if c_idxs.is_empty() {
                    continue;
                }
                let title = comp.kind.eform_label();
                println!("Class:    {}", c + 1);
                println!("Response: {dep}");
                println!("Model:    {}", comp.kind.display_model());
                println!();
                println!("------------------------------------------------------------------------------");
                println!("{:>13} | {:>10}   {:>9}  {:>7}  {:>5}     [{lvl_s}% conf. interval]", "", title, "Std. err.", "z", "P>|z|");
                println!("--------------+---------------------------------------------------------------");
                let mut cur_eq = String::new();
                for &j in &c_idxs {
                    let pm = &res.params[j];
                    if pm.eq != cur_eq {
                        println!("{:>13} |", abbrev_13(&pm.eq));
                        cur_eq = pm.eq.clone();
                    }
                    let b = res.b[j];
                    let se = res.vcov[j][j].max(0.0).sqrt();
                    let eb = b.exp();
                    let ese = eb * se;
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
                    let ll = (b - zcrit * se).exp();
                    let ul = (b + zcrit * se).exp();
                    let dname = format_coef_row_label(&pm.display_name, self.dataset.as_ref());
                    println!(
                        "{:>13} | {:>10}  {:>10} {:>7.2}  {:>5.3}    {:>10}  {:>10}",
                        abbrev_13(&dname),
                        fmt_coef(eb),
                        fmt_coef(ese),
                        z,
                        p,
                        fmt_coef(ll),
                        fmt_coef(ul)
                    );
                }
                println!("------------------------------------------------------------------------------");
                println!();
            }
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("table".to_string(), r_table);
        Ok(())
    }

    pub(super) fn exec_fmm_estat_lcmean(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_fmm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_, opts_str) = split_comma(rest);
        let mut nose = false;
        let mut post = false;
        let disp = parse_fmm_display_opts(opts_str, self.level)?;
        for tok in split_option_tokens(opts_str) {
            match tok.to_ascii_lowercase().as_str() {
                "nose" => nose = true,
                "post" => post = true,
                _ => {}
            }
        }

        // Collect (class_idx, depvar_name, outcome_idx, outcome_label)
        let mut entries: Vec<(usize, String, usize, String)> = Vec::new();
        for (c, comp) in res.components.iter().enumerate() {
            if comp.kind.is_pointmass() {
                continue;
            }
            let dep = if matches!(comp.kind, FmmComponentKind::Streg { .. }) {
                "_t".to_string()
            } else {
                comp.depvar_name.clone()
            };
            if let Some(levels) = comp.kind.outcome_levels() {
                for (oi, &lv) in levels.iter().enumerate() {
                    entries.push((c, dep.clone(), oi, format!("{}", c + 1) + &format!(".{dep}#{}", fmt_num_compact(lv))));
                }
            } else if let FmmComponentKind::Ivregress { ref endog_names, .. } = comp.kind {
                entries.push((c, dep.clone(), 0, format!("{}.{dep}", c + 1)));
                for (ei, en) in endog_names.iter().enumerate() {
                    entries.push((c, en.clone(), 1 + ei, format!("{}.{en}", c + 1)));
                }
            } else {
                entries.push((c, dep.clone(), 0, format!("{}.{}", c + 1, res.lclabel)));
            }
        }

        let wsum: f64 = res.weights.iter().sum::<f64>().max(1e-12);
        let eval_means = |v: &[f64]| -> Vec<f64> {
            let mut out = Vec::with_capacity(entries.len());
            let mut cache: HashMap<(usize, usize), Vec<f64>> = HashMap::new();
            for &(c, _, oi, _) in &entries {
                let mus = cache.entry((c, oi)).or_insert_with(|| {
                    predict_component_vectors(&res, v, c, None, None, false, oi).1
                });
                let mean = mus.iter().zip(&res.weights).map(|(m, w)| m * w).sum::<f64>() / wsum;
                out.push(mean);
            }
            out
        };

        let (means, vcov) = if nose {
            (eval_means(&res.u_hat), vec![vec![0.0; entries.len()]; entries.len()])
        } else {
            delta_method_vcov_free(&res, eval_means)
        };

        let m = entries.len();
        let zcrit = normal_inv_cdf(0.5 + 0.5 * (disp.level / 100.0));
        let title = "Latent class marginal means".to_string();

        if !quiet {
            let lvl_s = fmt_level(disp.level);
            println!("{:<56} Number of obs = {:>6}", title, fmt_comma_int(res.n_obs_eff.round() as i64));
            if m == 1 {
                let (c, ref dep, _, _) = entries[0];
                println!("Expression: Predicted mean (number of outcome in class {}.{}),", c + 1, res.lclabel);
                println!("            predict(outcome({dep}) class({}))", c + 1);
            }
            println!();
            if nose {
                println!("--------------");
                println!("{:>13} | {:>10}", "", "Margin");
                println!("--------------+-----------");
                for (i, (c, dep, _, _)) in entries.iter().enumerate() {
                    println!("{:>13} |", c + 1);
                    println!("{:>13} | {:>10}", abbrev_13(dep), fmt_coef(means[i]));
                }
                println!("--------------");
            } else {
                println!("------------------------------------------------------------------------------");
                println!("{:>13} | {:>10}  {:>10} {:>7}  {:>5}     [{lvl_s}% conf. interval]", "", "Margin", "Delta-method std. err.", "z", "P>|z|");
                println!("--------------+---------------------------------------------------------------");
                let mut prev_c: Option<usize> = None;
                for (i, (c, dep, _, _)) in entries.iter().enumerate() {
                    if prev_c != Some(*c) {
                        println!("{:>13} |", c + 1);
                        prev_c = Some(*c);
                    }
                    let est = means[i];
                    let se = vcov[i][i].max(0.0).sqrt();
                    let z = if se > 0.0 { est / se } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
                    let ll = est - zcrit * se;
                    let ul = est + zcrit * se;
                    println!(
                        "{:>13} | {:>10}  {:>10} {:>7.2}  {:>5.3}    {:>10}  {:>10}",
                        abbrev_13(dep),
                        fmt_coef(est),
                        fmt_coef(se),
                        z,
                        p,
                        fmt_coef(ll),
                        fmt_coef(ul)
                    );
                }
                println!("------------------------------------------------------------------------------");
            }
        }

        let col_names: Vec<String> = entries.iter().map(|e| e.3.clone()).collect();
        let mut r_b = StataMatrix::new(1, m, means.clone());
        r_b.row_names = vec!["y1".to_string()];
        r_b.col_names = col_names.clone();
        let v_flat: Vec<f64> = vcov.iter().flat_map(|r| r.iter().copied()).collect();
        let mut r_v = StataMatrix::new(m, m, v_flat);
        r_v.row_names = col_names.clone();
        r_v.col_names = col_names.clone();
        let mut rt_data = vec![f64::NAN; 9 * m];
        for i in 0..m {
            let est = means[i];
            let se = if nose { f64::NAN } else { vcov[i][i].max(0.0).sqrt() };
            let z = if se.is_finite() && se > 0.0 { est / se } else { f64::NAN };
            let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            rt_data[i] = est;
            rt_data[m + i] = se;
            rt_data[2 * m + i] = z;
            rt_data[3 * m + i] = p;
            rt_data[4 * m + i] = if se.is_finite() { est - zcrit * se } else { f64::NAN };
            rt_data[5 * m + i] = if se.is_finite() { est + zcrit * se } else { f64::NAN };
            rt_data[7 * m + i] = zcrit;
            rt_data[8 * m + i] = 0.0;
        }
        let mut r_table = StataMatrix::new(9, m, rt_data);
        r_table.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect();
        r_table.col_names = col_names.clone();

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(res.n_obs_eff));
        self.r_results.insert("title".to_string(), Cell::String(title.clone()));
        self.r_results.insert("level".to_string(), Cell::Number(disp.level));
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);

        if post {
            let col_eqs = vec![String::new(); col_names.len()];
            self.post_fmm_derived_estimates(
                "margins",
                &title,
                &[],
                &means,
                &vcov,
                &col_names,
                &col_eqs,
                &res,
            );
        }
        Ok(())
    }

    pub(super) fn exec_fmm_estat_lcprob(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_fmm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (_, opts_str) = split_comma(rest);
        let mut posterior = false;
        let mut nose = false;
        let mut post = false;
        let disp = parse_fmm_display_opts(opts_str, self.level)?;
        for tok in split_option_tokens(opts_str) {
            match tok.to_ascii_lowercase().as_str() {
                "classposteriorpr" | "classposterior" | "classpost" => posterior = true,
                "classpr" => posterior = false,
                "nose" => nose = true,
                "post" => post = true,
                _ => {}
            }
        }

        let g = res.n_classes;
        let (probs, vcov) = if nose {
            (eval_marginal_class_probs(&res, &res.u_hat, posterior), vec![vec![0.0; g]; g])
        } else {
            delta_method_vcov_free(&res, |v| eval_marginal_class_probs(&res, v, posterior))
        };

        let zcrit = normal_inv_cdf(0.5 + 0.5 * (disp.level / 100.0));
        let title = if posterior {
            "Latent class marginal posterior probabilities".to_string()
        } else {
            "Latent class marginal probabilities".to_string()
        };

        let logit_ci = |p: f64, se: f64| -> (f64, f64) {
            if !se.is_finite() || se <= 0.0 || p <= 1e-12 || p >= 1.0 - 1e-12 {
                return (p, p);
            }
            let l = (p / (1.0 - p)).ln();
            let se_l = se / (p * (1.0 - p));
            (invlogit(l - zcrit * se_l), invlogit(l + zcrit * se_l))
        };

        if !quiet {
            let lvl_s = fmt_level(disp.level);
            println!("{:<56} Number of obs = {:>6}", title, fmt_comma_int(res.n_obs_eff.round() as i64));
            println!();
            if nose {
                println!("--------------");
                println!("{:>13} | {:>10}", "", "Margin");
                println!("--------------+-----------");
                println!("{:>13} |", abbrev_13(&res.lclabel));
                for (c, &p) in probs.iter().enumerate() {
                    println!("{:>13} | {:>10}", c + 1, fmt_coef(p));
                }
                println!("--------------");
            } else {
                println!("------------------------------------------------------------");
                println!("{:>13} | {:>10}  {:>10}     [{lvl_s}% conf. interval]", "", "Margin", "Delta-method std. err.");
                println!("--------------+---------------------------------------------");
                println!("{:>13} |", abbrev_13(&res.lclabel));
                for (c, &p) in probs.iter().enumerate() {
                    let se = vcov[c][c].max(0.0).sqrt();
                    let (ll, ul) = logit_ci(p, se);
                    println!(
                        "{:>13} | {:>10}  {:>10}    {:>10}  {:>10}",
                        c + 1,
                        fmt_coef(p),
                        fmt_coef(se),
                        fmt_coef(ll),
                        fmt_coef(ul)
                    );
                }
                println!("------------------------------------------------------------");
            }
        }

        let col_names: Vec<String> = (1..=g).map(|c| format!("{c}.{}", res.lclabel)).collect();
        let mut r_b = StataMatrix::new(1, g, probs.clone());
        r_b.row_names = vec!["y1".to_string()];
        r_b.col_names = col_names.clone();
        let v_flat: Vec<f64> = vcov.iter().flat_map(|r| r.iter().copied()).collect();
        let mut r_v = StataMatrix::new(g, g, v_flat);
        r_v.row_names = col_names.clone();
        r_v.col_names = col_names.clone();
        let mut rt_data = vec![f64::NAN; 9 * g];
        for c in 0..g {
            let p = probs[c];
            let se = if nose { f64::NAN } else { vcov[c][c].max(0.0).sqrt() };
            let (ll, ul) = if nose { (f64::NAN, f64::NAN) } else { logit_ci(p, se) };
            rt_data[c] = p;
            rt_data[g + c] = se;
            rt_data[4 * g + c] = ll;
            rt_data[5 * g + c] = ul;
            rt_data[7 * g + c] = zcrit;
            rt_data[8 * g + c] = 0.0;
        }
        let mut r_table = StataMatrix::new(9, g, rt_data);
        r_table.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect();
        r_table.col_names = col_names.clone();

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(res.n_obs_eff));
        self.r_results.insert("title".to_string(), Cell::String(title.clone()));
        self.r_results.insert("level".to_string(), Cell::Number(disp.level));
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);

        if post {
            let col_eqs = vec![String::new(); col_names.len()];
            let extra = [(
                "classposteriorpr",
                if posterior { "classposteriorpr" } else { "" },
            )];
            self.post_fmm_derived_estimates(
                "margins",
                &title,
                &extra,
                &probs,
                &vcov,
                &col_names,
                &col_eqs,
                &res,
            );
        }
        Ok(())
    }

    // ========================================================================
    // predict after fmm
    // ========================================================================

    pub(super) fn exec_fmm_predict(&mut self, rest: &str) -> Result<(), String> {
        let res = self
            .last_fmm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main, opts_str) = split_comma(rest);
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let raw_toks = split_names(&vars_raw);
        let (vtype, var_specs) = match raw_toks.first().map(|s| s.to_ascii_lowercase()).as_deref() {
            Some("byte") => (VariableType::Byte, &raw_toks[1..]),
            Some("int") => (VariableType::Int, &raw_toks[1..]),
            Some("long") => (VariableType::Long, &raw_toks[1..]),
            Some("float") => (VariableType::Float, &raw_toks[1..]),
            Some("double") => (VariableType::Double, &raw_toks[1..]),
            _ => (VariableType::Float, raw_toks.as_slice()),
        };
        if var_specs.is_empty() {
            return Err(rc_err(198, "predict requires new variable name(s) or stub*"));
        }

        let mut stat: Option<&'static str> = None;
        let mut marginal = false;
        let mut pmarginal = false;
        let mut nooffset = false;
        let mut class_filter: Option<usize> = None;
        let mut outcome_specified: Option<usize> = None;

        for tok in split_option_tokens(opts_str) {
            let low = tok.to_ascii_lowercase();
            if low == "mu" {
                stat = Some("mu");
            } else if low == "eta" {
                stat = Some("eta");
            } else if low == "density" || low == "dens" || low == "den" {
                stat = Some("density");
            } else if low == "distribution" || low == "dist" {
                stat = Some("distribution");
            } else if low == "survival" || low == "surv" {
                stat = Some("survival");
            } else if low == "classpr" {
                stat = Some("classpr");
            } else if low == "classposteriorpr" || low == "classposterior" || low == "classpost" {
                stat = Some("classposteriorpr");
            } else if low == "scores" || low == "score" {
                stat = Some("scores");
            } else if low == "marginal" || low == "marg" {
                marginal = true;
            } else if low == "pmarginal" || low == "pmarg" {
                pmarginal = true;
            } else if low == "nooffset" || low == "nooff" {
                nooffset = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["class", "cl"]) {
                let s = inner.trim();
                let num_s = s.split('.').next().unwrap_or(s);
                let ci = num_s
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid class({inner})")))?;
                if ci == 0 || ci > res.n_classes {
                    return Err(rc_err(198, format!("class {ci} out of range 1..{}", res.n_classes)));
                }
                class_filter = Some(ci - 1);
            } else if let Some(inner) = parse_paren_option(&tok, &["outcome", "out"]) {
                let parts: Vec<&str> = inner.split_whitespace().collect();
                let target_lvl = if parts.len() >= 2 {
                    Some(parts[1])
                } else if let Some((lvl, _)) = inner.split_once('.') {
                    Some(lvl)
                } else {
                    None
                };
                if let Some(lv_s) = target_lvl {
                    if let Some(hash_s) = lv_s.strip_prefix('#') {
                        let k = hash_s.parse::<usize>().unwrap_or(1);
                        outcome_specified = Some(k.saturating_sub(1));
                    } else if let Ok(v) = lv_s.parse::<f64>() {
                        if let Some(levels) = res.components.iter().find_map(|c| c.kind.outcome_levels()) {
                            outcome_specified = Some(levels.iter().position(|&l| (l - v).abs() < 1e-12).unwrap_or(0));
                        }
                    }
                }
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in predict after fmm")));
            }
        }

        let stat_eff = stat.unwrap_or_else(|| {
            if !self.options.quiet {
                println!("(option mu assumed)");
            }
            "mu"
        });
        if marginal && !matches!(stat_eff, "mu" | "density") {
            return Err(rc_err(198, "marginal is allowed only with mu and density"));
        }
        if pmarginal && stat_eff != "mu" {
            return Err(rc_err(198, "pmarginal is allowed only with mu"));
        }
        if stat_eff == "survival" && !res.components.iter().any(|c| matches!(c.kind, FmmComponentKind::Streg { .. })) {
            return Err(rc_err(198, "survival is allowed only for streg outcomes"));
        }
        if stat_eff == "distribution" && res.components.iter().any(|c| matches!(c.kind, FmmComponentKind::Mlogit { .. })) {
            return Err(rc_err(198, "distribution is not allowed for mlogit outcomes"));
        }

        // Compute predicted columns (on sample rows; map back to dataset rows with missing outside mask)
        let n_total = self.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?.row_count();
        let qual_mask = self.selected_mask(self.dataset.as_ref().unwrap(), &qualifiers)?;
        let sample_rows: Vec<usize> = res.sample_mask.iter().enumerate().filter(|(_, &m)| m).map(|(r, _)| r).collect();
        let n_s = res.n_rows;
        let g = res.n_classes;

        let outcome_idx = outcome_specified.unwrap_or(0);
        let mut cols_data: Vec<Vec<f64>> = Vec::new();
        match stat_eff {
            "classpr" => {
                let classes: Vec<usize> = class_filter.map(|c| vec![c]).unwrap_or_else(|| (0..g).collect());
                for c in classes {
                    cols_data.push((0..n_s).map(|i| res.prior_probs[i][c]).collect());
                }
            }
            "classposteriorpr" => {
                let classes: Vec<usize> = class_filter.map(|c| vec![c]).unwrap_or_else(|| (0..g).collect());
                for c in classes {
                    cols_data.push((0..n_s).map(|i| res.post_probs[i][c]).collect());
                }
            }
            "scores" => {
                for j in 0..res.b.len() {
                    cols_data.push((0..n_s).map(|i| res.obs_scores[i][j]).collect());
                }
            }
            "mu" => {
                if marginal || pmarginal {
                    let probs = if pmarginal { &res.post_probs } else { &res.prior_probs };
                    let mut acc = vec![0.0; n_s];
                    for (c, comp) in res.components.iter().enumerate().take(g) {
                        if comp.kind.is_pointmass() {
                            let v = match comp.kind {
                                FmmComponentKind::Pointmass { value } => value as f64,
                                _ => 0.0,
                            };
                            for (i, a) in acc.iter_mut().enumerate().take(n_s) {
                                *a += probs[i][c] * v;
                            }
                        } else {
                            let mus = predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).1;
                            for (i, a) in acc.iter_mut().enumerate().take(n_s) {
                                *a += probs[i][c] * mus[i];
                            }
                        }
                    }
                    cols_data.push(acc);
                } else {
                    let classes: Vec<usize> = class_filter
                        .map(|c| vec![c])
                        .unwrap_or_else(|| (0..g).filter(|&c| !res.components[c].kind.is_pointmass()).collect());
                    for c in classes {
                        cols_data.push(predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).1);
                    }
                }
            }
            "eta" => {
                let classes: Vec<usize> = class_filter
                    .map(|c| vec![c])
                    .unwrap_or_else(|| (0..g).filter(|&c| !res.components[c].kind.is_pointmass()).collect());
                for c in classes {
                    cols_data.push(predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).0);
                }
            }
            "density" => {
                if marginal {
                    let mut acc = vec![0.0; n_s];
                    for c in 0..g {
                        let ds = predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).2;
                        for i in 0..n_s {
                            acc[i] += res.prior_probs[i][c] * ds[i];
                        }
                    }
                    cols_data.push(acc);
                } else {
                    let classes: Vec<usize> = class_filter.map(|c| vec![c]).unwrap_or_else(|| (0..g).collect());
                    for c in classes {
                        cols_data.push(predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).2);
                    }
                }
            }
            "distribution" => {
                let classes: Vec<usize> = class_filter.map(|c| vec![c]).unwrap_or_else(|| (0..g).collect());
                for c in classes {
                    let comp = &res.components[c];
                    let etas = predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).0;
                    let aux: Vec<f64> = res.param_map.comp_aux_idx[c].iter().map(|&j| res.b[j]).collect();
                    let mut v = vec![0.0; n_s];
                    for i in 0..n_s {
                        v[i] = component_cdf_obs(comp, i, &[etas[i]], &aux, outcome_specified)?;
                    }
                    cols_data.push(v);
                }
            }
            "survival" => {
                let classes: Vec<usize> = class_filter
                    .map(|c| vec![c])
                    .unwrap_or_else(|| (0..g).filter(|&c| matches!(res.components[c].kind, FmmComponentKind::Streg { .. })).collect());
                for c in classes {
                    let comp = &res.components[c];
                    let etas = predict_component_vectors(&res, &res.u_hat, c, None, None, nooffset, outcome_idx).0;
                    let aux: Vec<f64> = res.param_map.comp_aux_idx[c].iter().map(|&j| res.b[j]).collect();
                    let mut v = vec![0.0; n_s];
                    for i in 0..n_s {
                        v[i] = component_survival_obs(comp, i, &[etas[i]], &aux)?;
                    }
                    cols_data.push(v);
                }
            }
            _ => unreachable!(),
        }

        // Resolve output variable names (stub* vs explicit list)
        let out_names: Vec<String> = if var_specs.len() == 1 && var_specs[0].ends_with('*') {
            let stub = var_specs[0].trim_end_matches('*');
            (1..=cols_data.len()).map(|i| format!("{stub}{i}")).collect()
        } else {
            var_specs.to_vec()
        };
        if out_names.len() != cols_data.len() {
            return Err(rc_err(
                102,
                format!("predict expected {} variable(s), got {}", cols_data.len(), out_names.len()),
            ));
        }

        let ds = self.dataset.as_mut().unwrap();
        for (nm, vals) in out_names.into_iter().zip(cols_data) {
            let mut cells = vec![Cell::Missing; n_total];
            for (i, &r) in sample_rows.iter().enumerate() {
                if qual_mask[r] && vals[i].is_finite() {
                    cells[r] = Cell::Number(vals[i]);
                }
            }
            if ds.variable_index(&nm).is_some() {
                return Err(rc_err(110, format!("variable {nm} already defined")));
            }
            ds.add_variable(nm, vtype, cells)?;
        }
        Ok(())
    }

    // ========================================================================
    // margins after fmm
    // ========================================================================

    pub(super) fn exec_fmm_margins(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_fmm
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let (main_part, opts_str) = split_comma(rest);
        let (marginlist_raw, qualifiers) = split_qualifiers(main_part)?;
        let mut pred_stat = "mu".to_string();
        let mut pred_class: Option<usize> = None;
        let mut pred_outcome_idx = 0usize;
        let mut dydx_raw_vars: Vec<String> = Vec::new();
        let mut at_groups: Vec<Vec<(String, Vec<f64>)>> = Vec::new();
        let mut nooffset = false;
        let mut nose = false;
        let mut post = false;
        let mut level = self.level;

        for tok in split_option_tokens(opts_str) {
            let low = tok.to_ascii_lowercase();
            if low == "nose" {
                nose = true;
            } else if low == "post" {
                post = true;
            } else if low == "nooffset" || low == "nooff" {
                nooffset = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["level"]) {
                let lv = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
                if !(lv > 0.0 && lv < 100.0) {
                    return Err(rc_err(198, format!("level({inner}) out of range")));
                }
                level = lv;
            } else if let Some(inner) = parse_paren_option(&tok, &["dydx"]) {
                let toks = split_names(inner.trim());
                if toks.is_empty() {
                    return Err(rc_err(198, "dydx() requires a variable list"));
                }
                dydx_raw_vars.extend(toks);
            } else if let Some(inner) = parse_paren_option(&tok, &["at"]) {
                let bindings = parse_margins_at_spec(&inner)?;
                at_groups.push(bindings);
            } else if let Some(inner) = parse_paren_option(&tok, &["predict", "pr"]) {
                let (st_part, p_opts) = if let Some((a, b)) = inner.split_once(' ') {
                    (a.trim(), b.trim())
                } else {
                    (inner.trim(), "")
                };
                let st_low = st_part.to_ascii_lowercase();
                if matches!(
                    st_low.as_str(),
                    "density" | "dens" | "den" | "distribution" | "dist" | "survival" | "surv" | "classposteriorpr" | "classposterior" | "scores" | "score"
                ) {
                    return Err(rc_err(198, format!("statistic {st_part} not allowed with margins")));
                }
                if !matches!(st_low.as_str(), "mu" | "eta" | "classpr") {
                    return Err(rc_err(198, format!("statistic {st_part} not allowed with margins")));
                }
                pred_stat = st_low;
                for popt in split_option_tokens(p_opts) {
                    if let Some(ci_s) = parse_paren_option(&popt, &["class", "cl"]) {
                        let ci = ci_s
                            .trim()
                            .split('.')
                            .next()
                            .unwrap_or("")
                            .parse::<usize>()
                            .map_err(|_| rc_err(198, format!("invalid class({ci_s})")))?;
                        if ci == 0 || ci > res.n_classes {
                            return Err(rc_err(198, format!("class {ci} out of range 1..{}", res.n_classes)));
                        }
                        pred_class = Some(ci - 1);
                    } else if let Some(oi_s) = parse_paren_option(&popt, &["outcome", "out"]) {
                        let parts: Vec<&str> = oi_s.split_whitespace().collect();
                        if parts.len() >= 2 {
                            if let Ok(v) = parts[1].parse::<f64>() {
                                if let Some(lvls) = res.components.iter().find_map(|c| c.kind.outcome_levels()) {
                                    pred_outcome_idx = lvls.iter().position(|&l| (l - v).abs() < 1e-12).unwrap_or(0);
                                }
                            }
                        }
                    } else {
                        return Err(rc_err(198, format!("option {popt} not allowed in margins predict()")));
                    }
                }
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in margins after fmm")));
            }
        }

        let sample_rows: Vec<usize> = res
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(r, &m)| m.then_some(r))
            .collect();
        let n_s = res.n_rows;
        let ds_ref = self
            .dataset
            .as_ref()
            .filter(|ds| ds.row_count() == res.sample_mask.len());
        let has_qual = qualifiers.condition.is_some() || qualifiers.in_range.is_some();
        let in_sub: Vec<bool> = if has_qual {
            let ds = ds_ref.ok_or_else(|| rc_err(2000, "no data in memory"))?;
            let qmask = self.selected_mask(ds, &qualifiers)?;
            sample_rows.iter().map(|&r| qmask[r]).collect()
        } else {
            vec![true; n_s]
        };
        let wsum_sel: f64 = res
            .weights
            .iter()
            .zip(&in_sub)
            .filter(|(_, &sel)| sel)
            .map(|(w, _)| *w)
            .sum();
        if wsum_sel <= 0.0 {
            return Err(rc_err(2000, "no observations"));
        }
        let n_eff_sel: f64 = if res.weight_kind.as_deref() == Some("fweight") {
            wsum_sel
        } else {
            in_sub.iter().filter(|&&sel| sel).count() as f64
        };

        // Guard DesignTerm column indices against .ster reloads or shifted dataset columns
        let ds_terms_ok = ds_ref.is_some_and(|ds| {
            !res.dataset_col_names.is_empty()
                && ds.variables.len() >= res.dataset_col_names.len()
                && res
                    .dataset_col_names
                    .iter()
                    .enumerate()
                    .all(|(i, nm)| ds.variables[i].name.eq_ignore_ascii_case(nm))
        });

        // Parse left-hand-side factor marginlist (e.g. `margins sex` or `margins i.sex`)
        type MarginBind = (String, Option<usize>, f64);
        let marginlist_toks = split_names(&marginlist_raw);
        let mut margin_grid: Vec<(String, Vec<MarginBind>)> = vec![(String::new(), Vec::new())];
        if !marginlist_toks.is_empty() {
            let ds = ds_ref.ok_or_else(|| rc_err(2000, "no data in memory"))?;
            for tok in &marginlist_toks {
                if tok.contains('#')
                    || tok.starts_with("c.")
                    || tok.starts_with("C.")
                {
                    return Err(rc_err(
                        198,
                        format!("margins after fmm: unsupported marginlist term '{tok}'"),
                    ));
                }
                let vn = tok
                    .strip_prefix("i.")
                    .or_else(|| tok.strip_prefix("I."))
                    .unwrap_or(tok);
                let col = ds.column_index(vn)?;
                let mut lvls: Vec<f64> = sample_rows
                    .iter()
                    .zip(&in_sub)
                    .filter(|(_, &sel)| sel)
                    .filter_map(|(&r, _)| ds.rows[r][col].as_number())
                    .collect();
                lvls.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                if lvls.is_empty() {
                    return Err(rc_err(2000, "no observations"));
                }
                let mut next = Vec::with_capacity(margin_grid.len() * lvls.len());
                for (lbl, binds) in &margin_grid {
                    for &lv in &lvls {
                        let part = format!("{}.{vn}", fmt_num_compact(lv));
                        let new_lbl = if lbl.is_empty() {
                            part
                        } else {
                            format!("{lbl}#{part}")
                        };
                        let mut nb = binds.clone();
                        nb.push((vn.to_string(), Some(col), lv));
                        next.push((new_lbl, nb));
                    }
                }
                margin_grid = next;
            }
        }

        // Expand repeatable multi-binding at() specifications
        let mut at_grid: Vec<(String, Vec<MarginBind>)> = Vec::new();
        for grp in &at_groups {
            let mut prod: Vec<(String, Vec<MarginBind>)> = vec![(String::new(), Vec::new())];
            for (vn, vals) in grp {
                let col = ds_ref.and_then(|ds| ds.variable_index(vn));
                let mut next = Vec::with_capacity(prod.len() * vals.len());
                for (lbl, binds) in &prod {
                    for &v in vals {
                        let part = format!("{vn}={}", fmt_num_compact(v));
                        let new_lbl = if lbl.is_empty() {
                            part
                        } else {
                            format!("{lbl} {part}")
                        };
                        let mut nb = binds.clone();
                        nb.push((vn.clone(), col, v));
                        next.push((new_lbl, nb));
                    }
                }
                prod = next;
            }
            at_grid.extend(prod);
        }
        if at_grid.is_empty() {
            at_grid.push((String::new(), Vec::new()));
        }

        // Collect all base variable names appearing in the fitted model (for dydx validation / `*`)
        let mut model_vars: Vec<String> = Vec::new();
        let mut push_name_bases = |names: &[String]| {
            for nm in names {
                if nm.eq_ignore_ascii_case("_cons") {
                    continue;
                }
                for part in nm.split('#') {
                    let pt = part.trim();
                    let base = pt.rsplit_once('.').map(|(_, r)| r).unwrap_or(pt);
                    if !base.is_empty()
                        && !base.eq_ignore_ascii_case("_cons")
                        && !model_vars.iter().any(|x| x.eq_ignore_ascii_case(base))
                    {
                        model_vars.push(base.to_string());
                    }
                }
            }
        };
        push_name_bases(&res.lcprob_names);
        for comp in &res.components {
            push_name_bases(&comp.x_names);
            if let Some(ref cn) = comp.lcprob_names {
                push_name_bases(cn);
            }
            if let FmmComponentKind::Ivregress { ref z_names, .. } = comp.kind {
                push_name_bases(z_names);
            }
        }

        struct DydxTarget {
            name: String,
            col: Option<usize>,
            is_factor: bool,
            factor_levels: (f64, f64),
        }
        let mut dydx_targets: Vec<Option<DydxTarget>> = Vec::new();
        if dydx_raw_vars.is_empty() {
            dydx_targets.push(None);
        } else {
            let mut expanded_dydx = Vec::new();
            for tok in &dydx_raw_vars {
                if tok == "*" {
                    for mv in &model_vars {
                        if !expanded_dydx.iter().any(|x: &String| x.eq_ignore_ascii_case(mv)) {
                            expanded_dydx.push(mv.clone());
                        }
                    }
                } else {
                    let clean = tok
                        .strip_prefix("i.")
                        .or_else(|| tok.strip_prefix("I."))
                        .or_else(|| tok.strip_prefix("c."))
                        .or_else(|| tok.strip_prefix("C."))
                        .unwrap_or(tok)
                        .to_string();
                    if !expanded_dydx.iter().any(|x: &String| x.eq_ignore_ascii_case(&clean)) {
                        expanded_dydx.push(clean);
                    }
                }
            }
            for dv in expanded_dydx {
                let dcol = ds_ref.and_then(|ds| ds.variable_index(&dv));
                let in_names = model_vars.iter().any(|mv| mv.eq_ignore_ascii_case(&dv));
                let mut has_cont = false;
                let mut has_ind = false;
                let mut ind_lvls = Vec::new();
                if ds_terms_ok {
                    if let Some(dc) = dcol {
                        let mut scan = |terms: &[DesignTerm]| {
                            for t in terms {
                                scan_term_var_roles(t, dc, &mut has_cont, &mut has_ind, &mut ind_lvls);
                            }
                        };
                        scan(&res.lcprob_terms);
                        for comp in &res.components {
                            scan(&comp.x_terms);
                            if let Some(ref lt) = comp.lcprob_terms {
                                scan(lt);
                            }
                            if let FmmComponentKind::Ivregress { ref z_terms, .. } = comp.kind {
                                scan(z_terms);
                            }
                        }
                    }
                }
                if !in_names && !has_cont && !has_ind {
                    return Err(rc_err(111, format!("variable {dv} not found")));
                }
                let mut is_factor = has_ind && !has_cont;
                if !ds_terms_ok && !is_factor {
                    // Infer factor role from `<lvl>.<dv>` naming when DesignTerms are skipped
                    let matches_factor = |names: &[String]| -> bool {
                        names.iter().any(|nm| {
                            nm.split('#').any(|pt| {
                                pt.rsplit_once('.').is_some_and(|(pfx, base)| {
                                    base.eq_ignore_ascii_case(&dv)
                                        && !pfx.eq_ignore_ascii_case("c")
                                        && !pfx.is_empty()
                                })
                            })
                        })
                    };
                    let mut saw_fac = matches_factor(&res.lcprob_names);
                    for comp in &res.components {
                        saw_fac |= matches_factor(&comp.x_names);
                        if let Some(ref cn) = comp.lcprob_names {
                            saw_fac |= matches_factor(cn);
                        }
                        if let FmmComponentKind::Ivregress { ref z_names, .. } = comp.kind {
                            saw_fac |= matches_factor(z_names);
                        }
                    }
                    let saw_cont = model_vars.iter().any(|mv| mv.eq_ignore_ascii_case(&dv))
                        && res.components.iter().any(|comp| {
                            comp.x_names.iter().any(|nm| nm.eq_ignore_ascii_case(&dv))
                        });
                    if saw_fac && !saw_cont {
                        is_factor = true;
                    }
                }
                let mut factor_levels = (0.0, 1.0);
                if is_factor {
                    if let (Some(dc), Some(ds)) = (dcol, ds_ref) {
                        let mut uvals: Vec<f64> = sample_rows
                            .iter()
                            .filter_map(|&r| ds.rows[r][dc].as_number())
                            .collect();
                        uvals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        uvals.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                        if uvals.len() >= 2 {
                            factor_levels = (uvals[0], uvals[1]);
                        }
                    } else if ind_lvls.len() >= 2 {
                        ind_lvls.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        ind_lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                        if ind_lvls.len() >= 2 {
                            factor_levels = (ind_lvls[0], ind_lvls[1]);
                        }
                    }
                }
                dydx_targets.push(Some(DydxTarget {
                    name: dv,
                    col: dcol,
                    is_factor,
                    factor_levels,
                }));
            }
        }

        // Exact-name (and factor `<lvl>.<var>`) fallback when DesignTerms are skipped or missing
        let make_name_override =
            |mat: &[Vec<f64>], names: &[String], fixed: &[MarginBind], dv_mode: Option<(&str, f64, bool)>| -> Option<Vec<Vec<f64>>> {
                if fixed.is_empty() && dv_mode.is_none() {
                    return None;
                }
                let mut m2 = mat.to_vec();
                let apply_named = |m_ref: &mut [Vec<f64>], nm_target: &str, val: f64, is_abs: bool| {
                    for (j, nm) in names.iter().enumerate() {
                        if nm.eq_ignore_ascii_case(nm_target) {
                            for row in m_ref.iter_mut() {
                                if is_abs {
                                    row[j] = val;
                                } else {
                                    row[j] += val;
                                }
                            }
                        } else if is_abs {
                            if let Some((lvl_s, base)) = nm.split_once('.') {
                                if base.eq_ignore_ascii_case(nm_target) {
                                    let clean_lvl = lvl_s
                                        .trim_end_matches("bn")
                                        .trim_end_matches('b');
                                    if let Ok(lvl) = clean_lvl.parse::<f64>() {
                                        let ind = if (val - lvl).abs() < 1e-12 { 1.0 } else { 0.0 };
                                        for row in m_ref.iter_mut() {
                                            row[j] = ind;
                                        }
                                    }
                                }
                            }
                        }
                    }
                };
                for (an, _, av) in fixed {
                    apply_named(&mut m2, an, *av, true);
                }
                if let Some((bn, delta, is_abs)) = dv_mode {
                    apply_named(&mut m2, bn, delta, is_abs);
                }
                Some(m2)
            };

        let eval_term_matrix =
            |terms: &[DesignTerm], has_cons: bool, fixed: &[MarginBind], dv_ov: Option<(usize, (f64, bool))>| -> Option<Vec<Vec<f64>>> {
                if !ds_terms_ok {
                    return None;
                }
                let ds = ds_ref?;
                if terms.is_empty() && has_cons {
                    return None;
                }
                let fixed_cols: Vec<(usize, f64)> = fixed
                    .iter()
                    .filter_map(|(_, co, v)| co.map(|c| (c, *v)))
                    .collect();
                let k = terms.len() + if has_cons { 1 } else { 0 };
                let mut out = Vec::with_capacity(sample_rows.len());
                for &r in &sample_rows {
                    let row = &ds.rows[r];
                    let mut vals = Vec::with_capacity(k);
                    for t in terms {
                        let v = eval_term_override(t, row, &fixed_cols, dv_ov).unwrap_or(0.0);
                        vals.push(v);
                    }
                    if has_cons {
                        vals.push(1.0);
                    }
                    out.push(vals);
                }
                Some(out)
            };

        let eval_at = |v_free: &[f64], fixed: &[MarginBind], dv_target: Option<&DydxTarget>, dv_val: Option<(f64, bool)>| -> f64 {
            let mut sum = 0.0;
            let has_mod = !fixed.is_empty() || dv_val.is_some();
            let dv_named = dv_target
                .zip(dv_val)
                .map(|(dt, (val, is_abs))| (dt.name.as_str(), val, is_abs));
            let dv_col_ov = dv_target.and_then(|dt| dt.col).zip(dv_val);

            let lc_z_ov: Option<Vec<Vec<Vec<f64>>>> = if has_mod {
                let global_ov = if ds_terms_ok && !res.lcprob_terms.is_empty() {
                    eval_term_matrix(&res.lcprob_terms, res.lcprob_has_cons, fixed, dv_col_ov)
                } else {
                    make_name_override(&res.lcprob_z, &res.lcprob_names, fixed, dv_named)
                };
                Some(
                    (0..res.n_classes)
                        .map(|c| {
                            let comp = &res.components[c];
                            if ds_terms_ok {
                                if let Some(ref lt) = comp.lcprob_terms {
                                    if !lt.is_empty() {
                                        if let Some(m) = eval_term_matrix(lt, comp.lcprob_has_cons, fixed, dv_col_ov) {
                                            return m;
                                        }
                                    }
                                }
                            }
                            if let (Some(ref cz), Some(ref cn)) = (&comp.lcprob_z, &comp.lcprob_names) {
                                if let Some(m) = make_name_override(cz, cn, fixed, dv_named) {
                                    return m;
                                }
                            }
                            global_ov.clone().unwrap_or_else(|| res.lcprob_z.clone())
                        })
                        .collect(),
                )
            } else {
                None
            };

            let probs = predict_prior_probs(&res, v_free, lc_z_ov.as_deref());

            if pred_stat == "classpr" {
                let target_c = pred_class.unwrap_or(0).min(res.n_classes - 1);
                for (i, pr) in probs.iter().enumerate().take(n_s) {
                    if in_sub[i] {
                        sum += res.weights[i] * pr[target_c];
                    }
                }
                return sum / wsum_sel;
            }

            let is_marg = pred_class.is_none() && res.n_classes > 1;
            let target_classes: Vec<usize> = match pred_class {
                Some(c) => vec![c.min(res.n_classes - 1)],
                None => (0..res.n_classes).collect(),
            };

            for &c in &target_classes {
                let comp = &res.components[c];
                if comp.kind.is_pointmass() {
                    if pred_stat == "eta" {
                        continue;
                    }
                    let pm_val = match comp.kind {
                        FmmComponentKind::Pointmass { value } => value as f64,
                        _ => 0.0,
                    };
                    for i in 0..n_s {
                        if in_sub[i] {
                            let wt = if is_marg { res.weights[i] * probs[i][c] } else { res.weights[i] };
                            sum += wt * pm_val;
                        }
                    }
                    continue;
                }
                let xo = if has_mod {
                    if ds_terms_ok && !comp.x_terms.is_empty() {
                        eval_term_matrix(&comp.x_terms, comp.has_cons, fixed, dv_col_ov)
                    } else {
                        make_name_override(&comp.x, &comp.x_names, fixed, dv_named)
                    }
                } else {
                    None
                };
                let zo = if has_mod {
                    if let FmmComponentKind::Ivregress { ref z_mat, ref z_names, z_has_cons, ref z_terms, .. } = comp.kind {
                        if ds_terms_ok && !z_terms.is_empty() {
                            eval_term_matrix(z_terms, z_has_cons, fixed, dv_col_ov)
                        } else {
                            make_name_override(z_mat, z_names, fixed, dv_named)
                        }
                    } else {
                        None
                    }
                } else {
                    None
                };
                let (etas, mus, _) = predict_component_vectors(
                    &res,
                    v_free,
                    c,
                    xo.as_deref(),
                    zo.as_deref(),
                    nooffset,
                    pred_outcome_idx,
                );
                let src = if pred_stat == "eta" { &etas } else { &mus };
                for i in 0..n_s {
                    if in_sub[i] {
                        let wt = if is_marg { res.weights[i] * probs[i][c] } else { res.weights[i] };
                        sum += wt * src[i];
                    }
                }
            }
            sum / wsum_sel
        };

        // Build task list: margin_grid x at_grid x dydx_targets
        struct MarginTask {
            fixed: Vec<MarginBind>,
            dydx_idx: Option<usize>,
            disp_label: String,
            col_name: String,
        }
        let has_marginlist = !marginlist_toks.is_empty();
        let multi_at = at_grid.len() > 1;
        let multi_dydx = dydx_targets.len() > 1;
        let mut tasks: Vec<MarginTask> = Vec::new();
        for (di, dt_opt) in dydx_targets.iter().enumerate() {
            for (ai, (at_lbl, at_binds)) in at_grid.iter().enumerate() {
                for (mg_lbl, mg_binds) in &margin_grid {
                    let mut fixed = mg_binds.clone();
                    fixed.extend(at_binds.iter().cloned());
                    let col_name = if has_marginlist {
                        if let Some(ref dt) = dt_opt {
                            if multi_dydx {
                                if multi_at {
                                    format!("{}#{}._at#{mg_lbl}", dt.name, ai + 1)
                                } else {
                                    format!("{}#{mg_lbl}", dt.name)
                                }
                            } else if multi_at {
                                format!("{}._at#{mg_lbl}", ai + 1)
                            } else {
                                mg_lbl.clone()
                            }
                        } else if multi_at {
                            format!("{}._at#{mg_lbl}", ai + 1)
                        } else {
                            mg_lbl.clone()
                        }
                    } else if let Some(ref dt) = dt_opt {
                        if multi_at {
                            if multi_dydx {
                                format!("{}._at#{}", ai + 1, dt.name)
                            } else {
                                format!("{}._at", ai + 1)
                            }
                        } else {
                            dt.name.clone()
                        }
                    } else if multi_at {
                        format!("{}._at", ai + 1)
                    } else {
                        "_cons".to_string()
                    };
                    let disp_label = if has_marginlist {
                        if let Some(ref dt) = dt_opt {
                            if multi_dydx {
                                if multi_at {
                                    format!("{} {}._at {mg_lbl}", dt.name, ai + 1)
                                } else {
                                    format!("{} {mg_lbl}", dt.name)
                                }
                            } else if multi_at {
                                format!("{}._at {mg_lbl}", ai + 1)
                            } else {
                                mg_lbl.clone()
                            }
                        } else if multi_at {
                            format!("{}._at {mg_lbl}", ai + 1)
                        } else {
                            mg_lbl.clone()
                        }
                    } else if multi_at && !at_lbl.is_empty() {
                        if let Some(ref dt) = dt_opt {
                            if multi_dydx {
                                format!("{} {}._at ({at_lbl})", dt.name, ai + 1)
                            } else {
                                format!("{}._at ({at_lbl})", ai + 1)
                            }
                        } else {
                            format!("{}._at ({at_lbl})", ai + 1)
                        }
                    } else if let Some(ref dt) = dt_opt {
                        dt.name.clone()
                    } else {
                        "_cons".to_string()
                    };
                    tasks.push(MarginTask {
                        fixed,
                        dydx_idx: dt_opt.as_ref().map(|_| di),
                        disp_label,
                        col_name,
                    });
                }
            }
        }

        let eval_vec = |v_free: &[f64]| -> Vec<f64> {
            tasks
                .iter()
                .map(|task| {
                    if let Some(di) = task.dydx_idx {
                        let dt = dydx_targets[di].as_ref().unwrap();
                        if dt.is_factor {
                            eval_at(v_free, &task.fixed, Some(dt), Some((dt.factor_levels.1, true)))
                                - eval_at(v_free, &task.fixed, Some(dt), Some((dt.factor_levels.0, true)))
                        } else {
                            let eps = 1e-5;
                            (eval_at(v_free, &task.fixed, Some(dt), Some((eps, false)))
                                - eval_at(v_free, &task.fixed, Some(dt), Some((-eps, false))))
                                / (2.0 * eps)
                        }
                    } else {
                        eval_at(v_free, &task.fixed, None, None)
                    }
                })
                .collect()
        };

        let (ests, vcov) = if nose {
            (eval_vec(&res.u_hat), vec![vec![0.0; tasks.len()]; tasks.len()])
        } else {
            delta_method_vcov_free(&res, eval_vec)
        };
        let m = ests.len();
        let zcrit = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
        let has_dydx = !dydx_raw_vars.is_empty();
        let title = if has_dydx {
            "Average marginal effects"
        } else {
            "Predictive margins"
        };

        if !quiet {
            let lvl_s = fmt_level(level);
            println!("{:<56} Number of obs = {:>6}", title, fmt_comma_int(n_eff_sel.round() as i64));
            println!();
            println!("------------------------------------------------------------------------------");
            println!("{:>13} | {:>10}  {:>10} {:>7}  {:>5}     [{lvl_s}% conf. interval]", "", if has_dydx { "dy/dx" } else { "Margin" }, "std. err.", "z", "P>|z|");
            println!("--------------+---------------------------------------------------------------");
            for (i, task) in tasks.iter().enumerate() {
                let se = vcov[i][i].max(0.0).sqrt();
                let z = if se > 0.0 { ests[i] / se } else { f64::NAN };
                let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
                println!(
                    "{:>13} | {:>10}  {:>10} {:>7.2}  {:>5.3}    {:>10}  {:>10}",
                    abbrev_13(&task.disp_label),
                    fmt_coef(ests[i]),
                    fmt_coef(se),
                    z,
                    p,
                    fmt_coef(ests[i] - zcrit * se),
                    fmt_coef(ests[i] + zcrit * se)
                );
            }
            println!("------------------------------------------------------------------------------");
        }

        let col_names: Vec<String> = tasks.iter().map(|t| t.col_name.clone()).collect();
        let mut r_b = StataMatrix::new(1, m, ests.clone());
        r_b.col_names = col_names.clone();
        let v_flat: Vec<f64> = vcov.iter().flat_map(|r| r.iter().copied()).collect();
        let mut r_v = StataMatrix::new(m, m, v_flat);
        r_v.row_names = col_names.clone();
        r_v.col_names = col_names.clone();
        let mut rt_data = vec![f64::NAN; 9 * m];
        for i in 0..m {
            let se = vcov[i][i].max(0.0).sqrt();
            let z = if se > 0.0 { ests[i] / se } else { f64::NAN };
            let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            rt_data[i] = ests[i];
            rt_data[m + i] = se;
            rt_data[2 * m + i] = z;
            rt_data[3 * m + i] = p;
            rt_data[4 * m + i] = ests[i] - zcrit * se;
            rt_data[5 * m + i] = ests[i] + zcrit * se;
            rt_data[7 * m + i] = zcrit;
            rt_data[8 * m + i] = 0.0;
        }
        let mut r_table = StataMatrix::new(9, m, rt_data);
        r_table.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect();
        r_table.col_names = col_names;

        self.r_results.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("N".to_string(), Cell::Number(n_eff_sel));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("k_at".to_string(), Cell::Number(at_grid.len() as f64));
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);

        if post {
            let col_eqs = vec![String::new(); r_b.col_names.len()];
            self.post_fmm_derived_estimates(
                "margins",
                title,
                &[],
                &ests,
                &vcov,
                &r_b.col_names,
                &col_eqs,
                &res,
            );
        }
        Ok(())
    }

    // ========================================================================
    // contrast var#op.Class, equation(eq) after fmm
    // ========================================================================

    pub(super) fn exec_fmm_contrast(
        &mut self,
        main: &str,
        eq_opt: Option<&str>,
        quiet: bool,
    ) -> Result<bool, String> {
        let Some(res) = self.last_fmm.clone() else {
            return Ok(false);
        };
        let lcl_low = res.lclabel.to_ascii_lowercase();
        let trimmed = main.trim();
        if !trimmed.to_ascii_lowercase().contains(&lcl_low) {
            return Ok(false);
        }
        let eq = eq_opt.unwrap_or(&res.depvar_summary);
        // Parse e.g. `sex#a.Class` or `a.Class`
        let parts: Vec<&str> = trimmed.split('#').map(str::trim).collect();
        let (var_part, class_op) = if parts.len() == 2 {
            let (op, _) = parts[1].split_once('.').unwrap_or(("a", parts[1]));
            (Some(parts[0]), op.to_ascii_lowercase())
        } else {
            let (op, _) = parts[0].split_once('.').unwrap_or(("a", parts[0]));
            (None, op.to_ascii_lowercase())
        };

        // Find parameter indices for each class matching var_part (or _cons if None)
        let mut class_param_idx: Vec<Option<usize>> = vec![None; res.n_classes];
        for (j, pm) in res.params.iter().enumerate() {
            if pm.is_lcprob || pm.is_aux || !pm.eq.eq_ignore_ascii_case(eq) {
                continue;
            }
            let Some(c) = pm.class_idx else { continue };
            if let Some(vp) = var_part {
                let dlow = pm.display_name.to_ascii_lowercase();
                let base_var = dlow.split_once('.').map(|(_, v)| v).unwrap_or(&dlow);
                if base_var == vp.to_ascii_lowercase() && !dlow.starts_with("0.") && !dlow.starts_with("0b.") {
                    class_param_idx[c] = Some(j);
                }
            } else if pm.is_intercept {
                class_param_idx[c] = Some(j);
            }
        }
        let present: Vec<(usize, usize)> = class_param_idx
            .iter()
            .enumerate()
            .filter_map(|(c, opt)| opt.map(|j| (c, j)))
            .collect();
        if present.len() < 2 {
            return Err(rc_err(198, format!("contrast: insufficient classes matching '{trimmed}' in equation '{eq}'")));
        }

        // Build pairwise contrast rows based on operator (`a.` = adjacent, `r.` = reference)
        let mut rows: Vec<(String, Vec<f64>)> = Vec::new();
        let k = res.b.len();
        if class_op == "a" || class_op == "ar" {
            for w in present.windows(2) {
                let mut r = vec![0.0; k];
                r[w[0].1] = 1.0;
                r[w[1].1] = -1.0;
                rows.push((format!("({} vs {})", w[0].0 + 1, w[1].0 + 1), r));
            }
        } else {
            let base = present[0];
            for &other in &present[1..] {
                let mut r = vec![0.0; k];
                r[other.1] = 1.0;
                r[base.1] = -1.0;
                rows.push((format!("({} vs {})", other.0 + 1, base.0 + 1), r));
            }
        }

        let wald_subset = |c_rows: &[&Vec<f64>]| -> (f64, f64, f64) {
            let q = c_rows.len();
            let mut d = vec![0.0; q];
            let mut cv = vec![vec![0.0; q]; q];
            for (i, ri) in c_rows.iter().enumerate() {
                d[i] = ri.iter().zip(&res.b).map(|(a, b)| a * b).sum();
                for (j, rj) in c_rows.iter().enumerate() {
                    let mut s = 0.0;
                    for a in 0..k {
                        if ri[a] == 0.0 { continue; }
                        for b in 0..k {
                            if rj[b] == 0.0 { continue; }
                            s += ri[a] * res.vcov[a][b] * rj[b];
                        }
                    }
                    cv[i][j] = s;
                }
            }
            let Ok(cv_inv) = crate::regression::invert_matrix(&cv) else {
                return (f64::NAN, q as f64, f64::NAN);
            };
            let mut chi2 = 0.0;
            for i in 0..q {
                for j in 0..q {
                    chi2 += d[i] * cv_inv[i][j] * d[j];
                }
            }
            let p = chi2_sf(chi2, q as f64);
            (chi2, q as f64, p)
        };

        let all_refs: Vec<&Vec<f64>> = rows.iter().map(|(_, r)| r).collect();
        let (j_chi2, j_df, j_p) = wald_subset(&all_refs);

        if !quiet {
            println!("Contrasts of marginal linear predictions");
            println!("Margins: asbalanced");
            println!();
            println!("------------------------------------------------------------");
            println!("{:>24} | {:>6}   {:>10}   {:>10}", "", "df", "chi2", "P>chi2");
            println!("-------------------------+----------------------------------");
            println!("{:>24} |", eq);
            let label = match var_part {
                Some(vp) => format!("{vp}#{}", res.lclabel),
                None => res.lclabel.clone(),
            };
            println!("{:>24} |", label);
            for (rlbl, rvec) in &rows {
                let (c2, df, p) = wald_subset(&[rvec]);
                let tag = format!("(joint) {rlbl}");
                println!("{:>24} | {:>6.0}   {:>10.2}   {:>10.4}", tag, df, c2, p);
            }
            println!("{:>24} | {:>6.0}   {:>10.2}   {:>10.4}", "Joint", j_df, j_chi2, j_p);
            println!("------------------------------------------------------------");
        }

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(j_chi2));
        self.r_results.insert("df".to_string(), Cell::Number(j_df));
        self.r_results.insert("p".to_string(), Cell::Number(j_p));
        Ok(true)
    }

    // ========================================================================
    // lcstats
    // ========================================================================

    pub(super) fn exec_lcstats(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let raw_names: Vec<String> = if main.trim().is_empty() {
            vec![".".to_string()]
        } else {
            let toks = split_names(main.trim());
            if toks.len() == 1 && (toks[0].eq_ignore_ascii_case("all") || toks[0] == "*") {
                let mut keys: Vec<String> = self
                    .stored_eclass_order
                    .iter()
                    .filter(|k| {
                        self.stored_eclass
                            .get(*k)
                            .is_some_and(|snap| snap.fmm.is_some())
                    })
                    .cloned()
                    .collect();
                let mut extras: Vec<String> = self
                    .stored_eclass
                    .iter()
                    .filter(|(k, snap)| snap.fmm.is_some() && !keys.contains(*k))
                    .map(|(k, _)| k.clone())
                    .collect();
                extras.sort();
                keys.extend(extras);
                keys
            } else {
                toks
            }
        };
        if raw_names.is_empty() {
            return Err(rc_err(301, "last estimates not found"));
        }

        // Parse options
        let mut show_all = false;
        let mut show_entropy = true;
        let mut show_aic = false;
        let mut show_bic = false;
        let mut show_aicc = false;
        let mut show_caic = false;
        let mut show_icnotes = true;
        let mut show_lrtests = true;
        let mut show_lmr = false;
        let mut show_vlmr = false;
        let mut show_lrnotes = true;
        let mut split_tbl = false;
        let mut shownames = true;
        let mut extraspace: usize = 1;
        let mut _wrapnotes = true;
        let mut cname = "LCStats".to_string();
        let mut replace = false;
        let mut pfmt = "%6.3f".to_string();
        let mut pmin: Option<f64> = Some(0.001);
        let mut pmin_label: Option<String> = None;
        let mut custom_results: Vec<Vec<String>> = Vec::new();
        let mut nformats: HashMap<String, String> = HashMap::new();

        for tok in split_option_tokens(opts_str) {
            let low = tok.to_ascii_lowercase();
            if low == "all" {
                show_all = true;
                show_aic = true;
                show_bic = true;
                show_aicc = true;
                show_caic = true;
                show_entropy = true;
                show_lmr = true;
                show_vlmr = true;
            } else if low == "noentropy" {
                show_entropy = false;
            } else if low == "allic" {
                show_aic = true;
                show_bic = true;
                show_aicc = true;
                show_caic = true;
            } else if low == "aic" {
                show_aic = true;
            } else if low == "bic" {
                show_bic = true;
            } else if low == "aicc" {
                show_aicc = true;
            } else if low == "caic" {
                show_caic = true;
            } else if low == "noicnotes" {
                show_icnotes = false;
            } else if low == "nolrtests" {
                show_lrtests = false;
            } else if low == "lmr" {
                show_lmr = true;
            } else if low == "vlmr" {
                show_vlmr = true;
            } else if low == "nolrnotes" {
                show_lrnotes = false;
            } else if low == "split" {
                split_tbl = true;
            } else if low == "shownames" {
                shownames = true;
            } else if low == "noshownames" {
                shownames = false;
            } else if low == "wrapnotes" {
                _wrapnotes = true;
            } else if low == "nowrapnotes" {
                _wrapnotes = false;
            } else if low == "replace" {
                replace = true;
            } else if let Some(inner) = parse_paren_option(&tok, &["extraspace"]) {
                extraspace = inner.trim().parse::<usize>().unwrap_or(1);
            } else if let Some(inner) = parse_paren_option(&tok, &["name"]) {
                cname = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&tok, &["label", "style"]) {
                let _ = inner;
            } else if let Some(inner) = parse_paren_option(&tok, &["results"]) {
                let items = split_names(inner.trim());
                if items.is_empty() {
                    return Err(rc_err(198, "results() cannot be empty"));
                }
                custom_results.push(items);
            } else if let Some(inner) = parse_paren_option(&tok, &["pformat"]) {
                let (pf_main, pf_opts) = split_comma(&inner);
                if !pf_main.trim().is_empty() {
                    pfmt = pf_main.trim().to_string();
                }
        let mut lbl_in_opts: Option<String> = None;
                for po in split_option_tokens(pf_opts) {
                    if let Some(min_in) = parse_paren_option(&po, &["minimum", "min"]) {
                        let (m_main, m_opts) = split_comma(&min_in);
                        if !m_main.trim().is_empty() {
                            pmin = m_main.trim().parse::<f64>().ok();
                        }
                        for mo in split_option_tokens(m_opts) {
                            if let Some(lbl_in) = parse_paren_option(&mo, &["label"]) {
                                lbl_in_opts = Some(lbl_in.trim().trim_matches('"').to_string());
                            }
                        }
                    } else if let Some(lbl_in) = parse_paren_option(&po, &["label"]) {
                        lbl_in_opts = Some(lbl_in.trim().trim_matches('"').to_string());
                    }
                }
                if lbl_in_opts.is_some() {
                    pmin_label = lbl_in_opts;
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["nformat"]) {
                let (nf_main, _) = split_comma(&inner);
                let parts = split_names(nf_main.trim());
                if let Some((fmt, keys)) = parts.split_first() {
                    if keys.is_empty() {
                        nformats.insert("*".to_string(), fmt.clone());
                    } else {
                        for k in keys {
                            nformats.insert(k.to_ascii_lowercase(), fmt.clone());
                        }
                    }
                }
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in lcstats")));
            }
        }

        if cname != "LCStats" && !replace && self.collections.collections.contains_key(&cname) {
            return Err(rc_err(110, format!("collection {cname} already exists")));
        }

        // Validate no duplicate results across repeatable results() options
        let all_valid = [
            "k_classes", "n", "ll", "rank", "aic", "bic", "aicc", "caic",
            "entropy", "df", "vlmr", "p_vlmr", "lmr", "p_lmr",
        ];
        if !custom_results.is_empty() {
            let mut seen = HashSet::new();
            for grp in &custom_results {
                for r in grp {
                    let rl = r.to_ascii_lowercase();
                    if !all_valid.contains(&rl.as_str()) {
                        return Err(rc_err(198, format!("invalid result '{r}' in results()")));
                    }
                    if !seen.insert(rl) {
                        return Err(rc_err(198, format!("duplicate result '{r}' in results()")));
                    }
                }
            }
        }

        // Default LR test display is LMR if any pair compares C vs C-1
        if show_lrtests && !show_lmr && !show_vlmr {
            show_lmr = true;
        }
        if !show_lrtests {
            show_lmr = false;
            show_vlmr = false;
        }

        // Resolve models (support both fmm and gsem latent-class models)
        struct LcEntry {
            name: String,
            n_classes: usize,
            n_obs_eff: f64,
            ll: f64,
            rank: usize,
            fmm: Option<FmmResult>,
            gsem: Option<crate::sem::GsemFitResult>,
            entropy: Option<f64>,
        }
        let mut models: Vec<LcEntry> = Vec::with_capacity(raw_names.len());
        let active_cmd = self.e_results.get("cmd").and_then(|c| {
            if let Cell::String(s) = c {
                Some(s.as_str())
            } else {
                None
            }
        });
        let active_cmd2 = self.e_results.get("cmd2").and_then(|c| {
            if let Cell::String(s) = c {
                Some(s.as_str())
            } else {
                None
            }
        });
        let active_is_gsem = active_cmd == Some("gsem") && active_cmd2.is_none();
        let active_is_fmm = active_cmd2 == Some("fmm") || active_cmd == Some("fmm");
        for nm in &raw_names {
            if nm == "." {
                if active_is_fmm {
                    if let Some(fmm_res) = self.last_fmm.clone() {
                        let ent = compute_entropy(&fmm_res);
                        models.push(LcEntry {
                            name: nm.clone(),
                            n_classes: fmm_res.n_classes,
                            n_obs_eff: fmm_res.n_obs_eff,
                            ll: fmm_res.ll,
                            rank: fmm_res.rank,
                            fmm: Some(fmm_res),
                            gsem: None,
                            entropy: ent,
                        });
                    } else {
                        return Err(rc_err(301, "last estimates not found"));
                    }
                } else if active_is_gsem {
                    if let Some(g) = self.last_gsem.clone() {
                        if g.n_classes < 2 {
                            return Err(rc_err(321, "active gsem model has no latent classes"));
                        }
                        let ent = gsem_entropy(&g);
                        models.push(LcEntry {
                            name: nm.clone(),
                            n_classes: g.n_classes,
                            n_obs_eff: g.effective_n_obs(),
                            ll: g.ll,
                            rank: g.free_theta.len(),
                            fmm: None,
                            gsem: Some(g),
                            entropy: ent,
                        });
                    } else {
                        return Err(rc_err(301, "last estimates not found"));
                    }
                } else {
                    return Err(rc_err(301, "last estimates not found"));
                }
            } else if let Some(snap) = self.stored_eclass.get(nm) {
                if let Some(fmm_res) = snap.fmm.clone() {
                    let ent = compute_entropy(&fmm_res);
                    models.push(LcEntry {
                        name: nm.clone(),
                        n_classes: fmm_res.n_classes,
                        n_obs_eff: fmm_res.n_obs_eff,
                        ll: fmm_res.ll,
                        rank: fmm_res.rank,
                        fmm: Some(fmm_res),
                        gsem: None,
                        entropy: ent,
                    });
                } else if let Some(g) = snap.gsem.clone() {
                    if g.lclass_name.is_none() {
                        return Err(rc_err(111, format!("estimation result '{nm}' is not a latent class model")));
                    }
                    let ent = gsem_entropy(&g);
                    models.push(LcEntry {
                        name: nm.clone(),
                        n_classes: g.n_classes,
                        n_obs_eff: g.effective_n_obs(),
                        ll: g.ll,
                        rank: g.free_theta.len(),
                        fmm: None,
                        gsem: Some(g),
                        entropy: ent,
                    });
                } else {
                    return Err(rc_err(111, format!("estimation result '{nm}' is not an fmm model")));
                }
            } else {
                return Err(rc_err(111, format!("estimation result '{nm}' not found")));
            }
        }
        fn gsem_entropy(g: &crate::sem::GsemFitResult) -> Option<f64> {
            let n_eff = g.effective_n_obs();
            if g.n_classes < 2 || n_eff <= 0.0 {
                return None;
            }
            let is_fw = g.is_fweight();
            let mut s = 0.0;
            for (i, row) in g.class_posteriors.iter().enumerate() {
                let w = if is_fw {
                    g.obs_weights.get(i).copied().unwrap_or(1.0)
                } else {
                    1.0
                };
                for &p in row {
                    if p > 1e-300 {
                        s += w * p * p.ln();
                    }
                }
            }
            Some((1.0 + s / (n_eff * (g.n_classes as f64).ln())).clamp(0.0, 1.0))
        }

        // Compute all 14 canonical statistics for each row
        let n_mod = models.len();
        let mut rows_mat = vec![vec![f64::NAN; 14]; n_mod];
        let mut any_lr_pair = false;
        for i in 0..n_mod {
            let m = &models[i];
            let c = m.n_classes as f64;
            let n = m.n_obs_eff;
            let ll = m.ll;
            let k = m.rank as f64;
            let aic = -2.0 * ll + 2.0 * k;
            let bic = -2.0 * ll + k * n.ln();
            let aicc = if n > k + 1.0 {
                aic + 2.0 * k * (k + 1.0) / (n - k - 1.0)
            } else {
                f64::NAN
            };
            let caic = -2.0 * ll + k * (n.ln() + 1.0);
            let ent = m.entropy.unwrap_or(f64::NAN);

            rows_mat[i][0] = c;
            rows_mat[i][1] = n;
            rows_mat[i][2] = ll;
            rows_mat[i][3] = k;
            rows_mat[i][4] = aic;
            rows_mat[i][5] = bic;
            rows_mat[i][6] = aicc;
            rows_mat[i][7] = caic;
            rows_mat[i][8] = ent;

            if i > 0 {
                if let (Some(ref m1), Some(ref m2)) = (&models[i - 1].fmm, &m.fmm) {
                    if let Some((df, vlmr, pv, lmr, pl)) = compute_vlmr_lmr(m1, m2) {
                        rows_mat[i][9] = df;
                        rows_mat[i][10] = vlmr;
                        rows_mat[i][11] = pv;
                        rows_mat[i][12] = lmr;
                        rows_mat[i][13] = pl;
                        any_lr_pair = true;
                    }
                } else if let (Some(ref g1), Some(ref g2)) = (&models[i - 1].gsem, &m.gsem) {
                    if g2.n_classes == g1.n_classes + 1 && g1.e_sample == g2.e_sample {
                        if let Some((df, vlmr, pv, lmr, pl)) =
                            crate::fmm::compute_vlmr_lmr_from_scores(
                                g2.effective_n_obs(),
                                g1.ll,
                                g2.ll,
                                g1.free_theta.len(),
                                g2.free_theta.len(),
                                &g2.obs_weights,
                                &g1.obs_scores_free,
                                &g1.a_inv_free,
                                &g2.obs_scores_free,
                                &g2.a_inv_free,
                            )
                        {
                            rows_mat[i][9] = df;
                            rows_mat[i][10] = vlmr;
                            rows_mat[i][11] = pv;
                            rows_mat[i][12] = lmr;
                            rows_mat[i][13] = pl;
                            any_lr_pair = true;
                        }
                    }
                }
            }
        }

        // Determine tables to print
        let tables: Vec<Vec<String>> = if !custom_results.is_empty() {
            custom_results
        } else if split_tbl {
            if show_all {
                vec![
                    vec!["N", "rank", "aic", "bic", "aicc", "caic", "entropy"].into_iter().map(String::from).collect(),
                    vec!["k_classes", "ll", "df", "vlmr", "p_vlmr", "lmr", "p_lmr"].into_iter().map(String::from).collect(),
                ]
            } else {
                let mut t1 = vec!["N".to_string(), "rank".to_string()];
                if show_aic { t1.push("aic".to_string()); }
                if show_bic { t1.push("bic".to_string()); }
                if show_aicc { t1.push("aicc".to_string()); }
                if show_caic { t1.push("caic".to_string()); }
                if show_entropy { t1.push("entropy".to_string()); }
                let mut t2 = vec!["k_classes".to_string(), "ll".to_string()];
                if any_lr_pair && show_lrtests {
                    t2.push("df".to_string());
                    if show_vlmr { t2.push("vlmr".to_string()); t2.push("p_vlmr".to_string()); }
                    if show_lmr { t2.push("lmr".to_string()); t2.push("p_lmr".to_string()); }
                }
                vec![t1, t2]
            }
        } else {
            let mut cols = vec!["k_classes".to_string(), "N".to_string(), "ll".to_string(), "rank".to_string()];
            if show_aic { cols.push("aic".to_string()); }
            if show_bic { cols.push("bic".to_string()); }
            if show_aicc { cols.push("aicc".to_string()); }
            if show_caic { cols.push("caic".to_string()); }
            if show_entropy { cols.push("entropy".to_string()); }
            if any_lr_pair && show_lrtests {
                cols.push("df".to_string());
                if show_vlmr { cols.push("vlmr".to_string()); cols.push("p_vlmr".to_string()); }
                if show_lmr { cols.push("lmr".to_string()); cols.push("p_lmr".to_string()); }
            }
            vec![cols]
        };

        let col_idx = |nm: &str| -> usize {
            match nm.to_ascii_lowercase().as_str() {
                "k_classes" => 0,
                "n" => 1,
                "ll" => 2,
                "rank" => 3,
                "aic" => 4,
                "bic" => 5,
                "aicc" => 6,
                "caic" => 7,
                "entropy" => 8,
                "df" => 9,
                "vlmr" => 10,
                "p_vlmr" => 11,
                "lmr" => 12,
                "p_lmr" => 13,
                _ => 0,
            }
        };
        let col_header = |nm: &str| -> &'static str {
            match nm.to_ascii_lowercase().as_str() {
                "k_classes" => "Classes",
                "n" => "N",
                "ll" => "ll",
                "rank" => "Rank",
                "aic" => "AIC",
                "bic" => "BIC",
                "aicc" => "AICc",
                "caic" => "CAIC",
                "entropy" => "Entropy",
                "df" => "df",
                "vlmr" => "VLMR",
                "p_vlmr" => "P>VLMR",
                "lmr" => "LMR",
                "p_lmr" => "P>LMR",
                _ => "",
            }
        };
        let fmt_cell = |nm: &str, v: f64| -> String {
            if !v.is_finite() {
                return String::new();
            }
            let nl = nm.to_ascii_lowercase();
            if nl == "p_lmr" || nl == "p_vlmr" {
                if let Some(mp) = pmin {
                    if v < mp {
                        let m_str = table_collect::apply_nformat(&pfmt, mp);
                        if let Some(ref lbl) = pmin_label {
                            return lbl.replace("%s", m_str.trim());
                        }
                        return format!("<{}", m_str.trim());
                    }
                }
                return table_collect::apply_nformat(&pfmt, v).trim().to_string();
            }
            let fmt = nformats
                .get(&nl)
                .or_else(|| nformats.get("*"))
                .map(String::as_str)
                .unwrap_or_else(|| match nl.as_str() {
                    "k_classes" | "n" | "rank" | "df" => "%21.0fc",
                    "entropy" => "%6.4f",
                    _ => "%21.2fc",
                });
            table_collect::apply_nformat(fmt, v).trim().to_string()
        };

        // Render text & store into CollectionStore
        let mut rendered = String::new();
        let pad = " ".repeat(extraspace);
        let name_w = if shownames {
            models.iter().map(|e| e.name.len()).max().unwrap_or(4).max(4) + 2
        } else {
            0
        };
        rendered.push_str("Latent class statistics\n");
        for (ti, cols) in tables.iter().enumerate() {
            rendered.push('\n');
            let widths: Vec<usize> = cols
                .iter()
                .map(|c| {
                    let hw = col_header(c).len();
                    let dw = rows_mat.iter().map(|r| fmt_cell(c, r[col_idx(c)]).len()).max().unwrap_or(0);
                    hw.max(dw) + 1
                })
                .collect();
            let mut hdr = if shownames { format!("{:<w$}", "", w = name_w) } else { String::new() };
            for (ci, c) in cols.iter().enumerate() {
                hdr.push_str(&pad);
                hdr.push_str(&format!("{:>w$}", col_header(c), w = widths[ci]));
            }
            rendered.push_str(&hdr);
            rendered.push('\n');
            let rule_len = hdr.len();
            rendered.push_str(&"-".repeat(rule_len));
            rendered.push('\n');
            for (ri, ent) in models.iter().enumerate() {
                let mn = &ent.name;
                let mut line = if shownames {
                    format!("{:<w$}", mn, w = name_w)
                } else {
                    String::new()
                };
                for (ci, c) in cols.iter().enumerate() {
                    let s = fmt_cell(c, rows_mat[ri][col_idx(c)]);
                    line.push_str(&pad);
                    line.push_str(&format!("{:>w$}", s, w = widths[ci]));
                }
                rendered.push_str(&line);
                rendered.push('\n');
            }
            rendered.push_str(&"-".repeat(rule_len));
            rendered.push('\n');

            let has_ic = cols.iter().any(|c| matches!(c.to_ascii_lowercase().as_str(), "aic" | "bic" | "aicc" | "caic"));
            let has_lr = cols.iter().any(|c| matches!(c.to_ascii_lowercase().as_str(), "lmr" | "vlmr" | "p_lmr" | "p_vlmr"));
            if has_ic && show_icnotes && (ti == 0 || tables.len() == 1) {
                if cols.iter().any(|c| c.eq_ignore_ascii_case("aic")) {
                    rendered.push_str("AIC is the Akaike information criterion.\n");
                }
                if cols.iter().any(|c| c.eq_ignore_ascii_case("bic")) {
                    rendered.push_str("BIC is the Bayesian information criterion.\n");
                }
                if cols.iter().any(|c| c.eq_ignore_ascii_case("aicc")) {
                    rendered.push_str("AICc is the corrected Akaike information criterion.\n");
                }
                if cols.iter().any(|c| c.eq_ignore_ascii_case("caic")) {
                    rendered.push_str("CAIC is the consistent Akaike information criterion.\n");
                }
                if cols.iter().any(|c| !c.eq_ignore_ascii_case("aic") && matches!(c.to_ascii_lowercase().as_str(), "bic" | "aicc" | "caic")) {
                    rendered.push_str("BIC, AICc, and CAIC use N = number of observations.\n");
                }
            }
            if has_lr && show_lrnotes {
                if cols.iter().any(|c| c.eq_ignore_ascii_case("vlmr")) {
                    rendered.push_str("VLMR is the Vuong-Lo-Mendell-Rubin likelihood-ratio test statistic.\n");
                }
                if cols.iter().any(|c| c.eq_ignore_ascii_case("lmr")) {
                    rendered.push_str("LMR is the Lo-Mendell-Rubin-adjusted likelihood-ratio test statistic.\n");
                }
                rendered.push_str("Likelihood-ratio tests compare the given model versus the same model with one less latent class.\n");
            }
        }

        if !quiet {
            print!("{rendered}");
        }

        // Populate collection `cname` with stored results & rendered text
        let model_names: Vec<String> = models.iter().map(|e| e.name.clone()).collect();
        let stat_names: [&str; 14] = [
            "k_classes", "N", "ll", "rank", "aic", "bic", "aicc", "caic",
            "entropy", "df", "vlmr", "p_vlmr", "lmr", "p_lmr",
        ];
        table_collect::populate_lcstats_collection(
            &mut self.collections,
            &cname,
            &model_names,
            &stat_names,
            &rows_mat,
            rendered,
        );

        // Store r(S) matrix (n_mod x 14)
        let s_flat: Vec<f64> = rows_mat.iter().flat_map(|r| r.iter().copied()).collect();
        let mut s_mat = StataMatrix::new(n_mod, 14, s_flat);
        s_mat.row_names = models.iter().map(|e| e.name.clone()).collect();
        s_mat.col_names = [
            "k_classes", "N", "ll", "rank", "aic", "bic", "aicc", "caic",
            "entropy", "df", "vlmr", "p_vlmr", "lmr", "p_lmr",
        ].into_iter().map(String::from).collect();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("S".to_string(), s_mat);
        Ok(())
    }
}

// ============================================================================
// Output formatting helpers
// ============================================================================

fn build_fmm_r_table(res: &FmmResult, level: f64) -> StataMatrix {
    let k = res.b.len();
    let zcrit = normal_inv_cdf(0.5 + 0.5 * (level / 100.0));
    let mut data = vec![f64::NAN; 9 * k];
    for (j, pm) in res.params.iter().enumerate() {
        let b = res.b[j];
        let se = res.vcov[j][j].max(0.0).sqrt();
        data[j] = b;
        data[k + j] = se;
        data[7 * k + j] = zcrit;
        data[8 * k + j] = 0.0;
        if pm.transform == ParamTransform::ExpVariance && b > 0.0 && se > 0.0 {
            // Log-transformed CI, no z/pvalue (matches Stata)
            let lb = (b.ln() - zcrit * (se / b)).exp();
            let ub = (b.ln() + zcrit * (se / b)).exp();
            data[4 * k + j] = lb;
            data[5 * k + j] = ub;
        } else if pm.is_aux {
            // Auxiliary params: no z/pvalue, symmetric CI
            data[4 * k + j] = b - zcrit * se;
            data[5 * k + j] = b + zcrit * se;
        } else {
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            data[2 * k + j] = z;
            data[3 * k + j] = p;
            data[4 * k + j] = b - zcrit * se;
            data[5 * k + j] = b + zcrit * se;
        }
    }
    let mut mat = StataMatrix::new(9, k, data);
    mat.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"].into_iter().map(String::from).collect();
    mat.col_names = res.params.iter().map(|pm| pm.col.clone()).collect();
    mat.col_eqs = res.params.iter().map(|pm| pm.eq.clone()).collect();
    mat
}

fn print_fmm_output(
    res: &FmmResult,
    ds: Option<&Dataset>,
    disp: &FmmDisplayOpts,
    noestimate: bool,
) {
    let show_legend = disp.coeflegend || noestimate;
    let zcrit = normal_inv_cdf(0.5 + 0.5 * (disp.level / 100.0));
    let lvl_s = fmt_level(disp.level);

    if !disp.noheader {
        println!(
            "{:<52} Number of obs = {:>6}",
            "Finite mixture model",
            fmt_comma_int(res.n_obs_eff.round() as i64)
        );
        println!("Log likelihood = {}", coef_table::fmt_g(res.ll, 10));
        if !res.converged && !noestimate {
            println!("convergence not achieved");
        }
        println!();
    }
    if disp.notable {
        return;
    }

    // 1. Latent class probability equation table (if G > 1)
    if res.n_classes > 1 {
        if show_legend {
            println!("------------------------------------------------------------------------------");
            println!("{:>13} | {:>11}  Legend", "", "Coefficient");
            println!("--------------+---------------------------------------------------------------");
        } else {
            println!("------------------------------------------------------------------------------");
            println!("{:>13} | {:>11}  {:>10} {:>7}  {:>5}     [{lvl_s}% conf. interval]", "", "Coefficient", "Std. err.", "z", "P>|z|");
            println!("--------------+---------------------------------------------------------------");
        }
        for c in 0..res.n_classes {
            let hdr = format!("{}.{}", c + 1, res.lclabel);
            if c == res.lcbase {
                println!("{:>13}   (base outcome)", abbrev_13(&hdr));
                println!();
                continue;
            }
            println!("{:>13} |", abbrev_13(&hdr));
            for (j, pm) in res.params.iter().enumerate() {
                if pm.is_lcprob && pm.class_idx == Some(c) {
                    print_param_row(j, pm, res, ds, zcrit, show_legend, false);
                }
            }
            if c + 1 < res.n_classes {
                println!();
            }
        }
        println!("------------------------------------------------------------------------------");
        println!();
    }

    // 2. Per-component tables (skip pointmass)
    for (c, comp) in res.components.iter().enumerate() {
        if comp.kind.is_pointmass() {
            continue;
        }
        let dep = if matches!(comp.kind, FmmComponentKind::Streg { .. }) {
            "_t".to_string()
        } else {
            comp.depvar_name.clone()
        };
        if !disp.nodvheader {
            if let (Some(fails), Some(trisk)) = (res.st_failures, res.st_time_at_risk) {
                println!("Class:    {}", c + 1);
                println!("Response: {:<40} No. of failures = {:>9}", dep, fmt_comma_int(fails.round() as i64));
                println!("Model:    {:<40} Time at risk    = {}", comp.kind.display_model(), fmt_comma_dec(trisk, 2));
            } else {
                println!("Class:    {}", c + 1);
                println!("Response: {dep}");
                println!("Model:    {}", comp.kind.display_model());
            }
            println!();
        }
        if show_legend {
            println!("------------------------------------------------------------------------------");
            println!("{:>13} | {:>11}  Legend", "", "Coefficient");
            println!("--------------+---------------------------------------------------------------");
        } else {
            println!("------------------------------------------------------------------------------");
            println!("{:>13} | {:>11}  {:>10} {:>7}  {:>5}     [{lvl_s}% conf. interval]", "", "Coefficient", "Std. err.", "z", "P>|z|");
            println!("--------------+---------------------------------------------------------------");
        }

        // Structural parameters grouped by equation
        let mut cur_eq = String::new();
        let mut prev_fv_var = String::new();
        for (j, pm) in res.params.iter().enumerate() {
            if pm.class_idx == Some(c) && !pm.is_lcprob && !pm.is_aux {
                if pm.eq != cur_eq {
                    println!("{:>13} |", abbrev_13(&pm.eq));
                    cur_eq = pm.eq.clone();
                    prev_fv_var.clear();
                }
                // Print factor-variable header (e.g. `sex` before `Female`)
                if !pm.display_name.contains('#') {
                    if let Some((_, vname)) = pm.display_name.split_once('.') {
                        if vname != prev_fv_var {
                            println!("{:>13} |", abbrev_13(vname));
                            prev_fv_var = vname.to_string();
                        }
                    }
                }
                print_param_row(j, pm, res, ds, zcrit, show_legend, false);
            }
        }

        // Auxiliary parameters
        let aux_idxs: Vec<usize> = res
            .params
            .iter()
            .enumerate()
            .filter(|(_, pm)| pm.class_idx == Some(c) && pm.is_aux)
            .map(|(j, _)| j)
            .collect();
        if !aux_idxs.is_empty() {
            println!("--------------+---------------------------------------------------------------");
            let mut prev_aeq = String::new();
            for j in aux_idxs {
                let pm = &res.params[j];
                if !pm.display_name.starts_with("var(") && !pm.display_name.starts_with("cov(") && pm.eq != prev_aeq {
                    println!("{:>13} |", abbrev_13(&pm.eq));
                    prev_aeq = pm.eq.clone();
                }
                print_param_row(j, pm, res, ds, zcrit, show_legend, true);
            }
        }
        println!("------------------------------------------------------------------------------");
        println!();
    }
}

fn print_param_row(
    j: usize,
    pm: &FmmParamMeta,
    res: &FmmResult,
    ds: Option<&Dataset>,
    zcrit: f64,
    show_legend: bool,
    is_aux: bool,
) {
    let b = res.b[j];
    let lbl = if is_aux {
        pm.display_name.clone()
    } else {
        format_coef_row_label(&pm.display_name, ds)
    };
    if show_legend {
        println!("{:>13} | {:>11}  _b[{}]", abbrev_13(&lbl), fmt_coef(b), pm.legend);
        return;
    }
    let se = res.vcov[j][j].max(0.0).sqrt();
    if pm.transform == ParamTransform::ExpVariance && b > 0.0 && se > 0.0 {
        let lb = (b.ln() - zcrit * (se / b)).exp();
        let ub = (b.ln() + zcrit * (se / b)).exp();
        println!(
            "{:>13} | {:>11}  {:>10}                {:>10}  {:>10}",
            abbrev_13(&lbl),
            fmt_coef(b),
            fmt_coef(se),
            fmt_coef(lb),
            fmt_coef(ub)
        );
    } else if is_aux {
        let lb = b - zcrit * se;
        let ub = b + zcrit * se;
        println!(
            "{:>13} | {:>11}  {:>10}                {:>10}  {:>10}",
            abbrev_13(&lbl),
            fmt_coef(b),
            fmt_coef(se),
            fmt_coef(lb),
            fmt_coef(ub)
        );
    } else {
        let z = if se > 0.0 { b / se } else { f64::NAN };
        let p = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
        let lb = b - zcrit * se;
        let ub = b + zcrit * se;
        println!(
            "{:>13} | {:>11}  {:>10} {:>7.2}  {:>5.3}    {:>10}  {:>10}",
            abbrev_13(&lbl),
            fmt_coef(b),
            fmt_coef(se),
            z,
            p,
            fmt_coef(lb),
            fmt_coef(ub)
        );
    }
}

fn format_coef_row_label(display_name: &str, ds: Option<&Dataset>) -> String {
    if display_name.contains('#') {
        return display_name.to_string();
    }
    if let Some((lvl, vname)) = display_name.split_once('.') {
        if let Some(vl) = coef_table::lookup_value_label(ds, vname, lvl) {
            return vl;
        }
    }
    display_name.to_string()
}

fn abbrev_13(s: &str) -> String {
    if s.chars().count() <= 13 {
        s.to_string()
    } else {
        let chars: Vec<char> = s.chars().collect();
        format!("{}~{}", chars[..6].iter().collect::<String>(), chars[chars.len() - 6..].iter().collect::<String>())
    }
}

fn fmt_coef(v: f64) -> String {
    if !v.is_finite() {
        return ".".to_string();
    }
    let abs = v.abs();
    if abs == 0.0 {
        return "0".to_string();
    }
    if abs < 1e-4 || abs >= 1e7 {
        format!("{v:.2e}")
    } else {
        format!("{v:.7}").trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn fmt_level(level: f64) -> String {
    if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level}")
    }
}

fn fmt_comma_int(n: i64) -> String {
    let neg = n < 0;
    let s = n.unsigned_abs().to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    if neg {
        out.push('-');
    }
    out.chars().rev().collect()
}

fn fmt_comma_dec(v: f64, dec: usize) -> String {
    let s = format!("{v:.dec$}");
    if let Some((ip, fp)) = s.split_once('.') {
        let n = ip.parse::<i64>().unwrap_or(0);
        format!("{}.{}", fmt_comma_int(n), fp)
    } else {
        s
    }
}

fn fmt_num_compact(v: f64) -> String {
    if (v - v.round()).abs() < 1e-12 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

// ============================================================================
// Parsing helpers
// ============================================================================

struct FmmDisplayOpts {
    level: f64,
    noheader: bool,
    nodvheader: bool,
    notable: bool,
    coeflegend: bool,
}

enum StartValuesSpecRaw {
    Factor,
    ClassId(String),
    ClassPr(Vec<String>),
    RandomId { draws: usize, seed: Option<u64> },
    RandomPr { draws: usize, seed: Option<u64> },
    Jitter { c_mag: f64, v_mag: f64, draws: usize, seed: Option<u64> },
    Zero,
}

struct ParsedFmmOpts {
    lclabel: String,
    lcbase: Option<usize>,
    lcinvariant: LcInvariant,
    global_lcprob: Option<Vec<String>>,
    constraint_ids: Vec<usize>,
    vce: VceMode,
    is_opg: bool,
    startvalues_raw_enum: StartValuesSpecRaw,
    em_iterate: usize,
    em_tol: f64,
    em_ltol: f64,
    iterate: usize,
    tol: f64,
    ltol: f64,
    nrtol: f64,
    nonrtol: bool,
    difficult: bool,
    technique: String,
    log: bool,
    trace: bool,
    noestimate: bool,
    from_name: Option<String>,
    disp: FmmDisplayOpts,
}

struct ParsedComponent {
    model: String,
    depvars: Vec<String>,
    indepvars: Vec<String>,
    endog: Vec<String>,
    instruments: Vec<String>,
    noconstant: bool,
    asis: bool,
    lcprob: Option<Vec<String>>,
    offset: Option<String>,
    exposure: Option<String>,
    link: Option<FmmLink>,
    glm_family: Option<FmmGlmFamily>,
    binom_trials_const: Option<f64>,
    binom_trials_var: Option<String>,
    nb_const_disp: bool,
    baseoutcome: Option<f64>,
    pointmass_val: i64,
    st_dist: Option<FmmSurvivalDist>,
    st_time: bool,
    ll_const: Option<f64>,
    ll_var: Option<String>,
    ll_auto: bool,
    ul_const: Option<f64>,
    ul_var: Option<String>,
    ul_auto: bool,
}

fn find_top_level_colon(s: &str) -> Option<usize> {
    let mut depth = 0usize;
    let mut in_q = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_q = !in_q,
            '(' | '[' if !in_q => depth += 1,
            ')' | ']' if !in_q => depth = depth.saturating_sub(1),
            ':' if !in_q && depth == 0 => return Some(i),
            _ => {}
        }
    }
    None
}

fn extract_bracket_weight(s: &str) -> (String, Option<(String, String)>) {
    if let Some(lp) = s.find('[') {
        if let Some(rp) = s[lp..].find(']') {
            let inside = s[lp + 1..lp + rp].trim();
            let before = s[..lp].trim();
            let after = s[lp + rp + 1..].trim();
            let rem = if after.is_empty() {
                before.to_string()
            } else {
                format!("{before} {after}")
            };
            if let Some((k, e)) = inside.split_once('=') {
                return (rem, Some((k.trim().to_string(), e.trim().to_string())));
            }
        }
    }
    (s.to_string(), None)
}

fn parse_hybrid_components(rhs: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    let mut depth = 0usize;
    let mut start = None;
    let mut in_q = false;
    for (i, ch) in rhs.char_indices() {
        match ch {
            '"' => in_q = !in_q,
            '(' if !in_q => {
                if depth == 0 {
                    start = Some(i + 1);
                }
                depth += 1;
            }
            ')' if !in_q => {
                if depth == 0 {
                    return Err(rc_err(198, "unmatched ')' in fmm component specification"));
                }
                depth -= 1;
                if depth == 0 {
                    if let Some(st) = start.take() {
                        let inner = rhs[st..i].trim();
                        if !inner.is_empty() {
                            out.push(inner.to_string());
                        }
                    }
                }
            }
            _ => {}
        }
    }
    if depth != 0 {
        return Err(rc_err(198, "unmatched '(' in fmm component specification"));
    }
    if out.is_empty() {
        return Err(rc_err(198, "hybrid fmm syntax requires parenthesized component specifications"));
    }
    Ok(out)
}

fn parse_fmm_display_opts(opts_str: &str, default_level: f64) -> Result<FmmDisplayOpts, String> {
    let mut disp = FmmDisplayOpts {
        level: default_level,
        noheader: false,
        nodvheader: false,
        notable: false,
        coeflegend: false,
    };
    for tok in split_option_tokens(opts_str) {
        let low = tok.to_ascii_lowercase();
        if low == "noheader" || low == "nohead" {
            disp.noheader = true;
        } else if low == "nodvheader" || low == "nodvh" {
            disp.nodvheader = true;
        } else if low == "notable" || low == "notab" {
            disp.notable = true;
        } else if low == "coeflegend" || low == "coefl" {
            disp.coeflegend = true;
        } else if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
            let lv = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            if !(10.0..=99.99).contains(&lv) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            disp.level = lv;
        }
    }
    Ok(disp)
}

fn parse_fmm_options(opts_str: &str, default_level: f64) -> Result<ParsedFmmOpts, String> {
    let disp = parse_fmm_display_opts(opts_str, default_level)?;
    let mut lclabel = "Class".to_string();
    let mut lcbase = None;
    let mut lcinvariant = LcInvariant::default();
    let mut global_lcprob = None;
    let mut constraint_ids = Vec::new();
    let mut vce = VceMode::Oim;
    let mut is_opg = false;
    let mut sv_raw = StartValuesSpecRaw::Factor;
    let mut em_iterate = 20usize;
    let mut em_tol = 1e-4;
    let mut em_ltol = 1e-6;
    let mut iterate = 300usize;
    let mut tol = 1e-6;
    let mut ltol = 1e-7;
    let mut nrtol = 1e-5;
    let mut nonrtol = false;
    let mut difficult = false;
    let mut technique = "nr".to_string();
    let mut log = true;
    let mut trace = false;
    let mut noestimate = false;
    let mut from_name = None;

    for tok in split_option_tokens(opts_str) {
        let low = tok.to_ascii_lowercase();
        if matches!(low.as_str(), "noheader" | "nohead" | "nodvheader" | "nodvh" | "notable" | "notab" | "coeflegend" | "coefl" | "nocnsreport" | "collinear" | "noci" | "nopvalues" | "noomitted" | "vsquish" | "noemptycells" | "baselevels" | "allbaselevels" | "nofvlabel" | "nolstretch") {
            continue;
        }
        if low == "nolog" {
            log = false;
        } else if low == "log" {
            log = true;
        } else if low == "trace" {
            trace = true;
        } else if low == "difficult" {
            difficult = true;
        } else if low == "nonrtolerance" || low == "nonrtol" {
            nonrtol = true;
        } else if low == "noestimate" || low == "noest" {
            noestimate = true;
        } else if let Some(inner) = parse_paren_option(&tok, &["lclabel"]) {
            let s = inner.trim();
            if !s.is_empty() {
                lclabel = s.to_string();
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["lcbase"]) {
            lcbase = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid lcbase({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&tok, &["lcprob"]) {
            global_lcprob = Some(split_names(inner.trim()));
        } else if let Some(inner) = parse_paren_option(&tok, &["lcinvariant", "lcinv"]) {
            for kw in inner.split_whitespace() {
                match kw.to_ascii_lowercase().as_str() {
                    "none" => lcinvariant = LcInvariant::default(),
                    "cons" => lcinvariant.cons = true,
                    "coef" => lcinvariant.coef = true,
                    "errvar" => lcinvariant.errvar = true,
                    "scale" => lcinvariant.scale = true,
                    "all" => {
                        lcinvariant = LcInvariant {
                            cons: true,
                            coef: true,
                            errvar: true,
                            scale: true,
                        };
                    }
                    other => return Err(rc_err(198, format!("invalid lcinvariant({other})"))),
                }
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["constraints", "const", "c"]) {
            for part in inner.split(|c: char| c.is_whitespace() || c == ',') {
                let p = part.trim();
                if p.is_empty() {
                    continue;
                }
                if let Some((a, b)) = p.split_once('/') {
                    let lo: usize = a.trim().parse().map_err(|_| rc_err(198, format!("invalid constraint '{p}'")))?;
                    let hi: usize = b.trim().parse().map_err(|_| rc_err(198, format!("invalid constraint '{p}'")))?;
                    for id in lo..=hi {
                        constraint_ids.push(id);
                    }
                } else {
                    let id: usize = p.parse().map_err(|_| rc_err(198, format!("invalid constraint '{p}'")))?;
                    constraint_ids.push(id);
                }
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
            let parts: Vec<&str> = inner.split_whitespace().collect();
            match parts.first().map(|s| s.to_ascii_lowercase()).as_deref() {
                Some("oim") => {
                    vce = VceMode::Oim;
                    is_opg = false;
                }
                Some("opg") => {
                    vce = VceMode::Oim;
                    is_opg = true;
                }
                Some("robust") | Some("rob") | Some("r") => {
                    vce = VceMode::Robust;
                    is_opg = false;
                }
                Some("cluster") | Some("cl") => {
                    let cv = parts.get(1).ok_or_else(|| rc_err(198, "vce(cluster) requires a variable name"))?;
                    vce = VceMode::Cluster((*cv).to_string());
                    is_opg = false;
                }
                _ => return Err(rc_err(198, format!("invalid vce({inner})"))),
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["startvalues", "startval"]) {
            let (sv_main, sv_opts) = split_comma(&inner);
            let sv_toks = split_names(sv_main.trim());
            let mut draws = 1usize;
            let mut seed: Option<u64> = None;
            for so in split_option_tokens(sv_opts) {
                if let Some(d_s) = parse_paren_option(&so, &["draws"]) {
                    draws = d_s.trim().parse::<usize>().unwrap_or(1).max(1);
                } else if let Some(s_s) = parse_paren_option(&so, &["seed"]) {
                    seed = s_s.trim().parse::<u64>().ok();
                } else if let Some(it_s) = parse_paren_option(&so, &["iterate", "iter"]) {
                    if let Ok(it) = it_s.trim().parse::<usize>() {
                        em_iterate = it;
                    }
                }
            }
            match sv_toks.first().map(|s| s.to_ascii_lowercase()).as_deref() {
                Some("factor") | None => sv_raw = StartValuesSpecRaw::Factor,
                Some("zero") => sv_raw = StartValuesSpecRaw::Zero,
                Some("classid") => {
                    let cn = sv_toks.get(1).ok_or_else(|| rc_err(198, "startvalues(classid) requires a variable name"))?;
                    sv_raw = StartValuesSpecRaw::ClassId(cn.clone());
                }
                Some("classpr") => {
                    sv_raw = StartValuesSpecRaw::ClassPr(sv_toks[1..].to_vec());
                }
                Some("randomid") => sv_raw = StartValuesSpecRaw::RandomId { draws, seed },
                Some("randompr") => sv_raw = StartValuesSpecRaw::RandomPr { draws, seed },
                Some("jitter") => {
                    let cm = sv_toks.get(1).and_then(|s| s.parse::<f64>().ok()).unwrap_or(1.0);
                    let vm = sv_toks.get(2).and_then(|s| s.parse::<f64>().ok()).unwrap_or(1.0);
                    sv_raw = StartValuesSpecRaw::Jitter { c_mag: cm, v_mag: vm, draws, seed };
                }
                Some(other) => return Err(rc_err(198, format!("invalid startvalues({other})"))),
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["emopts"]) {
            for eo in split_option_tokens(&inner) {
                if let Some(it_s) = parse_paren_option(&eo, &["iterate", "iter"]) {
                    em_iterate = it_s.trim().parse::<usize>().unwrap_or(20);
                } else if let Some(t_s) = parse_paren_option(&eo, &["tolerance", "tol"]) {
                    em_tol = t_s.trim().parse::<f64>().unwrap_or(1e-4);
                } else if let Some(lt_s) = parse_paren_option(&eo, &["ltolerance", "ltol"]) {
                    em_ltol = lt_s.trim().parse::<f64>().unwrap_or(1e-6);
                }
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["iterate", "iter"]) {
            iterate = inner.trim().parse::<usize>().unwrap_or(300);
        } else if let Some(inner) = parse_paren_option(&tok, &["tolerance", "tol"]) {
            tol = inner.trim().parse::<f64>().unwrap_or(1e-6);
        } else if let Some(inner) = parse_paren_option(&tok, &["ltolerance", "ltol"]) {
            ltol = inner.trim().parse::<f64>().unwrap_or(1e-7);
        } else if let Some(inner) = parse_paren_option(&tok, &["nrtolerance", "nrtol"]) {
            nrtol = inner.trim().parse::<f64>().unwrap_or(1e-5);
        } else if let Some(inner) = parse_paren_option(&tok, &["technique", "tech"]) {
            technique = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&tok, &["from"]) {
            let mat_tok = inner.split(',').next().unwrap_or("").trim();
            if !mat_tok.is_empty() {
                from_name = Some(mat_tok.to_string());
            }
        } else if parse_paren_option(&tok, &["level", "l", "fvwrap", "fvwrapon", "cformat", "pformat", "sformat"]).is_some() {
            continue;
        } else {
            return Err(rc_err(198, format!("option {tok} not allowed in fmm")));
        }
    }

    Ok(ParsedFmmOpts {
        lclabel,
        lcbase,
        lcinvariant,
        global_lcprob,
        constraint_ids,
        vce,
        is_opg,
        startvalues_raw_enum: sv_raw,
        em_iterate,
        em_tol,
        em_ltol,
        iterate,
        tol,
        ltol,
        nrtol,
        nonrtol,
        difficult,
        technique,
        log,
        trace,
        noestimate,
        from_name,
        disp,
    })
}

fn parse_single_component(raw: &str, is_standard: bool) -> Result<ParsedComponent, String> {
    let (main, opts_str) = split_comma(raw.trim());
    let (model_raw, after_model) = split_word(main.trim());
    let model = match model_raw.to_ascii_lowercase().as_str() {
        "reg" | "regr" | "regre" | "regres" | "regress" => "regress",
        "betareg" => "betareg",
        "cloglog" => "cloglog",
        "glm" => "glm",
        "intreg" => "intreg",
        "ivreg" | "ivregress" => "ivregress",
        "logit" | "logi" => "logit",
        "mlogit" | "mlogi" => "mlogit",
        "nbreg" => "nbreg",
        "ologit" | "ologi" => "ologit",
        "oprobit" | "oprob" => "oprobit",
        "pointmass" => "pointmass",
        "poisson" | "poiss" | "pois" => "poisson",
        "probit" | "prob" => "probit",
        "streg" => "streg",
        "tobit" | "tobi" => "tobit",
        "tpoisson" | "tpois" => "tpoisson",
        "truncreg" => "truncreg",
        other => return Err(rc_err(198, format!("fmm: unsupported model '{other}'"))),
    }
    .to_string();

    if model == "pointmass" && is_standard {
        return Err(rc_err(198, "pointmass requires hybrid fmm syntax"));
    }

    let mut depvars = Vec::new();
    let mut indepvars = Vec::new();
    let mut endog = Vec::new();
    let mut instruments = Vec::new();

    if model == "ivregress" {
        // Parse: depvar [varlist1] (varlist2 = varlist_iv)
        let am = after_model.trim();
        let Some(lp) = am.find('(') else {
            return Err(rc_err(198, "fmm: ivregress requires (endog = instruments)"));
        };
        let Some(rp) = am[lp..].find(')') else {
            return Err(rc_err(198, "unmatched '(' in fmm: ivregress"));
        };
        let before = split_names(am[..lp].trim());
        if before.is_empty() {
            return Err(rc_err(198, "fmm: ivregress requires dependent variable"));
        }
        depvars.push(before[0].clone());
        indepvars.extend(before[1..].iter().cloned());
        let inside = am[lp + 1..lp + rp].trim();
        let Some((el, ir)) = inside.split_once('=') else {
            return Err(rc_err(198, "fmm: ivregress requires '=' inside parentheses"));
        };
        endog = split_names(el.trim());
        instruments = split_names(ir.trim());
        let after = split_names(am[lp + rp + 1..].trim());
        indepvars.extend(after);
    } else if model == "streg" {
        indepvars = split_names(after_model.trim());
    } else if model == "intreg" {
        let toks = split_names(after_model.trim());
        if toks.len() < 2 {
            return Err(rc_err(198, "fmm: intreg requires two dependent variables"));
        }
        depvars.push(toks[0].clone());
        depvars.push(toks[1].clone());
        indepvars.extend(toks[2..].iter().cloned());
    } else {
        let toks = split_names(after_model.trim());
        if toks.is_empty() {
            return Err(rc_err(198, format!("fmm: {model} requires a dependent variable")));
        }
        depvars.push(toks[0].clone());
        indepvars.extend(toks[1..].iter().cloned());
    }

    let mut pc = ParsedComponent {
        model: model.clone(),
        depvars,
        indepvars,
        endog,
        instruments,
        noconstant: false,
        asis: false,
        lcprob: None,
        offset: None,
        exposure: None,
        link: None,
        glm_family: None,
        binom_trials_const: None,
        binom_trials_var: None,
        nb_const_disp: false,
        baseoutcome: None,
        pointmass_val: 0,
        st_dist: None,
        st_time: false,
        ll_const: None,
        ll_var: None,
        ll_auto: false,
        ul_const: None,
        ul_var: None,
        ul_auto: false,
    };

    for tok in split_option_tokens(opts_str) {
        let low = tok.to_ascii_lowercase();
        if matches!(low.as_str(), "noconstant" | "nocons" | "nocon" | "noc") {
            pc.noconstant = true;
        } else if low == "asis" {
            pc.asis = true;
        } else if low == "time" || low == "aft" {
            pc.st_time = true;
        } else if low == "ll" {
            pc.ll_auto = true;
        } else if low == "ul" {
            pc.ul_auto = true;
        } else if let Some(inner) = parse_paren_option(&tok, &["lcprob"]) {
            if is_standard {
                return Err(rc_err(198, "component lcprob() allowed only in hybrid syntax"));
            }
            pc.lcprob = Some(split_names(inner.trim()));
        } else if let Some(inner) = parse_paren_option(&tok, &["offset", "off"]) {
            pc.offset = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&tok, &["exposure", "exp"]) {
            pc.exposure = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&tok, &["link"]) {
            pc.link = Some(match inner.trim().to_ascii_lowercase().as_str() {
                "identity" | "id" => FmmLink::Identity,
                "log" => FmmLink::Log,
                "logit" => FmmLink::Logit,
                "probit" => FmmLink::Probit,
                "cloglog" => FmmLink::Cloglog,
                other => return Err(rc_err(198, format!("invalid link({other})"))),
            });
        } else if let Some(inner) = parse_paren_option(&tok, &["family", "fam"]) {
            let parts: Vec<&str> = inner.split_whitespace().collect();
            let fam = match parts.first().map(|s| s.to_ascii_lowercase()).as_deref() {
                Some("gaussian") | Some("normal") | Some("gauss") => FmmGlmFamily::Gaussian,
                Some("bernoulli") | Some("bern") => FmmGlmFamily::Bernoulli,
                Some("beta") => FmmGlmFamily::Beta,
                Some("binomial") | Some("bin") => {
                    if let Some(arg) = parts.get(1) {
                        if let Ok(k) = arg.parse::<f64>() {
                            pc.binom_trials_const = Some(k);
                        } else {
                            pc.binom_trials_var = Some((*arg).to_string());
                        }
                    }
                    FmmGlmFamily::Binomial
                }
                Some("poisson") | Some("pois") => FmmGlmFamily::Poisson,
                Some("nbinomial") | Some("nb") | Some("nbin") => {
                    if let Some(arg) = parts.get(1) {
                        pc.nb_const_disp = arg.to_ascii_lowercase().starts_with('c');
                    }
                    FmmGlmFamily::NBinomial
                }
                Some("exponential") | Some("exp") => FmmGlmFamily::Exponential,
                Some("gamma") | Some("gam") => FmmGlmFamily::Gamma,
                Some("lognormal") | Some("lnormal") => FmmGlmFamily::Lognormal,
                Some("loglogistic") | Some("llogistic") => FmmGlmFamily::Loglogistic,
                Some("weibull") | Some("weib") => FmmGlmFamily::Weibull,
                other => return Err(rc_err(198, format!("invalid family({other:?})"))),
            };
            pc.glm_family = Some(fam);
        } else if let Some(inner) = parse_paren_option(&tok, &["dispersion", "disp"]) {
            let dlow = inner.trim().to_ascii_lowercase();
            pc.nb_const_disp = dlow.starts_with('c');
        } else if let Some(inner) = parse_paren_option(&tok, &["baseoutcome", "base"]) {
            pc.baseoutcome = inner.trim().parse::<f64>().ok();
        } else if let Some(inner) = parse_paren_option(&tok, &["value", "val"]) {
            let v: f64 = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid value({inner})")))?;
            if (v - v.round()).abs() > 1e-12 {
                return Err(rc_err(198, "pointmass value() must be an integer"));
            }
            pc.pointmass_val = v.round() as i64;
        } else if let Some(inner) = parse_paren_option(&tok, &["distribution", "dist"]) {
            pc.st_dist = Some(match inner.trim().to_ascii_lowercase().as_str() {
                "exponential" | "exp" => FmmSurvivalDist::Exponential,
                "weibull" | "weib" => FmmSurvivalDist::Weibull,
                "gamma" | "gam" => FmmSurvivalDist::Gamma,
                "loglogistic" | "llogistic" => FmmSurvivalDist::Loglogistic,
                "lognormal" | "lnormal" => FmmSurvivalDist::Lognormal,
                other => return Err(rc_err(198, format!("invalid distribution({other})"))),
            });
        } else if let Some(inner) = parse_paren_option(&tok, &["ll"]) {
            let t = inner.trim();
            if let Ok(v) = t.parse::<f64>() {
                pc.ll_const = Some(v);
            } else {
                pc.ll_var = Some(t.to_string());
            }
        } else if let Some(inner) = parse_paren_option(&tok, &["ul"]) {
            let t = inner.trim();
            if let Ok(v) = t.parse::<f64>() {
                pc.ul_const = Some(v);
            } else {
                pc.ul_var = Some(t.to_string());
            }
        } else {
            return Err(rc_err(198, format!("option {tok} not allowed in fmm: {model}")));
        }
    }

    Ok(pc)
}

fn collect_base_vars(tok: &str, ds: &Dataset, out: &mut Vec<String>) {
    for part in tok.split(&['#'][..]).filter(|s| !s.is_empty()) {
        let p = part.trim();
        let base = if let Some((_, rhs)) = p.rsplit_once('.') {
            rhs.trim()
        } else {
            p
        };
        if ds.variable_index(base).is_some() && !out.iter().any(|x| x.eq_ignore_ascii_case(base)) {
            out.push(base.to_string());
        }
    }
}

fn eval_design_matrix(
    ds: &Dataset,
    terms: &[DesignTerm],
    est_rows: &[usize],
    has_cons: bool,
) -> Result<Vec<Vec<f64>>, String> {
    let mut mat = Vec::with_capacity(est_rows.len());
    let k = terms.len() + if has_cons { 1 } else { 0 };
    for &r in est_rows {
        let row = &ds.rows[r];
        let mut vals = Vec::with_capacity(k);
        for t in terms {
            vals.push(t.eval(row).unwrap_or(0.0));
        }
        if has_cons {
            vals.push(1.0);
        }
        mat.push(vals);
    }
    Ok(mat)
}

fn resolve_bound_vec(
    ds: &Dataset,
    est_rows: &[usize],
    c_val: Option<f64>,
    v_name: Option<&str>,
    auto: bool,
    y_vec: &[f64],
    is_lower: bool,
) -> Result<Vec<Option<f64>>, String> {
    if let Some(c) = c_val {
        return Ok(vec![Some(c); est_rows.len()]);
    }
    if let Some(vn) = v_name {
        let col = ds.column_index(vn)?;
        return Ok(est_rows.iter().map(|&r| ds.rows[r][col].as_number()).collect());
    }
    if auto {
        let b = if is_lower {
            y_vec.iter().cloned().fold(f64::INFINITY, f64::min)
        } else {
            y_vec.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        };
        return Ok(vec![Some(b); est_rows.len()]);
    }
    Ok(vec![None; est_rows.len()])
}

fn sorted_unique(vals: &[f64]) -> Vec<f64> {
    let mut out = vals.to_vec();
    out.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    out.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    out
}

fn cell_to_group_key(c: &Cell) -> String {
    match c {
        Cell::Number(v) => format!("{v}"),
        Cell::String(s) => s.clone(),
        _ => String::new(),
    }
}

/// Build coefficient maps and synced `FittedRegression` state for a fitted `FmmResult`
/// (shared between `store_fmm_results` and `.ster` deserialization).
pub(super) fn build_fmm_postest_state(
    res: &FmmResult,
    e_res: &HashMap<String, Cell>,
) -> (HashMap<String, f64>, HashMap<String, f64>, FittedRegression) {
    let k = res.b.len();
    let mut b_map = HashMap::new();
    let mut se_map = HashMap::new();
    let mut term_names = Vec::with_capacity(k);
    let mut ses = Vec::with_capacity(k);
    for (j, pm) in res.params.iter().enumerate() {
        let se = res
            .vcov
            .get(j)
            .and_then(|r| r.get(j))
            .copied()
            .unwrap_or(0.0)
            .max(0.0)
            .sqrt();
        ses.push(se);
        term_names.push(pm.legend.clone());
        b_map.insert(pm.legend.clone(), res.b[j]);
        se_map.insert(pm.legend.clone(), se);
        let bn_leg = pm
            .legend
            .replace(&format!("1.{}", res.lclabel), &format!("1bn.{}", res.lclabel));
        if bn_leg != pm.legend {
            b_map.insert(bn_leg.clone(), res.b[j]);
            se_map.insert(bn_leg, se);
        }
    }
    let reg = FittedRegression {
        kind: ModelKind::Mlogit,
        depvar_col: 0,
        depvar_name: res.depvar_summary.clone(),
        term_names,
        terms: Vec::new(),
        coefs: res.b.clone(),
        ses,
        vcov: res.vcov.clone(),
        noconstant: true,
        sample_mask: res.sample_mask.clone(),
        n_obs: res.n_obs_eff.round() as usize,
        df_m: res.rank,
        df_r: 0,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: Some(res.ll),
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: res.rank,
        vce: res.vce_mode.clone(),
        n_clust: res.n_clust,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: e_res.clone(),
    };
    (b_map, se_map, reg)
}

fn scan_term_var_roles(
    term: &DesignTerm,
    col: usize,
    has_cont: &mut bool,
    has_ind: &mut bool,
    ind_lvls: &mut Vec<f64>,
) {
    match term {
        DesignTerm::Continuous(c) => {
            if *c == col {
                *has_cont = true;
            }
        }
        DesignTerm::Indicator { col: c, level } => {
            if *c == col {
                *has_ind = true;
                ind_lvls.push(*level);
            }
        }
        DesignTerm::Product(parts) => {
            for p in parts {
                scan_term_var_roles(p, col, has_cont, has_ind, ind_lvls);
            }
        }
    }
}

fn parse_margins_numlist(raw: &str) -> Result<Vec<f64>, String> {
    let mut vals = Vec::new();
    for tok in raw.split_whitespace() {
        if let Some(lp) = tok.find('(') {
            let Some(rp) = tok[lp..].find(')') else {
                return Err(rc_err(198, format!("invalid numlist '{raw}' in at()")));
            };
            let start: f64 = tok[..lp]
                .parse()
                .map_err(|_| rc_err(198, format!("invalid numlist '{raw}' in at()")))?;
            let step: f64 = tok[lp + 1..lp + rp]
                .parse()
                .map_err(|_| rc_err(198, format!("invalid numlist '{raw}' in at()")))?;
            let end: f64 = tok[lp + rp + 1..]
                .parse()
                .map_err(|_| rc_err(198, format!("invalid numlist '{raw}' in at()")))?;
            if step == 0.0 || !start.is_finite() || !step.is_finite() || !end.is_finite() {
                return Err(rc_err(198, format!("invalid numlist '{raw}' in at()")));
            }
            let mut cur = start;
            let eps = step.abs() * 1e-9;
            for _ in 0..10000 {
                if (step > 0.0 && cur > end + eps) || (step < 0.0 && cur < end - eps) {
                    break;
                }
                vals.push(cur);
                cur += step;
            }
        } else {
            let v: f64 = tok
                .parse()
                .map_err(|_| rc_err(198, format!("invalid value '{tok}' in at()")))?;
            vals.push(v);
        }
    }
    if vals.is_empty() {
        return Err(rc_err(198, format!("empty numlist in at({raw})")));
    }
    Ok(vals)
}

fn parse_margins_at_spec(inner: &str) -> Result<Vec<(String, Vec<f64>)>, String> {
    let mut bindings = Vec::new();
    let bytes = inner.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let v_start = i;
        while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'=' {
            i += 1;
        }
        let vname = inner[v_start..i].trim().to_string();
        if vname.is_empty() || vname.starts_with('(') {
            return Err(rc_err(198, format!("unsupported at() specification '{inner}'")));
        }
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() || bytes[i] != b'=' {
            return Err(rc_err(198, format!("unsupported at() specification '{inner}'")));
        }
        i += 1;
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        let vals = if i < bytes.len() && bytes[i] == b'(' {
            let mut depth = 0usize;
            let l_start = i + 1;
            let mut end_idx = None;
            while i < bytes.len() {
                if bytes[i] == b'(' {
                    depth += 1;
                } else if bytes[i] == b')' {
                    depth -= 1;
                    if depth == 0 {
                        end_idx = Some(i);
                        i += 1;
                        break;
                    }
                }
                i += 1;
            }
            let Some(ei) = end_idx else {
                return Err(rc_err(198, format!("unmatched '(' in at({inner})")));
            };
            parse_margins_numlist(&inner[l_start..ei])?
        } else {
            let n_start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            let tok = inner[n_start..i].trim();
            let v: f64 = tok
                .parse()
                .map_err(|_| rc_err(198, format!("invalid value '{tok}' in at({inner})")))?;
            vec![v]
        };
        bindings.push((vname, vals));
    }
    if bindings.is_empty() {
        return Err(rc_err(198, "at() cannot be empty"));
    }
    Ok(bindings)
}

fn eval_term_override(
    term: &DesignTerm,
    row: &[Cell],
    fixed_ov: &[(usize, f64)],
    dv_ov: Option<(usize, (f64, bool))>,
) -> Option<f64> {
    let val_for = |c: usize| -> Option<f64> {
        let mut v = if let Some((_, av)) = fixed_ov.iter().rev().find(|&&(fc, _)| fc == c) {
            Some(*av)
        } else {
            row.get(c).and_then(Cell::as_number)
        }?;
        if let Some((dc, (dv, is_abs))) = dv_ov {
            if c == dc {
                if is_abs {
                    v = dv;
                } else {
                    v += dv;
                }
            }
        }
        Some(v)
    };
    match term {
        DesignTerm::Continuous(c) => val_for(*c),
        DesignTerm::Indicator { col: c, level } => {
            let v = val_for(*c)?;
            Some(if (v - *level).abs() < 1e-12 { 1.0 } else { 0.0 })
        }
        DesignTerm::Product(parts) => {
            let mut prod = 1.0;
            for p in parts {
                prod *= eval_term_override(p, row, fixed_ov, dv_ov)?;
            }
            Some(prod)
        }
    }
}

/// Split an algebraic expression side on top-level `+`/`-`, ignoring signs inside `[...]`
/// brackets and exponent markers like `1e-3`.
fn split_linear_terms(side: &str) -> Vec<(f64, String)> {
    let mut terms = Vec::new();
    let bytes = side.as_bytes();
    let mut i = 0usize;
    let mut sign = 1.0_f64;
    let mut start = 0usize;
    let mut depth = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        match b {
            b'[' => depth += 1,
            b']' => depth = depth.saturating_sub(1),
            b'+' | b'-' if depth == 0 => {
                let prev_non_ws = side[..i].trim_end().as_bytes().last().copied();
                let is_exp = matches!(prev_non_ws, Some(b'e' | b'E'))
                    && side[..i]
                        .trim_end()
                        .as_bytes()
                        .iter()
                        .rev()
                        .nth(1)
                        .is_some_and(|c| c.is_ascii_digit() || *c == b'.');
                if !is_exp {
                    let seg = side[start..i].trim();
                    if !seg.is_empty() {
                        terms.push((sign, seg.to_string()));
                    }
                    sign = if b == b'-' { -1.0 } else { 1.0 };
                    start = i + 1;
                }
            }
            _ => {}
        }
        i += 1;
    }
    let tail = side[start..].trim();
    if !tail.is_empty() {
        terms.push((sign, tail.to_string()));
    }
    terms
}

/// Parse a simple linear constraint string like `[y]1.MyClass#c.x1 = [y]2.MyClass#c.x1`,
/// `_b[eq:term1] - _b[eq:term2] = 0`, or `_b[/var(e.y)#1.Class] = 1.5` into `(a, rhs)`.
fn parse_fmm_constraint(cstr: &str, params: &[FmmParamMeta]) -> Result<(Vec<f64>, f64), String> {
    let (lhs, rhs) = cstr
        .split_once('=')
        .ok_or_else(|| format!("invalid constraint '{cstr}'"))?;
    let mut a = vec![0.0; params.len()];
    let mut rhs_val = 0.0;

    let norm = |s: &str| -> Vec<String> {
        let mut ps: Vec<String> = s
            .split('#')
            .map(|p| {
                let pl = p.trim().to_ascii_lowercase();
                let pl = pl.strip_prefix("c.").unwrap_or(&pl);
                if let Some((op, var)) = pl.split_once('.') {
                    let base = op
                        .strip_suffix("bn")
                        .or_else(|| op.strip_suffix('b'))
                        .unwrap_or(op);
                    if !base.is_empty() && base.bytes().all(|c| c.is_ascii_digit() || c == b'-') {
                        return format!("{base}.{var}");
                    }
                }
                pl.to_string()
            })
            .collect();
        ps.sort();
        ps
    };

    let find_idx = |raw: &str| -> Option<usize> {
        let rt = raw.trim();
        let t = rt
            .strip_prefix("_b[")
            .and_then(|s| s.strip_suffix(']'))
            .unwrap_or(rt)
            .trim();
        // Direct legend match first (handles exact coeflegend strings including `/eq#k.Class`)
        if let Some(pos) = params.iter().position(|pm| pm.legend.eq_ignore_ascii_case(t)) {
            return Some(pos);
        }
        let (eq, term) = if let Some(rest) = t.strip_prefix('[') {
            let (e, tr) = rest.split_once(']')?;
            (e.trim(), tr.trim())
        } else if let Some((e, tr)) = t.split_once(':') {
            (e.trim(), tr.trim())
        } else if t.starts_with('/') {
            if let Some((e, tr)) = t.split_once('#') {
                (e.trim(), tr.trim())
            } else {
                ("", t)
            }
        } else {
            ("", t)
        };
        let target = norm(term);
        params.iter().position(|pm| {
            (eq.is_empty() || pm.eq.eq_ignore_ascii_case(eq)) && norm(&pm.col) == target
        })
    };

    let parse_side = |side: &str, sign: f64, a_out: &mut [f64], r_out: &mut f64| -> Result<(), String> {
        for (s_mult, body) in split_linear_terms(side) {
            let bt = body.trim();
            if let Ok(num) = bt.parse::<f64>() {
                *r_out -= sign * s_mult * num;
            } else if let Some((cf_s, nm)) = bt.split_once('*') {
                let cf = cf_s
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| format!("invalid coefficient '{cf_s}' in constraint '{cstr}'"))?;
                let idx = find_idx(nm)
                    .ok_or_else(|| format!("unknown parameter '{}' in constraint '{cstr}'", nm.trim()))?;
                a_out[idx] += sign * s_mult * cf;
            } else {
                let idx = find_idx(bt)
                    .ok_or_else(|| format!("unknown parameter '{bt}' in constraint '{cstr}'"))?;
                a_out[idx] += sign * s_mult;
            }
        }
        Ok(())
    };

    parse_side(lhs, 1.0, &mut a, &mut rhs_val)?;
    parse_side(rhs, -1.0, &mut a, &mut rhs_val)?;
    if a.iter().any(|&v| v.abs() > 1e-12) {
        Ok((a, rhs_val))
    } else {
        Err(format!("no parameters found in constraint '{cstr}'"))
    }
}
