use super::estimate_cmd::substitute_coef_refs;
use super::*;
use crate::mi::rubin::{mi_wald_test, rubin_full, SterEst, SterFile};
use crate::output::println;

fn resolve_ster_path(cwd: &std::path::Path, raw: &str) -> std::path::PathBuf {
    let cleaned = raw.trim().trim_matches('"').trim_matches('\'');
    let p = std::path::PathBuf::from(cleaned);
    let p = if p.is_absolute() { p } else { cwd.join(p) };
    if p.extension().is_none() {
        p.with_extension("ster")
    } else {
        p
    }
}

fn parse_optional_type_and_name(raw: &str) -> Result<(VariableType, String), String> {
    let toks: Vec<&str> = raw.split_whitespace().collect();
    match toks.len() {
        0 => Err(rc_err(198, "new variable name required")),
        1 => Ok((VariableType::Double, toks[0].to_string())),
        2 => {
            let t = match toks[0].to_ascii_lowercase().as_str() {
                "double" => VariableType::Double,
                "float" => VariableType::Float,
                "long" => VariableType::Long,
                "int" => VariableType::Int,
                "byte" => VariableType::Byte,
                _ => {
                    return Err(rc_err(
                        198,
                        format!("invalid new variable specification: {raw}"),
                    ));
                }
            };
            Ok((t, toks[1].to_string()))
        }
        _ => Err(rc_err(
            198,
            format!("invalid new variable specification: {raw}"),
        )),
    }
}

fn validate_new_predict_vars(ds: &Dataset, names: &[&str]) -> Result<(), String> {
    let mut seen: std::collections::HashSet<&str> = std::collections::HashSet::new();
    for &name in names {
        if name.is_empty() {
            return Err(rc_err(198, "new variable name required"));
        }
        if is_mi_system_var(name) {
            return Err(rc_err(
                198,
                format!("variable {name} cannot be an MI system variable"),
            ));
        }
        if !seen.insert(name) || ds.variable_index(name).is_some() {
            return Err(rc_err(110, format!("variable {name} already defined")));
        }
    }
    Ok(())
}

fn filter_ster_ests(
    ster: &SterFile,
    imp_list: Option<&[usize]>,
    est_list: Option<&[usize]>,
    nimp_opt: Option<usize>,
) -> Result<Vec<SterEst>, String> {
    let n_opts = usize::from(imp_list.is_some())
        + usize::from(est_list.is_some())
        + usize::from(nimp_opt.is_some());
    if n_opts > 1 {
        return Err(rc_err(
            198,
            "only one of imputations(), nimputations(), or estimations() may be specified",
        ));
    }
    let chosen: Vec<SterEst> = if let Some(imps) = imp_list {
        ster.ests
            .iter()
            .filter(|e| e.rc == 0 && imps.contains(&e.m_id))
            .cloned()
            .collect()
    } else if let Some(elist) = est_list {
        elist
            .iter()
            .filter_map(|&idx| ster.ests.get(idx.saturating_sub(1)))
            .filter(|e| e.rc == 0)
            .cloned()
            .collect()
    } else if let Some(ni) = nimp_opt {
        ster.ests
            .iter()
            .filter(|e| e.rc == 0)
            .take(ni)
            .cloned()
            .collect()
    } else {
        ster.ests.iter().filter(|e| e.rc == 0).cloned().collect()
    };
    if chosen.len() < 2 {
        return Err(rc_err(
            198,
            "mi predict requires at least 2 valid imputations",
        ));
    }
    Ok(chosen)
}

enum ResolvedEq {
    BaseZero,
    Active {
        param_offset: usize,
        cons_idx: Option<usize>,
    },
}

fn mlogit_non_base_eqs(est: &SterEst) -> Vec<&str> {
    let mut out = Vec::new();
    for n in &est.param_names {
        if let Some((e, _)) = n.split_once(':') {
            if !out.contains(&e) {
                out.push(e);
            }
        }
    }
    out
}

fn resolve_eq(est: &SterEst, depvar: &str, eq_opt: Option<&str>) -> Result<ResolvedEq, String> {
    if est.kind_name == "mlogit" {
        let eq_list = mlogit_non_base_eqs(est);
        let k_per_eq = est.terms.len() + usize::from(!est.noconstant);
        let resolve_active_name = |eq_name: &str| -> Option<ResolvedEq> {
            let pos = eq_list.iter().position(|&e| e == eq_name)?;
            let cons_idx = if !est.noconstant {
                let target = format!("{eq_name}:_cons");
                est.param_names.iter().position(|n| n == &target)
            } else {
                None
            };
            Some(ResolvedEq::Active {
                param_offset: pos * k_per_eq,
                cons_idx,
            })
        };
        let Some(raw) = eq_opt.map(str::trim).filter(|s| !s.is_empty()) else {
            return Ok(eq_list
                .first()
                .and_then(|&e| resolve_active_name(e))
                .unwrap_or(ResolvedEq::BaseZero));
        };
        if let Some(num_str) = raw.strip_prefix('#') {
            let num = num_str
                .parse::<usize>()
                .map_err(|_| rc_err(303, format!("equation {raw} not found")))?;
            if num == 0 {
                return Err(rc_err(303, format!("equation {raw} not found")));
            }
            if !est.categories.is_empty() {
                let Some(&cat) = est.categories.get(num - 1) else {
                    return Err(rc_err(303, format!("equation {raw} not found")));
                };
                if est
                    .base_outcome
                    .is_some_and(|base| (cat - base).abs() < 1e-9)
                {
                    return Ok(ResolvedEq::BaseZero);
                }
                if let Some(&eq_name) = eq_list.iter().find(|&&e| {
                    e.parse::<f64>()
                        .ok()
                        .is_some_and(|v| (v - cat).abs() < 1e-9)
                }) {
                    return Ok(resolve_active_name(eq_name).unwrap());
                }
                return Err(rc_err(303, format!("equation {raw} not found")));
            }
            let Some(&eq_name) = eq_list.get(num - 1) else {
                return Err(rc_err(303, format!("equation {raw} not found")));
            };
            return Ok(resolve_active_name(eq_name).unwrap());
        }
        if let Some(base) = est.base_outcome {
            if raw
                .parse::<f64>()
                .ok()
                .is_some_and(|v| (v - base).abs() < 1e-9)
            {
                return Ok(ResolvedEq::BaseZero);
            }
        }
        if let Some(&eq_name) = eq_list.iter().find(|&&e| {
            e.eq_ignore_ascii_case(raw)
                || match (e.parse::<f64>().ok(), raw.parse::<f64>().ok()) {
                    (Some(a), Some(b)) => (a - b).abs() < 1e-9,
                    _ => false,
                }
        }) {
            return Ok(resolve_active_name(eq_name).unwrap());
        }
        return Err(rc_err(303, format!("equation {raw} not found")));
    }

    if let Some(raw) = eq_opt.map(str::trim).filter(|s| !s.is_empty()) {
        let ok_eq = raw == "#1"
            || (!depvar.is_empty() && raw.eq_ignore_ascii_case(depvar))
            || (!est.kind_name.is_empty() && raw.eq_ignore_ascii_case(&est.kind_name))
            || est
                .param_names
                .iter()
                .any(|n| n.split_once(':').is_some_and(|(e, _)| e.eq_ignore_ascii_case(raw)));
        if !ok_eq {
            return Err(rc_err(303, format!("equation {raw} not found")));
        }
    }
    let cons_idx = if est.noconstant
        || matches!(
            est.kind_name.as_str(),
            "ologit" | "oprobit" | "stcox" | "clogit"
        ) {
        None
    } else {
        let idx = est.terms.len();
        match est.param_names.get(idx) {
            Some(nm) if nm == "_cons" || nm.ends_with(":_cons") => Some(idx),
            _ => None,
        }
    };
    Ok(ResolvedEq::Active {
        param_offset: 0,
        cons_idx,
    })
}

fn collect_term_cols(term: &crate::regression::DesignTerm, out: &mut Vec<usize>) {
    match term {
        crate::regression::DesignTerm::Continuous(c)
        | crate::regression::DesignTerm::Indicator { col: c, .. } => {
            if !out.contains(c) {
                out.push(*c);
            }
        }
        crate::regression::DesignTerm::Product(parts) => {
            for p in parts {
                collect_term_cols(p, out);
            }
        }
    }
}

fn remap_design_term(
    term: &crate::regression::DesignTerm,
    col_map: &HashMap<usize, usize>,
) -> crate::regression::DesignTerm {
    match term {
        crate::regression::DesignTerm::Continuous(c) => {
            crate::regression::DesignTerm::Continuous(*col_map.get(c).unwrap_or(c))
        }
        crate::regression::DesignTerm::Indicator { col, level } => {
            crate::regression::DesignTerm::Indicator {
                col: *col_map.get(col).unwrap_or(col),
                level: *level,
            }
        }
        crate::regression::DesignTerm::Product(parts) => crate::regression::DesignTerm::Product(
            parts.iter().map(|p| remap_design_term(p, col_map)).collect(),
        ),
    }
}

fn resolve_ster_est_for_dataset(
    est: &SterEst,
    comp: &Dataset,
    require_offset: bool,
) -> Result<SterEst, String> {
    if est.var_names.is_empty() {
        return Ok(est.clone());
    }
    let mut old_cols = Vec::new();
    for term in &est.terms {
        collect_term_cols(term, &mut old_cols);
    }
    let mut col_map = HashMap::with_capacity(old_cols.len());
    for old_c in old_cols {
        let Some(vname) = est.var_names.get(old_c) else {
            return Err(rc_err(
                111,
                format!("variable at column {old_c} not found in saved estimation metadata"),
            ));
        };
        let Some(new_c) = comp.variable_index(vname) else {
            return Err(rc_err(111, format!("variable {vname} not found")));
        };
        col_map.insert(old_c, new_c);
    }
    let mut mapped = est.clone();
    mapped.terms = est
        .terms
        .iter()
        .map(|t| remap_design_term(t, &col_map))
        .collect();
    mapped.missing_offset_var = None;
    if let Some(oc) = est.offset_col {
        if let Some(vname) = est.var_names.get(oc) {
            if let Some(new_c) = comp.variable_index(vname) {
                mapped.offset_col = Some(new_c);
            } else if require_offset {
                return Err(rc_err(111, format!("variable {vname} not found")));
            } else {
                mapped.offset_col = None;
                mapped.missing_offset_var = Some(vname.clone());
            }
        } else if require_offset {
            return Err(rc_err(
                111,
                format!("variable at column {oc} not found in saved estimation metadata"),
            ));
        } else {
            mapped.offset_col = None;
            mapped.missing_offset_var = Some(format!("column {oc}"));
        }
    }
    Ok(mapped)
}

fn normalize_mi_test_token(raw: &str) -> String {
    let t = raw.trim();
    if let Some(rest) = t.strip_prefix('[') {
        if let Some((eq, var)) = rest.split_once(']') {
            let eq = eq.trim();
            let var = var.trim();
            if !eq.is_empty() && !var.is_empty() {
                return format!("{eq}:{var}");
            }
        }
    }
    t.to_string()
}

fn is_base_factor_part(part: &str) -> bool {
    let Some((lvl, _)) = part.split_once('.') else {
        return false;
    };
    let lvl_clean = lvl.strip_prefix('o').unwrap_or(lvl);
    lvl_clean.ends_with('b')
        && lvl_clean.len() > 1
        && lvl_clean[..lvl_clean.len() - 1]
            .chars()
            .all(|c| c.is_ascii_digit())
}

fn strip_factor_prefix(tok: &str) -> Option<&str> {
    if let Some(v) = tok.strip_prefix("i.").or_else(|| tok.strip_prefix("I.")) {
        return Some(v);
    }
    if let Some(rest) = tok.strip_prefix("ib").or_else(|| tok.strip_prefix("IB")) {
        if let Some((_, v)) = rest.split_once('.') {
            return Some(v);
        }
    }
    None
}

fn factor_part_matches(want_part: &str, col_part: &str) -> bool {
    if let Some(vname) = strip_factor_prefix(want_part) {
        col_part
            .rsplit_once('.')
            .is_some_and(|(_, cv)| cv == vname)
    } else if let Some(vname) = want_part.strip_prefix("c.").or_else(|| want_part.strip_prefix("C."))
    {
        col_part.strip_prefix("c.").unwrap_or(col_part) == vname
    } else {
        want_part == col_part
    }
}

fn expand_mi_test_token(col_names: &[String], norm_tv: &str) -> Vec<usize> {
    if let Some(pos) = col_names.iter().position(|n| n == norm_tv) {
        return vec![pos];
    }
    let (req_eq, pat) = match norm_tv.split_once(':') {
        Some((eq, p)) => (Some(eq), p),
        None => (None, norm_tv),
    };
    let is_interact = pat.contains('#');
    let is_factor = strip_factor_prefix(pat).is_some();

    let mut non_base = Vec::new();
    let mut base_only = Vec::new();
    for (pos, full) in col_names.iter().enumerate() {
        let (col_eq, col_bare) = match full.split_once(':') {
            Some((eq, b)) => (Some(eq), b),
            None => (None, full.as_str()),
        };
        if let Some(eq) = req_eq {
            if col_eq != Some(eq) {
                continue;
            }
        }
        if is_interact {
            let wparts: Vec<&str> = pat.split('#').collect();
            let bparts: Vec<&str> = col_bare.split('#').collect();
            if wparts.len() != bparts.len() {
                continue;
            }
            let mut used = vec![false; bparts.len()];
            let all_ok = wparts.iter().all(|w| {
                if let Some(bi) = bparts
                    .iter()
                    .enumerate()
                    .position(|(idx, b)| !used[idx] && factor_part_matches(w, b))
                {
                    used[bi] = true;
                    true
                } else {
                    false
                }
            });
            if all_ok {
                if bparts.iter().any(|b| is_base_factor_part(b)) {
                    base_only.push(pos);
                } else {
                    non_base.push(pos);
                }
            }
        } else if is_factor {
            if !col_bare.contains('#') && factor_part_matches(pat, col_bare) {
                if is_base_factor_part(col_bare) {
                    base_only.push(pos);
                } else {
                    non_base.push(pos);
                }
            }
        } else if req_eq.is_none() && col_bare == pat {
            non_base.push(pos);
        }
    }
    if !non_base.is_empty() {
        non_base
    } else {
        base_only
    }
}

fn eval_offset_val(est: &SterEst, row: &[Cell], nooffset: bool) -> Result<Option<f64>, String> {
    if nooffset {
        return Ok(Some(0.0));
    }
    if let Some(ref vname) = est.missing_offset_var {
        return Err(rc_err(111, format!("variable {vname} not found")));
    }
    let Some(ocol) = est.offset_col else {
        return Ok(Some(0.0));
    };
    let Some(ov) = row.get(ocol).and_then(Cell::as_number) else {
        return Ok(None);
    };
    if est.offset_is_log {
        if ov <= 0.0 {
            Ok(None)
        } else {
            Ok(Some(ov.ln()))
        }
    } else {
        Ok(Some(ov))
    }
}

fn eval_linear_pred_with_b(
    est: &SterEst,
    depvar: &str,
    row: &[Cell],
    b: &[f64],
    eq_opt: Option<&str>,
    nooffset: bool,
) -> Result<Option<f64>, String> {
    let ResolvedEq::Active {
        param_offset,
        cons_idx,
    } = resolve_eq(est, depvar, eq_opt)?
    else {
        return Ok(Some(0.0));
    };
    let Some(mut xb) = eval_offset_val(est, row, nooffset)? else {
        return Ok(None);
    };
    for (j, term) in est.terms.iter().enumerate() {
        let (Some(xv), Some(&bv)) = (term.eval(row), b.get(param_offset + j)) else {
            return Ok(None);
        };
        xb += xv * bv;
    }
    if let Some(c_idx) = cons_idx {
        if let Some(&cb) = b.get(c_idx) {
            xb += cb;
        }
    }
    Ok(Some(xb))
}

fn eval_linear_var_eq(
    est: &SterEst,
    depvar: &str,
    row: &[Cell],
    eq_opt: Option<&str>,
) -> Result<Option<f64>, String> {
    let ResolvedEq::Active {
        param_offset,
        cons_idx,
    } = resolve_eq(est, depvar, eq_opt)?
    else {
        return Ok(Some(0.0));
    };
    let mut x_idx: Vec<(f64, usize)> = Vec::with_capacity(est.terms.len() + 1);
    for (j, term) in est.terms.iter().enumerate() {
        let p_i = param_offset + j;
        if p_i < est.vcov.len() {
            let Some(xv) = term.eval(row) else {
                return Ok(None);
            };
            x_idx.push((xv, p_i));
        }
    }
    if let Some(c_i) = cons_idx {
        if c_i < est.vcov.len() {
            x_idx.push((1.0, c_i));
        }
    }
    let mut v = 0.0;
    for &(xi, pi) in &x_idx {
        for &(xj, pj) in &x_idx {
            let Some(cov) = est.vcov.get(pi).and_then(|r| r.get(pj)).copied() else {
                return Ok(None);
            };
            v += xi * cov * xj;
        }
    }
    Ok(Some(v.max(0.0)))
}

fn link_from_xb(kind: &str, xb: f64) -> Option<f64> {
    match kind {
        "logit" | "clogit" => Some(1.0 / (1.0 + (-xb).exp())),
        "probit" => Some(crate::regression::normal_cdf(xb)),
        "cloglog" => Some(1.0 - (-xb.clamp(-30.0, 10.0).exp()).exp()),
        "poisson" | "nbreg" | "stcox" => Some(xb.exp()),
        "regress" | "areg" | "rreg" | "qreg" | "ivregress" | "mixed" => Some(xb),
        _ => None,
    }
}

fn resolve_outcome_code(est: &SterEst, outcome_opt: Option<&str>) -> Result<f64, String> {
    let cats: Vec<f64> = if !est.categories.is_empty() {
        est.categories.clone()
    } else {
        let mut out = Vec::new();
        if let Some(b) = est.base_outcome {
            out.push(b);
        }
        for eq in mlogit_non_base_eqs(est) {
            if let Ok(v) = eq.parse::<f64>() {
                if !out.iter().any(|&x| (x - v).abs() < 1e-9) {
                    out.push(v);
                }
            }
        }
        out.sort_by(|a, b| a.total_cmp(b));
        out
    };
    let Some(raw) = outcome_opt.map(str::trim).filter(|s| !s.is_empty()) else {
        return cats
            .first()
            .copied()
            .or(est.base_outcome)
            .ok_or_else(|| rc_err(303, "outcome not found"));
    };
    if let Some(num_str) = raw.strip_prefix('#') {
        let num = num_str
            .parse::<usize>()
            .map_err(|_| rc_err(303, format!("outcome {raw} not found")))?;
        if num == 0 {
            return Err(rc_err(303, format!("outcome {raw} not found")));
        }
        return cats
            .get(num - 1)
            .copied()
            .ok_or_else(|| rc_err(303, format!("outcome {raw} not found")));
    }
    let val = raw
        .parse::<f64>()
        .map_err(|_| rc_err(303, format!("outcome {raw} not found")))?;
    if cats.iter().any(|&c| (c - val).abs() < 1e-9) {
        Ok(val)
    } else {
        Err(rc_err(303, format!("outcome {raw} not found")))
    }
}

fn eval_predict_call(
    est: &SterEst,
    depvar: &str,
    row: &[Cell],
    b: &[f64],
    arg_raw: &str,
    nooffset: bool,
    xb_override: Option<f64>,
) -> Result<Option<f64>, String> {
    let trimmed = arg_raw.trim();
    let norm = trimmed.replace(',', " ");
    let mut eq_opt: Option<String> = None;
    let mut outcome_opt: Option<String> = None;
    let mut local_nooffset = false;
    let mut stat_tok = String::new();
    for tok in split_option_tokens(&norm) {
        if let Some(inner) = parse_paren_option(&tok, &["equation", "eq"]) {
            eq_opt = Some(strip_quotes(inner.trim()).to_string());
        } else if let Some(inner) = parse_paren_option(&tok, &["outcome", "o"]) {
            outcome_opt = Some(strip_quotes(inner.trim()).to_string());
        } else if tok.eq_ignore_ascii_case("nooffset") {
            local_nooffset = true;
        } else if stat_tok.is_empty() {
            stat_tok = tok.to_ascii_lowercase();
        } else {
            return Err(rc_err(
                198,
                format!("mi predictnl: unsupported predict({arg_raw})"),
            ));
        }
    }
    let eff_nooffset = nooffset || local_nooffset;

    if stat_tok == "xb" {
        return if let Some(v) = xb_override {
            Ok(Some(v))
        } else {
            eval_linear_pred_with_b(est, depvar, row, b, eq_opt.as_deref(), eff_nooffset)
        };
    }

    if stat_tok.is_empty() || matches!(stat_tok.as_str(), "pr" | "p" | "mu" | "mean" | "n" | "ir" | "hr") {
        if est.kind_name == "mlogit" {
            let eq_list = mlogit_non_base_eqs(est);
            let base = est
                .base_outcome
                .or_else(|| est.categories.first().copied())
                .unwrap_or(0.0);
            let tc = resolve_outcome_code(est, outcome_opt.as_deref())?;
            let mut max_e = 0.0_f64;
            let mut etas: Vec<(&str, f64)> = Vec::with_capacity(eq_list.len());
            for eq in &eq_list {
                let Some(ev) =
                    eval_linear_pred_with_b(est, depvar, row, b, Some(eq), eff_nooffset)?
                else {
                    return Ok(None);
                };
                if ev > max_e {
                    max_e = ev;
                }
                etas.push((eq, ev));
            }
            let base_ex = (-max_e).exp();
            let sum_ex = base_ex + etas.iter().map(|(_, e)| (e - max_e).exp()).sum::<f64>();
            if (tc - base).abs() < 1e-9 {
                return Ok(Some(base_ex / sum_ex));
            }
            for (eq, e) in etas {
                if eq.parse::<f64>().ok().is_some_and(|v| (v - tc).abs() < 1e-9) {
                    return Ok(Some((e - max_e).exp() / sum_ex));
                }
            }
            return Ok(None);
        }
        if matches!(est.kind_name.as_str(), "ologit" | "oprobit") {
            let xb_opt = if let Some(v) = xb_override {
                Some(v)
            } else {
                eval_linear_pred_with_b(est, depvar, row, b, eq_opt.as_deref(), eff_nooffset)?
            };
            let Some(xb) = xb_opt else {
                return Ok(None);
            };
            let p_x = est.terms.len();
            let cats = &est.categories;
            if cats.len() < 2 || b.len() < p_x + cats.len() - 1 {
                return Ok(None);
            }
            let tc = resolve_outcome_code(est, outcome_opt.as_deref())?;
            let Some(pos) = cats.iter().position(|&c| (c - tc).abs() < 1e-9) else {
                return Err(rc_err(
                    303,
                    format!(
                        "outcome {} not found",
                        outcome_opt.as_deref().unwrap_or("")
                    ),
                ));
            };
            let cdf_fn = |z: f64| {
                if est.kind_name == "oprobit" {
                    crate::regression::normal_cdf(z)
                } else {
                    1.0 / (1.0 + (-z).exp())
                }
            };
            let hi = if pos + 1 < cats.len() {
                cdf_fn(b[p_x + pos] - xb)
            } else {
                1.0
            };
            let lo = if pos > 0 {
                cdf_fn(b[p_x + pos - 1] - xb)
            } else {
                0.0
            };
            return Ok(Some((hi - lo).max(0.0)));
        }
        let xb_opt = if let Some(v) = xb_override {
            Some(v)
        } else {
            eval_linear_pred_with_b(est, depvar, row, b, eq_opt.as_deref(), eff_nooffset)?
        };
        let Some(xb) = xb_opt else {
            return Ok(None);
        };
        if let Some(val) = link_from_xb(&est.kind_name, xb) {
            return Ok(Some(val));
        }
    }

    Err(rc_err(
        198,
        format!("mi predictnl: unsupported predict({arg_raw}) for {}", est.kind_name),
    ))
}

fn replace_mi_fn_calls(
    expr: &str,
    func_names: &[&str],
    mapper: &mut dyn FnMut(&str) -> Result<String, String>,
) -> Result<String, String> {
    let chars: Vec<char> = expr.chars().collect();
    let n = chars.len();
    let mut out = String::with_capacity(expr.len() + 32);
    let mut i = 0usize;
    let mut in_q = false;
    while i < n {
        let ch = chars[i];
        if ch == '"' {
            in_q = !in_q;
            out.push(ch);
            i += 1;
            continue;
        }
        if !in_q && (ch.is_ascii_alphabetic() || ch == '_') {
            let prev_ok = i == 0
                || !(chars[i - 1].is_ascii_alphanumeric()
                    || chars[i - 1] == '_'
                    || chars[i - 1] == '.');
            if prev_ok {
                let start = i;
                while i < n && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                    i += 1;
                }
                let word: String = chars[start..i].iter().collect();
                let wl = word.to_ascii_lowercase();
                if i < n && chars[i] == '(' && func_names.contains(&wl.as_str()) {
                    let arg_start = i + 1;
                    let mut depth = 1usize;
                    let mut j = arg_start;
                    let mut iq = false;
                    while j < n && depth > 0 {
                        match chars[j] {
                            '"' => iq = !iq,
                            '(' if !iq => depth += 1,
                            ')' if !iq => {
                                depth -= 1;
                                if depth == 0 {
                                    break;
                                }
                            }
                            _ => {}
                        }
                        j += 1;
                    }
                    if depth == 0 {
                        let inner: String = chars[arg_start..j].iter().collect();
                        let repl = mapper(inner.trim())?;
                        out.push_str(&repl);
                        i = j + 1;
                        continue;
                    }
                }
                out.push_str(&word);
                continue;
            }
        }
        out.push(ch);
        i += 1;
    }
    Ok(out)
}

fn format_num_lit(v: f64) -> String {
    if v < 0.0 {
        format!("({v:.16e})")
    } else {
        format!("{v:.16e}")
    }
}

fn pnl_uses_non_default_xb_or_opt(pnl_exp: &str) -> bool {
    let lc = pnl_exp.to_ascii_lowercase();
    if lc.contains("equation(")
        || lc.contains("eq(")
        || lc.contains("outcome(")
        || lc.contains("o(")
        || lc.contains("nooffset")
    {
        return true;
    }
    let mut has_arg_xb = false;
    let _ = replace_mi_fn_calls(pnl_exp, &["xb"], &mut |arg| {
        if !arg.trim().is_empty() {
            has_arg_xb = true;
        }
        Ok(String::new())
    });
    has_arg_xb
}

fn eval_pnl_expr(
    interp: &Interpreter,
    est: &SterEst,
    depvar: &str,
    comp_ds: &Dataset,
    row_idx: usize,
    pnl_exp: &str,
    b: &[f64],
    nooffset: bool,
    xb_override: Option<f64>,
) -> Result<Option<f64>, String> {
    let row = &comp_ds.rows[row_idx];
    let mut missing = false;
    let s1 = replace_mi_fn_calls(pnl_exp, &["predict"], &mut |arg| {
        match eval_predict_call(est, depvar, row, b, arg, nooffset, xb_override)? {
            Some(v) => Ok(format_num_lit(v)),
            None => {
                missing = true;
                Ok(".".to_string())
            }
        }
    })?;
    if missing {
        return Ok(None);
    }
    let s2 = replace_mi_fn_calls(&s1, &["xb"], &mut |arg| {
        let eq_opt = if arg.is_empty() {
            None
        } else {
            Some(strip_quotes(arg))
        };
        let v_opt = if eq_opt.is_none() {
            if let Some(v) = xb_override {
                Some(v)
            } else {
                eval_linear_pred_with_b(est, depvar, row, b, None, nooffset)?
            }
        } else {
            eval_linear_pred_with_b(est, depvar, row, b, eq_opt, nooffset)?
        };
        match v_opt {
            Some(v) => Ok(format_num_lit(v)),
            None => {
                missing = true;
                Ok(".".to_string())
            }
        }
    })?;
    if missing {
        return Ok(None);
    }
    let s3 = substitute_coef_refs(&s2, &est.param_names, b)?;
    let env = interp.row_env(comp_ds, row_idx);
    let cell = crate::expression::evaluate(&s3, &env)?;
    Ok(cell.as_number().filter(|v| v.is_finite()))
}

fn build_id_to_m0_idx(base_ds: &Dataset) -> HashMap<i64, usize> {
    let id_col = base_ds.variable_index("_mi_id");
    let mut mp = HashMap::with_capacity(base_ds.row_count());
    for r in 0..base_ds.row_count() {
        let id = id_col
            .and_then(|c| base_ds.rows[r][c].as_number())
            .map(|v| v.round() as i64)
            .unwrap_or((r + 1) as i64);
        mp.insert(id, r);
    }
    mp
}

fn write_ds_var(
    ds: &mut Dataset,
    name: &str,
    stype: VariableType,
    vals: Vec<Cell>,
) -> Result<(), String> {
    if let Some(vc) = ds.variable_index(name) {
        for (r, c) in vals.into_iter().enumerate() {
            ds.rows[r][vc] = c;
        }
    } else {
        ds.add_variable(name.to_string(), stype, vals)?;
    }
    Ok(())
}

impl Interpreter {
    fn run_mi_wald_from_keys(
        &mut self,
        b_key: &str,
        w_key: &str,
        bvar_key: &str,
        rest: &str,
        label: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opt_str) = split_comma(rest);
        let mut nosmall = false;
        let mut ufmitest = false;
        let mut include_cons = false;
        for opt in split_option_tokens(opt_str) {
            if opt.eq_ignore_ascii_case("nosmall") {
                nosmall = true;
            } else if opt.eq_ignore_ascii_case("ufmitest") {
                ufmitest = true;
            } else if opt.eq_ignore_ascii_case("constant") {
                include_cons = true;
            } else if !opt.trim().is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed in {label}")));
            }
        }
        let mut test_vars = split_names(main.trim());
        if include_cons && !test_vars.iter().any(|v| v == "_cons") {
            test_vars.push("_cons".to_string());
        }
        if test_vars.is_empty() {
            return Err(rc_err(
                198,
                format!("{label} requires at least one parameter"),
            ));
        }
        let b_mat = self.e_matrices.get(b_key).cloned().ok_or_else(|| {
            rc_err(
                301,
                format!("{label} requires previous mi estimate results"),
            )
        })?;
        let w_mat = self
            .e_matrices
            .get(w_key)
            .cloned()
            .ok_or_else(|| rc_err(301, format!("{label} requires e({w_key})")))?;
        let bvar_mat = self
            .e_matrices
            .get(bvar_key)
            .cloned()
            .ok_or_else(|| rc_err(301, format!("{label} requires e({bvar_key})")))?;
        let m_f = self
            .e_results
            .get("M_mi")
            .and_then(Cell::as_number)
            .ok_or_else(|| rc_err(301, format!("{label} requires e(M_mi)")))?;
        let df_c = self.e_results.get("df_c_mi").and_then(Cell::as_number);

        let p_all = b_mat.cols;
        let mut idxs = Vec::with_capacity(test_vars.len());
        let mut matched_labels = Vec::with_capacity(test_vars.len());
        for tv in &test_vars {
            let norm_tv = normalize_mi_test_token(tv);
            let hits = expand_mi_test_token(&b_mat.col_names, &norm_tv);
            if hits.is_empty() {
                return Err(rc_err(111, format!("{label}: parameter '{tv}' not found")));
            }
            for pos in hits {
                if !idxs.contains(&pos) {
                    idxs.push(pos);
                    matched_labels.push(b_mat.col_names[pos].clone());
                }
            }
        }

        let mut active_idxs = Vec::with_capacity(idxs.len());
        let mut dropped_labels = Vec::new();
        for (idx, lbl) in idxs.into_iter().zip(matched_labels) {
            let is_omitted = w_mat.data[idx * p_all + idx].abs() <= 1e-30
                && bvar_mat.data[idx * p_all + idx].abs() <= 1e-30;
            if is_omitted {
                dropped_labels.push(lbl);
            } else {
                active_idxs.push((idx, lbl));
            }
        }
        let dropped_count = dropped_labels.len();
        if active_idxs.is_empty() {
            self.r_results.clear();
            self.r_matrices.clear();
            self.r_results.insert("F".to_string(), Cell::Missing);
            self.r_results.insert("df".to_string(), Cell::Number(0.0));
            self.r_results.insert("df_r".to_string(), Cell::Missing);
            self.r_results.insert("p".to_string(), Cell::Missing);
            self.r_results
                .insert("drop".to_string(), Cell::Number(dropped_count as f64));
            self.r_results.insert("rvi".to_string(), Cell::Missing);
            if !quiet {
                for (i, lbl) in dropped_labels.iter().enumerate() {
                    println!(" ({:>2})  {lbl} = 0  (dropped)", i + 1);
                }
            }
            return Ok(());
        }
        let k = active_idxs.len();
        let q_sub: Vec<f64> = active_idxs.iter().map(|(i, _)| b_mat.data[*i]).collect();
        let mut w_sub = vec![vec![0.0; k]; k];
        let mut b_sub = vec![vec![0.0; k]; k];
        for (ii, &(ri, _)) in active_idxs.iter().enumerate() {
            for (jj, &(cj, _)) in active_idxs.iter().enumerate() {
                w_sub[ii][jj] = w_mat.data[ri * p_all + cj];
                b_sub[ii][jj] = bvar_mat.data[ri * p_all + cj];
            }
        }
        let res = mi_wald_test(
            &q_sub,
            &w_sub,
            &b_sub,
            m_f as usize,
            df_c,
            nosmall,
            ufmitest,
        )?;

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("F".to_string(), Cell::Number(res.f_stat));
        self.r_results
            .insert("df".to_string(), Cell::Number(res.df_m as f64));
        self.r_results
            .insert("df_r".to_string(), Cell::Number(res.df_r));
        self.r_results
            .insert("p".to_string(), Cell::Number(res.p_val));
        self.r_results
            .insert("drop".to_string(), Cell::Number(dropped_count as f64));
        self.r_results
            .insert("rvi".to_string(), Cell::Number(res.rvi));

        if !quiet {
            if !ufmitest {
                println!("note: assuming equal fractions of missing information.");
            }
            let mut line_no = 1usize;
            for (_, lbl) in &active_idxs {
                println!(" ({:>2})  {lbl} = 0", line_no);
                line_no += 1;
            }
            for lbl in &dropped_labels {
                println!(" ({:>2})  {lbl} = 0  (dropped)", line_no);
                line_no += 1;
            }
            println!(
                "       F({:>3}, {:>5.1}) = {:>8.2}",
                res.df_m, res.df_r, res.f_stat
            );
            println!("             Prob > F = {:>8.4}", res.p_val);
        }
        Ok(())
    }

    pub(super) fn exec_mi_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.run_mi_wald_from_keys("b_mi", "W_mi", "B_mi", rest, "mi test", quiet)
    }

    pub(super) fn exec_mi_testtransform(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.run_mi_wald_from_keys(
            "b_Q_mi",
            "W_Q_mi",
            "B_Q_mi",
            rest,
            "mi testtransform",
            quiet,
        )
    }

    pub(super) fn exec_mi_predict(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opt_str) = split_comma(rest.trim());
        let using_pos = find_using_keyword(main)
            .ok_or_else(|| rc_err(198, "mi predict requires 'using miestfile'"))?;
        let before_using = main[..using_pos].trim();
        let ster_raw = main[using_pos + 5..].trim();
        let (lhs_raw, qualifiers) = split_qualifiers(before_using)?;
        let (stype, newvar) = parse_optional_type_and_name(lhs_raw.trim())?;

        let mut want_stdp = false;
        let mut storecompleted = false;
        let mut nooffset = false;
        let mut esampvaryok = false;
        let mut noupdate = false;
        let mut eq_opt: Option<String> = None;
        let mut esample_var: Option<String> = None;
        let mut imp_list: Option<Vec<usize>> = None;
        let mut est_list: Option<Vec<usize>> = None;
        let mut nimp_opt: Option<usize> = None;

        let spath = resolve_ster_path(&self.cwd, ster_raw);
        let ster = SterFile::load(&spath)?;
        let max_m = ster
            .ests
            .iter()
            .map(|e| e.m_id)
            .max()
            .unwrap_or(ster.ests.len())
            .max(ster.ests.len());

        for opt in split_option_tokens(opt_str) {
            if opt.eq_ignore_ascii_case("stdp") {
                want_stdp = true;
            } else if opt.eq_ignore_ascii_case("xb") {
                want_stdp = false;
            } else if opt.eq_ignore_ascii_case("storecompleted") {
                storecompleted = true;
            } else if opt.eq_ignore_ascii_case("nooffset") {
                nooffset = true;
            } else if opt.eq_ignore_ascii_case("esampvaryok") {
                esampvaryok = true;
            } else if opt.eq_ignore_ascii_case("noupdate") || opt.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
                eq_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["esample"]) {
                esample_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["imputations", "imp"]) {
                imp_list = Some(parse_mi_numlist(&inner, max_m)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["estimations", "est"]) {
                est_list = Some(parse_mi_numlist(&inner, ster.ests.len().max(1))?);
            } else if let Some(inner) = parse_paren_option(&opt, &["nimputations", "nimp", "ni"]) {
                nimp_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid nimputations(): {inner}")))?,
                );
            } else if !opt.trim().is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let style = self.assert_mi_set()?;
        self.maybe_auto_update(noupdate, quiet)?;
        if storecompleted && !matches!(style, MiStyle::Flong | MiStyle::Flongsep(_)) {
            return Err(rc_err(
                198,
                "storecompleted is allowed only in flong or flongsep style",
            ));
        }
        if let Some(ref ev) = esample_var {
            if !matches!(style, MiStyle::Flong | MiStyle::Flongsep(_)) {
                return Err(rc_err(198, "esample() requires flong or flongsep style"));
            }
            if self.mi.imputed_vars.contains(ev) || self.mi.passive_vars.contains(ev) {
                return Err(rc_err(
                    198,
                    format!("esample() variable '{ev}' cannot be imputed or passive"),
                ));
            }
        }
        let chosen_ests = filter_ster_ests(
            &ster,
            imp_list.as_deref(),
            est_list.as_deref(),
            nimp_opt,
        )?;

        if !quiet && !want_stdp {
            println!("(option xb assumed; linear prediction)");
        }
        let base_ds = self.extract_mi_m0_dataset()?;
        validate_new_predict_vars(&base_ds, &[newvar.as_str()])?;
        let n_base = base_ds.row_count();
        let id_to_m0_idx = build_id_to_m0_idx(&base_ds);
        let m_count = chosen_ests.len();
        let mut m_preds: Vec<Vec<Option<f64>>> = vec![vec![None; n_base]; m_count];
        let mut m_vars: Vec<Vec<Option<f64>>> = vec![vec![None; n_base]; m_count];
        let mut prev_esamp: Option<Vec<bool>> = None;

        for (mi, est) in chosen_ests.iter().enumerate() {
            let comp = self.build_completed_dataset(est.m_id)?;
            let est_mapped = resolve_ster_est_for_dataset(est, &comp, !nooffset)?;
            let comp_id_col = comp.variable_index("_mi_id");
            let qmask = self.selected_mask(&comp, &qualifiers)?;
            let mut this_sample = vec![false; n_base];
            let es_col = if let Some(ref ev) = esample_var {
                Some(comp.column_index(ev)?)
            } else {
                None
            };
            for r in 0..comp.row_count() {
                let m0_r = if let Some(idc) = comp_id_col {
                    let id = comp.rows[r][idc].as_number().unwrap_or(0.0).round() as i64;
                    let Some(&idx) = id_to_m0_idx.get(&id) else {
                        continue;
                    };
                    idx
                } else if r < n_base {
                    r
                } else {
                    continue;
                };
                if !qmask[r] {
                    continue;
                }
                if let Some(ec) = es_col {
                    if comp.rows[r][ec].as_number().unwrap_or(0.0) == 0.0 {
                        continue;
                    }
                }
                let pred_v = eval_linear_pred_with_b(
                    &est_mapped,
                    &ster.depvar,
                    &comp.rows[r],
                    &est_mapped.coefs,
                    eq_opt.as_deref(),
                    nooffset,
                )?;
                let var_v =
                    eval_linear_var_eq(&est_mapped, &ster.depvar, &comp.rows[r], eq_opt.as_deref())?;
                if pred_v.is_some() {
                    this_sample[m0_r] = true;
                }
                m_preds[mi][m0_r] = pred_v;
                m_vars[mi][m0_r] = var_v;
            }
            if let Some(ref ps) = prev_esamp {
                if !esampvaryok && ps != &this_sample {
                    return Err(rc_err(
                        459,
                        format!("prediction sample varies across imputations (at m={})", est.m_id),
                    ));
                }
            } else {
                prev_esamp = Some(this_sample);
            }
        }

        let mut m0_out = Vec::with_capacity(n_base);
        for r in 0..n_base {
            let qs: Vec<f64> = (0..m_count).filter_map(|mi| m_preds[mi][r]).collect();
            let us: Vec<f64> = (0..m_count).filter_map(|mi| m_vars[mi][r]).collect();
            if qs.len() != m_count {
                m0_out.push(Cell::Missing);
                continue;
            }
            let mf = qs.len() as f64;
            let qbar = qs.iter().sum::<f64>() / mf;
            if want_stdp {
                let w = us.iter().sum::<f64>() / (us.len().max(1) as f64);
                let b = qs.iter().map(|&v| (v - qbar) * (v - qbar)).sum::<f64>() / (mf - 1.0);
                m0_out.push(Cell::Number((w + (1.0 + 1.0 / mf) * b).max(0.0).sqrt()));
            } else {
                m0_out.push(Cell::Number(qbar));
            }
        }

        let m_id_to_idx: HashMap<usize, usize> = chosen_ests
            .iter()
            .enumerate()
            .map(|(idx, e)| (e.m_id, idx))
            .collect();

        match style {
            MiStyle::Wide => {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                write_ds_var(ds, &newvar, stype, m0_out)?;
            }
            MiStyle::Mlong | MiStyle::Flong => {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let mut full_col = vec![Cell::Missing; ds.row_count()];
                for (r_idx, row) in ds.rows.iter().enumerate() {
                    let mv = row[m_col].as_number().unwrap_or(0.0).round() as usize;
                    let id = row[id_col].as_number().unwrap_or(0.0).round() as i64;
                    let Some(&m0_r) = id_to_m0_idx.get(&id) else {
                        continue;
                    };
                    if mv == 0 {
                        full_col[r_idx] = m0_out[m0_r].clone();
                    } else if storecompleted {
                        if let Some(&eidx) = m_id_to_idx.get(&mv) {
                            let val_opt = if want_stdp {
                                m_vars[eidx][m0_r].map(f64::sqrt)
                            } else {
                                m_preds[eidx][m0_r]
                            };
                            if let Some(v) = val_opt {
                                full_col[r_idx] = Cell::Number(v);
                            }
                        }
                    }
                }
                write_ds_var(ds, &newvar, stype, full_col)?;
            }
            MiStyle::Flongsep(ref name) => {
                let name = name.clone();
                let total_m = self.detect_mi_m_count();
                {
                    let ds = self
                        .dataset
                        .as_mut()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let id_col = ds.variable_index("_mi_id");
                    let mut full_col = vec![Cell::Missing; ds.row_count()];
                    for (r_idx, row) in ds.rows.iter().enumerate() {
                        let id = id_col
                            .and_then(|c| row[c].as_number())
                            .map(|v| v.round() as i64)
                            .unwrap_or((r_idx + 1) as i64);
                        if let Some(&m0_r) = id_to_m0_idx.get(&id) {
                            full_col[r_idx] = m0_out[m0_r].clone();
                        }
                    }
                    write_ds_var(ds, &newvar, stype, full_col)?;
                }
                self.save_flongsep_m0(&name)?;
                if storecompleted {
                    for m_num in 1..=total_m {
                        let mut sub = self.read_flongsep_sub(&name, m_num)?;
                        let sub_id_col = sub.variable_index("_mi_id");
                        let mut sub_col = vec![Cell::Missing; sub.row_count()];
                        if let Some(&eidx) = m_id_to_idx.get(&m_num) {
                            for (sr, row) in sub.rows.iter().enumerate() {
                                let id = sub_id_col
                                    .and_then(|c| row[c].as_number())
                                    .map(|v| v.round() as i64)
                                    .unwrap_or((sr + 1) as i64);
                                if let Some(&m0_r) = id_to_m0_idx.get(&id) {
                                    let val_opt = if want_stdp {
                                        m_vars[eidx][m0_r].map(f64::sqrt)
                                    } else {
                                        m_preds[eidx][m0_r]
                                    };
                                    if let Some(v) = val_opt {
                                        sub_col[sr] = Cell::Number(v);
                                    }
                                }
                            }
                        }
                        write_ds_var(&mut sub, &newvar, stype, sub_col)?;
                        self.write_flongsep_sub(&name, m_num, sub)?;
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_mi_predictnl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opt_str) = split_comma(rest.trim());
        let eq_pos = find_top_level_assign_eq(main).ok_or_else(|| {
            rc_err(
                198,
                "mi predictnl requires 'newvar = pnl_exp using miestfile'",
            )
        })?;
        let lhs_raw = main[..eq_pos].trim();
        let (stype, newvar) = parse_optional_type_and_name(lhs_raw)?;
        let after_eq = main[eq_pos + 1..].trim();
        let using_pos = find_using_keyword(after_eq)
            .ok_or_else(|| rc_err(198, "mi predictnl requires 'using miestfile'"))?;
        let before_using = after_eq[..using_pos].trim();
        let (pnl_exp_raw, qualifiers) = split_qualifiers(before_using)?;
        let pnl_exp = pnl_exp_raw.trim();
        let ster_raw = after_eq[using_pos + 5..].trim();

        let spath = resolve_ster_path(&self.cwd, ster_raw);
        let ster = SterFile::load(&spath)?;
        let max_m = ster
            .ests
            .iter()
            .map(|e| e.m_id)
            .max()
            .unwrap_or(ster.ests.len())
            .max(ster.ests.len());

        let mut ci_vars: Option<(String, String)> = None;
        let mut fmi_var: Option<String> = None;
        let mut df_var: Option<String> = None;
        let mut se_var: Option<String> = None;
        let mut var_var: Option<String> = None;
        let mut wald_var: Option<String> = None;
        let mut p_var: Option<String> = None;
        let mut bvar_var: Option<String> = None;
        let mut wvar_var: Option<String> = None;
        let mut rvi_var: Option<String> = None;
        let mut re_var: Option<String> = None;
        let mut esample_var: Option<String> = None;
        let mut imp_list: Option<Vec<usize>> = None;
        let mut est_list: Option<Vec<usize>> = None;
        let mut nimp_opt: Option<usize> = None;
        let mut storecompleted = false;
        let mut nooffset = false;
        let mut esampvaryok = false;
        let mut noupdate = false;
        let mut level = 95.0;
        let mut nosmall = false;
        for opt in split_option_tokens(opt_str) {
            if let Some(inner) = parse_paren_option(&opt, &["ci"]) {
                let parts = split_names(&inner);
                if parts.len() != 2 {
                    return Err(rc_err(198, "ci() requires exactly two variable names"));
                }
                ci_vars = Some((parts[0].clone(), parts[1].clone()));
            } else if let Some(inner) = parse_paren_option(&opt, &["fmi"]) {
                fmi_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["se"]) {
                se_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["variance", "var"]) {
                var_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["wald"]) {
                wald_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["p"]) {
                p_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["bvariance", "bvar"]) {
                bvar_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["wvariance", "wvar"]) {
                wvar_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["rvi"]) {
                rvi_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["re"]) {
                re_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["esample"]) {
                esample_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["imputations", "imp"]) {
                imp_list = Some(parse_mi_numlist(&inner, max_m)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["estimations", "est"]) {
                est_list = Some(parse_mi_numlist(&inner, ster.ests.len().max(1))?);
            } else if let Some(inner) = parse_paren_option(&opt, &["nimputations", "nimp", "ni"]) {
                nimp_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid nimputations(): {inner}")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level = inner.trim().parse::<f64>().unwrap_or(95.0);
            } else if opt.eq_ignore_ascii_case("nosmall") {
                nosmall = true;
            } else if opt.eq_ignore_ascii_case("storecompleted") {
                storecompleted = true;
            } else if opt.eq_ignore_ascii_case("nooffset") {
                nooffset = true;
            } else if opt.eq_ignore_ascii_case("esampvaryok") {
                esampvaryok = true;
            } else if opt.eq_ignore_ascii_case("noupdate") || opt.eq_ignore_ascii_case("noup") {
                noupdate = true;
            } else if opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["iterate", "iter"]).is_some()
            {
                // accepted
            } else if !opt.trim().is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let style = self.assert_mi_set()?;
        self.maybe_auto_update(noupdate, quiet)?;
        if storecompleted && !matches!(style, MiStyle::Flong | MiStyle::Flongsep(_)) {
            return Err(rc_err(
                198,
                "storecompleted is allowed only in flong or flongsep style",
            ));
        }
        if let Some(ref ev) = esample_var {
            if !matches!(style, MiStyle::Flong | MiStyle::Flongsep(_)) {
                return Err(rc_err(198, "esample() requires flong or flongsep style"));
            }
            if self.mi.imputed_vars.contains(ev) || self.mi.passive_vars.contains(ev) {
                return Err(rc_err(
                    198,
                    format!("esample() variable '{ev}' cannot be imputed or passive"),
                ));
            }
        }
        let chosen_ests = filter_ster_ests(
            &ster,
            imp_list.as_deref(),
            est_list.as_deref(),
            nimp_opt,
        )?;
        let base_ds = self.extract_mi_m0_dataset()?;
        let mut check_names: Vec<&str> = vec![newvar.as_str()];
        if let Some((ref lo_n, ref hi_n)) = ci_vars {
            check_names.push(lo_n.as_str());
            check_names.push(hi_n.as_str());
        }
        for nm in [
            &fmi_var, &df_var, &se_var, &var_var, &wald_var, &p_var, &bvar_var, &wvar_var,
            &rvi_var, &re_var,
        ]
        .into_iter()
        .flatten()
        {
            check_names.push(nm.as_str());
        }
        validate_new_predict_vars(&base_ds, &check_names)?;
        let n_base = base_ds.row_count();
        let id_to_m0_idx = build_id_to_m0_idx(&base_ds);

        let df_c = chosen_ests
            .iter()
            .filter_map(|e| {
                e.df_r_posted.or(
                    if matches!(ster.cmd.as_str(), "regress" | "areg" | "rreg") && e.df_r > 0 {
                        Some(e.df_r as f64)
                    } else {
                        None
                    },
                )
            })
            .reduce(f64::min);

        let has_b_ref = pnl_exp.contains("_b[");
        let is_single_eq_scalar = matches!(
            ster.cmd.as_str(),
            "regress"
                | "areg"
                | "rreg"
                | "qreg"
                | "logit"
                | "probit"
                | "cloglog"
                | "poisson"
                | "nbreg"
                | "stcox"
                | "clogit"
        ) && !has_b_ref
            && !pnl_uses_non_default_xb_or_opt(pnl_exp);

        let m_count = chosen_ests.len();
        let mut m_q = vec![vec![None::<f64>; n_base]; m_count];
        let mut m_u = vec![vec![None::<f64>; n_base]; m_count];
        let mut prev_esamp: Option<Vec<bool>> = None;

        for (mi, est) in chosen_ests.iter().enumerate() {
            let comp = self.build_completed_dataset(est.m_id)?;
            let est_mapped = resolve_ster_est_for_dataset(est, &comp, false)?;
            let comp_id_col = comp.variable_index("_mi_id");
            let qmask = self.selected_mask(&comp, &qualifiers)?;
            let es_col = if let Some(ref ev) = esample_var {
                Some(comp.column_index(ev)?)
            } else {
                None
            };
            let mut this_sample = vec![false; n_base];
            let p = est_mapped.coefs.len();
            for r in 0..comp.row_count() {
                let m0_r = if let Some(idc) = comp_id_col {
                    let id = comp.rows[r][idc].as_number().unwrap_or(0.0).round() as i64;
                    let Some(&idx) = id_to_m0_idx.get(&id) else {
                        continue;
                    };
                    idx
                } else if r < n_base {
                    r
                } else {
                    continue;
                };
                if !qmask[r] {
                    continue;
                }
                if let Some(ec) = es_col {
                    if comp.rows[r][ec].as_number().unwrap_or(0.0) == 0.0 {
                        continue;
                    }
                }
                let Some(g0) = eval_pnl_expr(
                    self,
                    &est_mapped,
                    &ster.depvar,
                    &comp,
                    r,
                    pnl_exp,
                    &est_mapped.coefs,
                    nooffset,
                    None,
                )?
                else {
                    continue;
                };
                let u_val = if is_single_eq_scalar {
                    if let (Some(xb0), Some(vx)) = (
                        eval_linear_pred_with_b(
                            &est_mapped,
                            &ster.depvar,
                            &comp.rows[r],
                            &est_mapped.coefs,
                            None,
                            nooffset,
                        )?,
                        eval_linear_var_eq(&est_mapped, &ster.depvar, &comp.rows[r], None)?,
                    ) {
                        let h = 1e-6 * xb0.abs().max(1.0);
                        let gp = eval_pnl_expr(
                            self,
                            &est_mapped,
                            &ster.depvar,
                            &comp,
                            r,
                            pnl_exp,
                            &est_mapped.coefs,
                            nooffset,
                            Some(xb0 + h),
                        )?;
                        let gm = eval_pnl_expr(
                            self,
                            &est_mapped,
                            &ster.depvar,
                            &comp,
                            r,
                            pnl_exp,
                            &est_mapped.coefs,
                            nooffset,
                            Some(xb0 - h),
                        )?;
                        match (gp, gm) {
                            (Some(vp), Some(vm)) => {
                                let dg = (vp - vm) / (2.0 * h);
                                Some((dg * dg * vx).max(0.0))
                            }
                            _ => None,
                        }
                    } else {
                        None
                    }
                } else {
                    let mut grad = vec![0.0; p];
                    let mut ok_g = true;
                    for j in 0..p {
                        let h = 1e-6 * est_mapped.coefs[j].abs().max(1.0);
                        let mut bp = est_mapped.coefs.clone();
                        let mut bm = est_mapped.coefs.clone();
                        bp[j] += h;
                        bm[j] -= h;
                        let gp = eval_pnl_expr(
                            self,
                            &est_mapped,
                            &ster.depvar,
                            &comp,
                            r,
                            pnl_exp,
                            &bp,
                            nooffset,
                            None,
                        )?;
                        let gm = eval_pnl_expr(
                            self,
                            &est_mapped,
                            &ster.depvar,
                            &comp,
                            r,
                            pnl_exp,
                            &bm,
                            nooffset,
                            None,
                        )?;
                        match (gp, gm) {
                            (Some(vp), Some(vm)) => grad[j] = (vp - vm) / (2.0 * h),
                            _ => {
                                ok_g = false;
                                break;
                            }
                        }
                    }
                    if ok_g {
                        let mut v = 0.0;
                        for a in 0..p {
                            if grad[a] == 0.0 {
                                continue;
                            }
                            for c in 0..p {
                                if grad[c] == 0.0 {
                                    continue;
                                }
                                if let Some(cov) = est_mapped.vcov.get(a).and_then(|row| row.get(c))
                                {
                                    v += grad[a] * cov * grad[c];
                                }
                            }
                        }
                        Some(v.max(0.0))
                    } else {
                        None
                    }
                };
                if let Some(uv) = u_val {
                    this_sample[m0_r] = true;
                    m_q[mi][m0_r] = Some(g0);
                    m_u[mi][m0_r] = Some(uv);
                }
            }
            if let Some(ref ps) = prev_esamp {
                if !esampvaryok && ps != &this_sample {
                    return Err(rc_err(
                        459,
                        format!("prediction sample varies across imputations (at m={})", est.m_id),
                    ));
                }
            } else {
                prev_esamp = Some(this_sample);
            }
        }

        let mut out_val = vec![Cell::Missing; n_base];
        let mut out_se = vec![Cell::Missing; n_base];
        let mut out_var = vec![Cell::Missing; n_base];
        let mut out_wald = vec![Cell::Missing; n_base];
        let mut out_p = vec![Cell::Missing; n_base];
        let mut out_lo = vec![Cell::Missing; n_base];
        let mut out_hi = vec![Cell::Missing; n_base];
        let mut out_bvar = vec![Cell::Missing; n_base];
        let mut out_wvar = vec![Cell::Missing; n_base];
        let mut out_fmi = vec![Cell::Missing; n_base];
        let mut out_df = vec![Cell::Missing; n_base];
        let mut out_rvi = vec![Cell::Missing; n_base];
        let mut out_re = vec![Cell::Missing; n_base];
        let pn = vec!["p".to_string()];

        for r in 0..n_base {
            let mut qs = Vec::with_capacity(m_count);
            let mut us = Vec::with_capacity(m_count);
            for mi in 0..m_count {
                if let (Some(qv), Some(uv)) = (m_q[mi][r], m_u[mi][r]) {
                    qs.push(vec![qv]);
                    us.push(vec![vec![uv]]);
                }
            }
            if qs.len() != m_count {
                continue;
            }
            let ns = vec![n_base; qs.len()];
            if let Ok(comb) = rubin_full(pn.clone(), &qs, &us, &ns, df_c, nosmall, level) {
                let t = comb.t_mi[0];
                out_val[r] = Cell::Number(comb.base.b_mi[0]);
                out_se[r] = Cell::Number(comb.base.se_mi[0]);
                out_var[r] = Cell::Number(comb.base.v_mi[0][0]);
                out_wald[r] = Cell::Number(t * t);
                out_p[r] = Cell::Number(comb.p_mi[0]);
                out_lo[r] = Cell::Number(comb.ci_lo[0]);
                out_hi[r] = Cell::Number(comb.ci_hi[0]);
                out_bvar[r] = Cell::Number(comb.base.b_var_mi[0][0]);
                out_wvar[r] = Cell::Number(comb.base.w_mi[0][0]);
                out_fmi[r] = Cell::Number(comb.base.fmi_mi[0]);
                out_df[r] = Cell::Number(comb.base.df_mi[0]);
                out_rvi[r] = Cell::Number(comb.base.rvi_mi[0]);
                out_re[r] = Cell::Number(comb.base.re_mi[0]);
            }
        }

        let m_id_to_idx: HashMap<usize, usize> = chosen_ests
            .iter()
            .enumerate()
            .map(|(idx, e)| (e.m_id, idx))
            .collect();

        let write_var_all = |interp: &mut Interpreter,
                             name: &str,
                             m0: Vec<Cell>,
                             comp_src: Option<&Vec<Vec<Option<f64>>>>|
         -> Result<(), String> {
            match style {
                MiStyle::Wide => {
                    let ds = interp
                        .dataset
                        .as_mut()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    write_ds_var(ds, name, stype, m0)?;
                }
                MiStyle::Mlong | MiStyle::Flong => {
                    let ds = interp
                        .dataset
                        .as_mut()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let m_col = ds.column_index("_mi_m")?;
                    let id_col = ds.column_index("_mi_id")?;
                    let mut full = vec![Cell::Missing; ds.row_count()];
                    for (r_idx, row) in ds.rows.iter().enumerate() {
                        let mv = row[m_col].as_number().unwrap_or(0.0).round() as usize;
                        let id = row[id_col].as_number().unwrap_or(0.0).round() as i64;
                        let Some(&m0_r) = id_to_m0_idx.get(&id) else {
                            continue;
                        };
                        if mv == 0 {
                            full[r_idx] = m0[m0_r].clone();
                        } else if storecompleted {
                            if let (Some(src), Some(&eidx)) = (comp_src, m_id_to_idx.get(&mv)) {
                                if let Some(v) = src[eidx][m0_r] {
                                    full[r_idx] = Cell::Number(v);
                                }
                            }
                        }
                    }
                    write_ds_var(ds, name, stype, full)?;
                }
                MiStyle::Flongsep(ref fs_name) => {
                    let fs_name = fs_name.clone();
                    let total_m = interp.detect_mi_m_count();
                    {
                        let ds = interp
                            .dataset
                            .as_mut()
                            .ok_or_else(|| "no data in memory".to_string())?;
                        let id_col = ds.variable_index("_mi_id");
                        let mut full = vec![Cell::Missing; ds.row_count()];
                        for (r_idx, row) in ds.rows.iter().enumerate() {
                            let id = id_col
                                .and_then(|c| row[c].as_number())
                                .map(|v| v.round() as i64)
                                .unwrap_or((r_idx + 1) as i64);
                            if let Some(&m0_r) = id_to_m0_idx.get(&id) {
                                full[r_idx] = m0[m0_r].clone();
                            }
                        }
                        write_ds_var(ds, name, stype, full)?;
                    }
                    interp.save_flongsep_m0(&fs_name)?;
                    if storecompleted {
                        if let Some(src) = comp_src {
                            for m_num in 1..=total_m {
                                let mut sub = interp.read_flongsep_sub(&fs_name, m_num)?;
                                let sub_id_col = sub.variable_index("_mi_id");
                                let mut sub_col = vec![Cell::Missing; sub.row_count()];
                                if let Some(&eidx) = m_id_to_idx.get(&m_num) {
                                    for (sr, row) in sub.rows.iter().enumerate() {
                                        let id = sub_id_col
                                            .and_then(|c| row[c].as_number())
                                            .map(|v| v.round() as i64)
                                            .unwrap_or((sr + 1) as i64);
                                        if let Some(&m0_r) = id_to_m0_idx.get(&id) {
                                            if let Some(v) = src[eidx][m0_r] {
                                                sub_col[sr] = Cell::Number(v);
                                            }
                                        }
                                    }
                                }
                                write_ds_var(&mut sub, name, stype, sub_col)?;
                                interp.write_flongsep_sub(&fs_name, m_num, sub)?;
                            }
                        }
                    }
                }
            }
            Ok(())
        };

        let m_se: Vec<Vec<Option<f64>>> = m_u
            .iter()
            .map(|row| row.iter().map(|v| v.map(f64::sqrt)).collect())
            .collect();

        write_var_all(self, &newvar, out_val, Some(&m_q))?;
        if let Some((lo_n, hi_n)) = ci_vars {
            write_var_all(self, &lo_n, out_lo, None)?;
            write_var_all(self, &hi_n, out_hi, None)?;
        }
        if let Some(n) = se_var {
            write_var_all(self, &n, out_se, Some(&m_se))?;
        }
        if let Some(n) = var_var {
            write_var_all(self, &n, out_var, Some(&m_u))?;
        }
        if let Some(n) = wald_var {
            write_var_all(self, &n, out_wald, None)?;
        }
        if let Some(n) = p_var {
            write_var_all(self, &n, out_p, None)?;
        }
        if let Some(n) = bvar_var {
            write_var_all(self, &n, out_bvar, None)?;
        }
        if let Some(n) = wvar_var {
            write_var_all(self, &n, out_wvar, None)?;
        }
        if let Some(n) = fmi_var {
            write_var_all(self, &n, out_fmi, None)?;
        }
        if let Some(n) = df_var {
            write_var_all(self, &n, out_df, None)?;
        }
        if let Some(n) = rvi_var {
            write_var_all(self, &n, out_rvi, None)?;
        }
        if let Some(n) = re_var {
            write_var_all(self, &n, out_re, None)?;
        }
        Ok(())
    }
}
