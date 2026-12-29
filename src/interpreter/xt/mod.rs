//! Interpreter handlers for Stata 19 `[XT]` panel-data commands.

pub mod count_cens;
pub mod dynamic;
pub mod explore;
pub mod linear;
pub mod mlogit;
pub mod nonlinear;
pub mod surv_heckman;
pub mod tests_ur_coint;

use super::*;
use crate::output::println;
use crate::regression::DesignTerm;
use crate::xt::parse_delta_spec;

/// Evaluate a `DesignTerm` with simultaneous multi-column overrides (later entries win).
pub(super) fn eval_term_with_ovs(
    term: &DesignTerm,
    cells: &[Cell],
    ovs: &[(usize, f64)],
) -> Option<f64> {
    match term {
        DesignTerm::Continuous(c) => {
            if let Some(&(_, v)) = ovs.iter().rev().find(|&&(oc, _)| oc == *c) {
                Some(v)
            } else {
                cells.get(*c).and_then(Cell::as_number)
            }
        }
        DesignTerm::Indicator { col, level } => {
            let v = if let Some(&(_, val)) = ovs.iter().rev().find(|&&(oc, _)| oc == *col) {
                val
            } else {
                cells.get(*col).and_then(Cell::as_number)?
            };
            Some(if (v - *level).abs() < 1e-9 { 1.0 } else { 0.0 })
        }
        DesignTerm::Product(parts) => {
            let mut p = 1.0;
            for pt in parts {
                p *= eval_term_with_ovs(pt, cells, ovs)?;
            }
            Some(p)
        }
    }
}

fn fmt_margin_num(v: f64) -> String {
    if v.is_finite() && v.fract() == 0.0 && v.abs() < 1e15 {
        format!("{v:.0}")
    } else {
        coef_table::fmt_g(v, 9)
    }
}

/// Expand `at(age=(30(5)70) tenure =(0 5))` into Cartesian list of `(overrides, label)`.
#[allow(clippy::type_complexity)]
pub(super) fn expand_at_grid(
    ds: &Dataset,
    raw: &str,
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    // Normalize `= (` to `=(`
    let cleaned = raw.replace("= (", "=(").replace(" =(", "=(").replace("= ", "=");
    let mut axes: Vec<(String, usize, Vec<f64>)> = Vec::new();
    let mut rest = cleaned.trim();
    while !rest.is_empty() {
        let Some(eq_pos) = rest.find('=') else {
            break;
        };
        let vname = rest[..eq_pos].trim().to_string();
        let after = rest[eq_pos + 1..].trim();
        let (val_spec, tail) = if let Some(stripped) = after.strip_prefix('(') {
            let mut depth = 1usize;
            let mut close_pos = None;
            for (idx, ch) in stripped.char_indices() {
                if ch == '(' {
                    depth += 1;
                } else if ch == ')' {
                    depth -= 1;
                    if depth == 0 {
                        close_pos = Some(idx);
                        break;
                    }
                }
            }
            if let Some(rp) = close_pos {
                (&stripped[..rp], stripped[rp + 1..].trim())
            } else {
                (stripped, "")
            }
        } else {
            let (tok, tl) = split_word(after);
            (tok, tl.trim())
        };
        let col = ds.column_index(&vname)?;
        let vals: Vec<f64> = parse_numlist(val_spec)?
            .into_iter()
            .filter_map(|s| s.parse::<f64>().ok())
            .collect();
        if !vals.is_empty() {
            axes.push((vname, col, vals));
        }
        rest = tail;
    }
    if axes.is_empty() {
        return Ok(vec![(Vec::new(), "_cons".to_string())]);
    }
    let mut combos: Vec<(Vec<(usize, f64)>, String)> = vec![(Vec::new(), String::new())];
    for (vname, col, vals) in axes {
        let mut next = Vec::with_capacity(combos.len() * vals.len());
        for (ovs, lbl) in &combos {
            for &v in &vals {
                let mut nov = ovs.clone();
                nov.push((col, v));
                let nlbl = if lbl.is_empty() {
                    format!("{vname}={}", fmt_margin_num(v))
                } else {
                    format!("{lbl} {vname}={}", fmt_margin_num(v))
                };
                next.push((nov, nlbl));
            }
        }
        combos = next;
    }
    Ok(combos)
}

/// Expand multiple `at(...)` clauses into a flat list of `(overrides, label)` scenarios.
#[allow(clippy::type_complexity)]
pub(super) fn expand_at_clauses(
    ds: &Dataset,
    at_clauses: &[String],
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    if at_clauses.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for cl in at_clauses {
        out.extend(expand_at_grid(ds, cl)?);
    }
    Ok(out)
}

/// Expand factor `marginlist` variables into Cartesian `(overrides, label)` cells.
#[allow(clippy::type_complexity)]
pub(super) fn expand_marginlist_levels(
    ds: &Dataset,
    main_vars: &[String],
    rows: &[usize],
) -> Result<Vec<(Vec<(usize, f64)>, String)>, String> {
    if main_vars.is_empty() {
        return Ok(Vec::new());
    }
    let mut grids: Vec<Vec<(usize, f64, String)>> = Vec::with_capacity(main_vars.len());
    for mv in main_vars {
        let col = ds.column_index(mv)?;
        let mut lvls: Vec<f64> = rows
            .iter()
            .filter_map(|&r| ds.rows[r][col].as_number())
            .filter(|v| v.is_finite())
            .collect();
        lvls.sort_by(|a, b| a.total_cmp(b));
        lvls.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        grids.push(
            lvls.into_iter()
                .map(|v| (col, v, format!("{}.{mv}", fmt_margin_num(v))))
                .collect(),
        );
    }
    let mut combos: Vec<(Vec<(usize, f64)>, String)> = vec![(Vec::new(), String::new())];
    for g in grids {
        let mut nxt = Vec::with_capacity(combos.len() * g.len());
        for (ovs, lbl) in &combos {
            for (c, v, l) in &g {
                let mut no = ovs.clone();
                no.push((*c, *v));
                let nl = if lbl.is_empty() {
                    l.clone()
                } else {
                    format!("{lbl}#{l}")
                };
                nxt.push((no, nl));
            }
        }
        combos = nxt;
    }
    Ok(combos)
}

impl Interpreter {
    pub(super) fn resolve_xt_panel_var(&self, override_opt: Option<&str>) -> Result<String, String> {
        if let Some(ov) = override_opt {
            let trimmed = ov.trim();
            if !trimmed.is_empty() {
                return Ok(trimmed.to_string());
            }
        }
        if let Some(ref pv) = self.panel_var {
            return Ok(pv.clone());
        }
        if let Some(ds) = self.dataset.as_ref() {
            for ch in &ds.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(ch.name(), "_TSpanel" | "iis")
                    && !ch.value().trim().is_empty()
                {
                    return Ok(ch.value().trim().to_string());
                }
            }
        }
        Err(rc_err(459, "panel variable not set; use xtset varname"))
    }

    pub(super) fn resolve_xt_time_var(&self, override_opt: Option<&str>) -> Option<String> {
        if let Some(ov) = override_opt {
            let trimmed = ov.trim();
            if !trimmed.is_empty() {
                return Some(trimmed.to_string());
            }
        }
        if let Some(ref tv) = self.time_var {
            return Some(tv.clone());
        }
        if let Some(ds) = self.dataset.as_ref() {
            for ch in &ds.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && matches!(ch.name(), "_TStvar" | "tis")
                    && !ch.value().trim().is_empty()
                {
                    return Some(ch.value().trim().to_string());
                }
            }
        }
        None
    }

    pub(super) fn resolve_xt_delta(&self) -> f64 {
        if let Some(ds) = self.dataset.as_ref() {
            for ch in &ds.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && ch.name() == "_TSdelta"
                {
                    let raw = ch.value().trim();
                    let parsed = raw
                        .parse::<f64>()
                        .ok()
                        .or_else(|| parse_stata_hex_float(raw));
                    if let Some(d) = parsed {
                        if d.is_finite() && d > 0.0 {
                            return d;
                        }
                    }
                }
            }
        }
        1.0
    }

    /// Store `xt*` panel group summary scalars (`N_g`, `g_min`, `g_avg`, `g_max`, `ivar`, `tvar`).
    pub(super) fn compute_group_stats_from_mask(
        ds: &Dataset,
        panel_col: usize,
        sample_mask: &[bool],
    ) -> (usize, usize, f64, usize) {
        let mut counts: HashMap<crate::xt::PanelKey, usize> = HashMap::new();
        for (r, &s) in sample_mask.iter().enumerate() {
            if !s {
                continue;
            }
            if let Some(pk) = crate::xt::PanelKey::from_cell(&ds.rows[r][panel_col]) {
                *counts.entry(pk).or_insert(0) += 1;
            }
        }
        let n_g = counts.len();
        if n_g == 0 {
            return (0, 0, 0.0, 0);
        }
        let mut g_min = usize::MAX;
        let mut g_max = 0usize;
        let mut sum = 0usize;
        for c in counts.values() {
            g_min = g_min.min(*c);
            g_max = g_max.max(*c);
            sum += *c;
        }
        (n_g, g_min, sum as f64 / n_g as f64, g_max)
    }

    /// Format a `quadchk` Difference / Relative difference value in Stata `%10.0g` style
    /// (no leading zero before `.` for `1e-5 <= |v| < 1`, scientific `e-06` for smaller values).
    fn fmt_quadchk_g(v: f64) -> String {
        if !v.is_finite() {
            return ".".to_string();
        }
        if v == 0.0 {
            return "0".to_string();
        }
        let av = v.abs();
        if !(1e-5..1e8).contains(&av) {
            let s = format!("{v:.3e}");
            if let Some((mant, exp_s)) = s.split_once('e') {
                let exp: i32 = exp_s.parse().unwrap_or(0);
                format!("{mant}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
            } else {
                s
            }
        } else if av < 1.0 {
            let s = format!("{v:.8}");
            let trimmed = s.trim_end_matches('0').trim_end_matches('.');
            if let Some(rest) = trimmed.strip_prefix("-0.") {
                format!("-.{rest}")
            } else if let Some(rest) = trimmed.strip_prefix("0.") {
                format!(".{rest}")
            } else {
                trimmed.to_string()
            }
        } else {
            let int_digits = (av.log10().floor() as i32 + 1).max(1) as usize;
            let dec = 8usize.saturating_sub(int_digits);
            let s = format!("{v:.dec$}");
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        }
    }

    /// `quadchk` sensitivity check for quadrature-based RE panel estimators.
    pub(super) fn exec_quadchk(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(spec) = self.last_quadchk.clone() else {
            return Err(rc_err(
                301,
                "last estimates not found or do not support quadchk",
            ));
        };
        let active_cmd = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let active_cmd2 = self
            .e_results
            .get("cmd2")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        let active_model = self
            .e_results
            .get("model")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
            .unwrap_or("");
        if (active_cmd != spec.cmd && active_cmd2 != spec.cmd)
            || matches!(active_model, "fe" | "pa")
        {
            self.last_quadchk = None;
            return Err(rc_err(
                301,
                "quadchk is not applicable to the active estimation results",
            ));
        }
        let (main, options) = split_comma(rest);
        let mut nooutput = false;
        let mut nofrom = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nooutput") || opt.eq_ignore_ascii_case("noout") {
                nooutput = true;
            } else if opt.eq_ignore_ascii_case("nofrom") {
                nofrom = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pts_toks: Vec<usize> = split_names(main)
            .into_iter()
            .filter_map(|s| s.parse::<usize>().ok())
            .collect();
        let def_p1 = ((2 * spec.intpoints + 1) / 3).max(4);
        let def_p2 = (4 * spec.intpoints + 1) / 3;
        let (p1, p2) = match pts_toks.as_slice() {
            [] => (def_p1, def_p2),
            [a] => (*a, def_p2),
            [a, b, ..] => (*a, *b),
        };
        let saved_e = self.e_results.clone();
        let saved_em = self.e_matrices.clone();
        let saved_b = self.b_coefs.clone();
        let saved_se = self.se_coefs.clone();
        let saved_reg = self.last_regression.clone();
        let saved_es = self.e_sample.clone();
        let saved_xt = self.snapshot_xt_est_state();
        let saved_rm = self.r_matrices.clone();
        let saved_dc = self.data_changed;

        let sample_var = if let Some(ds) = self.dataset.as_mut() {
            if spec.mask.len() == ds.row_count() && spec.mask.iter().any(|&k| !k) {
                let vname = format!("__quadchk_s_{}", self.temp_counter);
                self.temp_counter += 1;
                let col: Vec<Cell> = spec
                    .mask
                    .iter()
                    .map(|&k| Cell::Number(if k { 1.0 } else { 0.0 }))
                    .collect();
                ds.add_variable(vname.clone(), VariableType::Byte, col)?;
                Some(vname)
            } else {
                None
            }
        } else {
            None
        };

        let refit = |interp: &mut Interpreter, nq: usize, svar: Option<&str>| -> Result<(f64, Vec<f64>), String> {
            let mut cmd = format!(
                "{} {} {}",
                spec.cmd,
                spec.depvar,
                spec.rhs_tokens.join(" ")
            );
            if let Some(sv) = svar {
                cmd.push_str(&format!(" if {sv} == 1"));
            }
            let mut opts_parts: Vec<String> = Vec::new();
            opts_parts.push(format!("i({})", spec.panel_var));
            opts_parts.push(format!("intmethod({})", spec.intmethod.as_str()));
            opts_parts.push(format!("intpoints({nq})"));
            if nooutput {
                opts_parts.push("nolog".to_string());
            }
            if spec.noconstant {
                opts_parts.push("noconstant".to_string());
            }
            if let Some(ref ov) = spec.offset_var {
                if spec.offset_is_log {
                    opts_parts.push(format!("exposure({ov})"));
                } else {
                    opts_parts.push(format!("offset({ov})"));
                }
            }
            for (k, v) in &spec.extra_opts {
                if k.eq_ignore_ascii_case("intmethod")
                    || k.eq_ignore_ascii_case("intpoints")
                    || k.eq_ignore_ascii_case("vce")
                    || k.eq_ignore_ascii_case("or")
                    || k.eq_ignore_ascii_case("irr")
                    || k.eq_ignore_ascii_case("i")
                {
                    continue;
                }
                if v.is_empty() {
                    opts_parts.push(k.clone());
                } else {
                    opts_parts.push(format!("{k}({v})"));
                }
            }
            if !opts_parts.is_empty() {
                cmd.push_str(", ");
                cmd.push_str(&opts_parts.join(" "));
            }
            if !quiet {
                println!("Refitting model intpoints() = {nq}");
            }
            if !nofrom && !spec.orig_raw_theta.is_empty() {
                interp.quadchk_init_override = Some(spec.orig_raw_theta.clone());
            } else {
                interp.quadchk_init_override = None;
            }
            let exec_res = interp.exec_command(&cmd, quiet || nooutput);
            interp.quadchk_init_override = None;
            exec_res?;
            let ll = interp
                .e_results
                .get("ll")
                .and_then(Cell::as_number)
                .unwrap_or(f64::NAN);
            let coefs = interp
                .e_matrices
                .get("b")
                .map(|m| m.data.clone())
                .or_else(|| interp.last_regression.as_ref().map(|r| r.coefs.clone()))
                .unwrap_or_default();
            Ok((ll, coefs))
        };

        let r1 = refit(self, p1, sample_var.as_deref());
        let r2 = if r1.is_ok() {
            refit(self, p2, sample_var.as_deref())
        } else {
            Ok((f64::NAN, Vec::new()))
        };

        if let (Some(sv), Some(ds)) = (&sample_var, self.dataset.as_mut()) {
            let _ = ds.drop_variable(sv);
        }
        self.data_changed = saved_dc;
        // Restore original estimation results
        self.e_results = saved_e;
        self.e_matrices = saved_em;
        self.b_coefs = saved_b;
        self.se_coefs = saved_se;
        self.last_regression = saved_reg;
        self.e_sample = saved_es;
        self.restore_xt_est_state(saved_xt);
        self.r_matrices = saved_rm;
        self.quadchk_init_override = None;

        let (ll1, b1) = r1?;
        let (ll2, b2) = r2?;

        if !quiet {
            println!();
            println!("{:^72}", "Quadrature check");
            println!();
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}",
                "", "Fitted", "Comparison", "Comparison"
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}",
                "", "quadrature", "quadrature", "quadrature"
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}",
                "",
                format!("{} points", spec.intpoints),
                format!("{p1} points"),
                format!("{p2} points")
            );
            println!("{:-<76}", "");
            let rel = |orig: f64, diff: f64| {
                if orig.abs() > 1e-30 {
                    diff / orig
                } else {
                    0.0
                }
            };
            let d1_ll = ll1 - spec.orig_ll;
            let d2_ll = ll2 - spec.orig_ll;
            println!(
                "{:<14}{:>15.4}  {:>15.4}  {:>15.4}",
                "Log", spec.orig_ll, ll1, ll2
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}  Difference",
                "likelihood",
                "",
                Self::fmt_quadchk_g(d1_ll),
                Self::fmt_quadchk_g(d2_ll)
            );
            println!(
                "{:<14}{:>15}  {:>15}  {:>15}  Relative difference",
                "",
                "",
                Self::fmt_quadchk_g(rel(spec.orig_ll, d1_ll)),
                Self::fmt_quadchk_g(rel(spec.orig_ll, d2_ll))
            );
            let dep = &spec.depvar;
            for (i, pname) in spec.orig_param_names.iter().enumerate() {
                println!();
                let v0 = spec.orig_coefs.get(i).copied().unwrap_or(f64::NAN);
                let v1 = b1.get(i).copied().unwrap_or(f64::NAN);
                let v2 = b2.get(i).copied().unwrap_or(f64::NAN);
                let d1 = v1 - v0;
                let d2 = v2 - v0;
                let (eq_hdr, bare) = if let Some((eq, nm)) = pname.split_once(':') {
                    (format!("{eq}:"), nm.to_string())
                } else if let Some(rest_p) = pname.strip_prefix('/') {
                    ("/:".to_string(), rest_p.to_string())
                } else {
                    (format!("{dep}:"), pname.clone())
                };
                println!(
                    "{eq_hdr:<14}{:>15}  {:>15}  {:>15}",
                    Self::fmt_quadchk_g(v0),
                    Self::fmt_quadchk_g(v1),
                    Self::fmt_quadchk_g(v2)
                );
                println!(
                    "{bare:>14}{:>15}  {:>15}  {:>15}  Difference",
                    "",
                    Self::fmt_quadchk_g(d1),
                    Self::fmt_quadchk_g(d2)
                );
                println!(
                    "{:<14}{:>15}  {:>15}  {:>15}  Relative difference",
                    "",
                    "",
                    Self::fmt_quadchk_g(rel(v0, d1)),
                    Self::fmt_quadchk_g(rel(v0, d2))
                );
            }
            println!("{:-<76}", "");
        }
        Ok(())
    }

    /// Re-export helper for delta parsing inside `xt/explore.rs`.
    pub(super) fn parse_xt_delta(raw: &str, unit: &str) -> Result<f64, String> {
        parse_delta_spec(raw, unit)
    }
}
