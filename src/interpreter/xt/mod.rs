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
use crate::xt::{analyze_xtset, parse_delta_spec};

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

    /// Print Stata-style `xt*` panel group summary lines on the right side of header.
    pub(super) fn print_xt_header_lines(
        &self,
        title: &str,
        n_obs: usize,
        panel_var: &str,
        n_g: usize,
        g_min: usize,
        g_avg: f64,
        g_max: usize,
    ) {
        println!(
            "{title:<48}Number of obs     = {:>10}",
            coef_table::fmt_int_commas(n_obs)
        );
        let grp_line = format!("Group variable: {panel_var}");
        println!(
            "{grp_line:<48}Number of groups  = {:>10}",
            coef_table::fmt_int_commas(n_g)
        );
        println!();
        println!(
            "{:<48}Obs per group:",
            ""
        );
        println!(
            "{:<48}              min = {:>10}",
            "",
            coef_table::fmt_int_commas(g_min)
        );
        println!("{:<48}              avg = {:>10.1}", "", g_avg);
        println!(
            "{:<48}              max = {:>10}",
            "",
            coef_table::fmt_int_commas(g_max)
        );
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
        let saved_nl = self.last_xt_nonlinear.clone();

        let refit = |interp: &mut Interpreter, nq: usize| -> Result<(f64, Vec<f64>), String> {
            let mut cmd = format!(
                "{} {} {}",
                spec.cmd,
                spec.depvar,
                spec.rhs_tokens.join(" ")
            );
            let mut opts_parts: Vec<String> = Vec::new();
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

        let r1 = refit(self, p1);
        let r2 = if r1.is_ok() { refit(self, p2) } else { Ok((f64::NAN, Vec::new())) };

        // Restore original estimation results
        self.e_results = saved_e;
        self.e_matrices = saved_em;
        self.b_coefs = saved_b;
        self.se_coefs = saved_se;
        self.last_regression = saved_reg;
        self.e_sample = saved_es;
        self.last_xt_nonlinear = saved_nl;
        self.last_quadchk = Some(spec.clone());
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

    /// Re-export helper for `analyze_xtset`.
    pub(super) fn get_xtset_info(
        &self,
        ds: &Dataset,
        pcol: usize,
        tcol: Option<usize>,
    ) -> crate::xt::XtsetInfo {
        let delta = self.resolve_xt_delta();
        analyze_xtset(ds, pcol, tcol, delta, None)
    }
}
