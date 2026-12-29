//! Interpreter handlers for Stata 19 `[XT]` panel-data commands.

pub mod dynamic;
pub mod explore;
pub mod linear;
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

    /// Placeholder `quadchk` command wired to `self.last_quadchk` (full refitting
    /// completes once RE quadrature commands register their `QuadchkSpec` in Waves 5-6).
    pub(super) fn exec_quadchk(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(spec) = self.last_quadchk.clone() else {
            return Err(rc_err(
                301,
                "last estimates not found or do not support quadchk",
            ));
        };
        let (main, options) = split_comma(rest);
        let mut nooutput = false;
        let mut _nofrom = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nooutput") || opt.eq_ignore_ascii_case("noout") {
                nooutput = true;
            } else if opt.eq_ignore_ascii_case("nofrom") {
                _nofrom = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pts_toks: Vec<usize> = split_names(main)
            .into_iter()
            .filter_map(|s| s.parse::<usize>().ok())
            .collect();
        let (p1, p2) = match pts_toks.as_slice() {
            [] => (spec.intpoints.saturating_sub(4).max(4), spec.intpoints + 4),
            [a] => (*a, spec.intpoints + 4),
            [a, b, ..] => (*a, *b),
        };
        let saved_e = self.e_results.clone();
        let saved_em = self.e_matrices.clone();
        let saved_b = self.b_coefs.clone();
        let saved_se = self.se_coefs.clone();
        let saved_reg = self.last_regression.clone();
        let saved_es = self.e_sample.clone();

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
            interp.exec_command(&cmd, quiet || nooutput)?;
            let ll = interp
                .e_results
                .get("ll")
                .and_then(Cell::as_number)
                .unwrap_or(f64::NAN);
            let coefs = interp
                .last_regression
                .as_ref()
                .map(|r| r.coefs.clone())
                .unwrap_or_default();
            Ok((ll, coefs))
        };

        let (ll1, b1) = refit(self, p1)?;
        let (ll2, b2) = refit(self, p2)?;

        // Restore original estimation results
        self.e_results = saved_e;
        self.e_matrices = saved_em;
        self.b_coefs = saved_b;
        self.se_coefs = saved_se;
        self.last_regression = saved_reg;
        self.e_sample = saved_es;
        self.last_quadchk = Some(spec.clone());

        if !quiet {
            println!();
            println!("{:^72}", "Quadrature check");
            println!();
            println!(
                "{:>17}{:>13} points{:>10} points{:>10} points",
                "", spec.intpoints, p1, p2
            );
            println!("{:-<72}", "");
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
                "{:<16}{:>14.4} {:>14.4} {:>14.4}",
                "Log", spec.orig_ll, ll1, ll2
            );
            println!(
                "{:<16}{:>14} {:>14} {:>14}  Difference",
                "likelihood",
                "",
                coef_table::fmt_g(d1_ll, 14),
                coef_table::fmt_g(d2_ll, 14)
            );
            println!(
                "{:<16}{:>14} {:>14} {:>14}  Relative difference",
                "",
                "",
                coef_table::fmt_g(rel(spec.orig_ll, d1_ll), 14),
                coef_table::fmt_g(rel(spec.orig_ll, d2_ll), 14)
            );
            println!();
            let dep = &spec.depvar;
            for (i, pname) in spec.orig_param_names.iter().enumerate() {
                let v0 = spec.orig_coefs.get(i).copied().unwrap_or(f64::NAN);
                let v1 = b1.get(i).copied().unwrap_or(f64::NAN);
                let v2 = b2.get(i).copied().unwrap_or(f64::NAN);
                let d1 = v1 - v0;
                let d2 = v2 - v0;
                let (eq_hdr, bare) = if let Some((eq, nm)) = pname.split_once(':') {
                    (format!("{eq}:"), nm.to_string())
                } else if pname.starts_with('/') {
                    ("/:".to_string(), pname[1..].to_string())
                } else {
                    (format!("{dep}:"), pname.clone())
                };
                println!("{eq_hdr:<16}{v0:>14.8} {v1:>14.8} {v2:>14.8}");
                println!(
                    "{bare:<16}{:>14} {:>14} {:>14}  Difference",
                    "",
                    coef_table::fmt_g(d1, 14),
                    coef_table::fmt_g(d2, 14)
                );
                println!(
                    "{:<16}{:>14} {:>14} {:>14}  Relative difference",
                    "",
                    "",
                    coef_table::fmt_g(rel(v0, d1), 14),
                    coef_table::fmt_g(rel(v0, d2), 14)
                );
            }
            println!("{:-<72}", "");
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
