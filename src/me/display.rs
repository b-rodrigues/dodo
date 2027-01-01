//! Stata 19 formatted output for `[ME]` estimation commands and `estat` subcommands.

use crate::dataset::Dataset;
use crate::regression::{normal_inv_cdf, t_inv_two_sided, t_two_sided_p, normal_cdf};

use super::{MeCommand, MeFamily, MeFittedModel, MeVce};

fn lookup_fv_label(dataset: Option<&Dataset>, var_name: &str, level: i64) -> Option<String> {
    let ds = dataset?;
    let col = ds.column_index(var_name).ok()?;
    let lbl_name = &ds.variables[col].value_label;
    if lbl_name.is_empty() {
        return None;
    }
    let set = ds.value_labels.iter().find(|s| s.name() == lbl_name)?;
    let entry = set.entries().iter().find(|e| e.value() as i64 == level)?;
    Some(entry.label().to_string())
}

/// Split a factor part like `1.urban`, `0b.urban`, `1bn.girl` into `(level_int, var_name)`.
fn parse_factor_part(part: &str) -> Option<(i64, &str)> {
    let (lvl_raw, var) = part.split_once('.')?;
    if var.is_empty() || lvl_raw.is_empty() {
        return None;
    }
    let lvl_digits = lvl_raw
        .trim_end_matches('n')
        .trim_end_matches('b')
        .trim_end_matches('o');
    if lvl_digits.is_empty() {
        return None;
    }
    let lvl: i64 = lvl_digits.parse().ok()?;
    Some((lvl, var))
}

/// Classify a non-omitted FE name for Stata-style grouped display.
/// Returns `Some((header, row_label, is_interaction))` when grouped display may apply.
fn parse_fe_display_parts(
    nm: &str,
    dataset: Option<&Dataset>,
    nofvlabel: bool,
) -> Option<(String, String, bool)> {
    if nm.contains('#') {
        let mut hdr_parts = Vec::new();
        let mut lvl_parts = Vec::new();
        let mut has_factor = false;
        for part in nm.split('#') {
            if let Some((lvl, var)) = parse_factor_part(part) {
                has_factor = true;
                hdr_parts.push(var.to_string());
                if !nofvlabel {
                    if let Some(lbl) = lookup_fv_label(dataset, var, lvl) {
                        lvl_parts.push(lbl);
                    } else {
                        lvl_parts.push(lvl.to_string());
                    }
                } else {
                    lvl_parts.push(lvl.to_string());
                }
            } else {
                hdr_parts.push(part.to_string());
            }
        }
        if has_factor {
            return Some((hdr_parts.join("#"), lvl_parts.join(" "), true));
        }
        None
    } else if let Some((lvl, var)) = parse_factor_part(nm) {
        let row_lbl = if !nofvlabel {
            lookup_fv_label(dataset, var, lvl).unwrap_or_else(|| lvl.to_string())
        } else {
            lvl.to_string()
        };
        Some((var.to_string(), row_lbl, false))
    } else {
        None
    }
}

fn fmt_commas_int(n: usize) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, &b) in bytes.iter().enumerate() {
        if i > 0 && (bytes.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(b as char);
    }
    out
}

pub fn fmt_stata_num(v: f64, width: usize) -> String {
    if !v.is_finite() {
        return format!("{:>width$}", ".");
    }
    let abs = v.abs();
    if abs == 0.0 {
        return format!("{:>width$}", "0");
    }
    if !(1e-3..1e7).contains(&abs) {
        return format!("{:>width$.2e}", v);
    }
    let raw = format!("{v:.7}");
    let s = if raw.contains('.') {
        let trimmed = raw.trim_end_matches('0').trim_end_matches('.');
        if trimmed.is_empty() || trimmed == "-0" {
            "0".to_string()
        } else {
            trimmed.to_string()
        }
    } else {
        raw
    };
    format!("{s:>width$}")
}

pub fn format_group_table(groups: &[super::MeGroupSummary]) -> String {
    let mut out = String::new();
    out.push_str("        Grouping information\n");
    out.push('\n');
    out.push_str("                       No. of       Observations per group\n");
    out.push_str("    Group variable     groups    Minimum    Average    Maximum\n");
    out.push_str("    -----------------------------------------------------------\n");
    for g in groups {
        out.push_str(&format!(
            "{:>18} {:>10} {:>10} {:>10.1} {:>10}\n",
            g.name,
            fmt_commas_int(g.n_groups),
            fmt_commas_int(g.min),
            g.avg,
            fmt_commas_int(g.max),
        ));
    }
    out.push_str("    -----------------------------------------------------------\n");
    out
}

pub fn format_me_output(m: &MeFittedModel, dataset: Option<&Dataset>) -> String {
    let mut out = String::new();
    let alpha = (100.0 - m.level) / 100.0;
    let z_crit = normal_inv_cdf(1.0 - alpha / 2.0);
    let level_lbl = if (m.level - m.level.round()).abs() < 1e-9 {
        format!("{}", m.level.round() as i64)
    } else {
        format!("{:.1}", m.level)
    };
    let use_t = m.df_method.is_some() && !m.show_eform;

    if !m.noheader {
        // Title and Number of obs
        let obs_s = fmt_commas_int(m.n_obs);
        out.push_str(&format!(
            "{:<48} Number of obs     = {:>10}\n",
            m.title, obs_s
        ));

        if m.cmd == MeCommand::Metobit || m.cmd == MeCommand::Meintreg {
            let unc = fmt_commas_int(m.n_unc);
            let lc = fmt_commas_int(m.n_lc);
            let rc = fmt_commas_int(m.n_rc);
            if m.cmd == MeCommand::Metobit {
                let ll_s = m.ll_limit.as_deref().unwrap_or("-inf");
                let ul_s = m.ul_limit.as_deref().unwrap_or("+inf");
                out.push_str(&format!(
                    "Limits: Lower = {:<32} Uncensored     = {:>10}\n",
                    ll_s, unc
                ));
                out.push_str(&format!(
                    "        Upper = {:<32} Left-censored  = {:>10}\n",
                    ul_s, lc
                ));
                out.push_str(&format!(
                    "{:<48} Right-censored = {:>10}\n",
                    "", rc
                ));
            } else {
                out.push_str(&format!(
                    "{:<48} Uncensored     = {:>10}\n",
                    "", unc
                ));
                out.push_str(&format!(
                    "{:<48} Left-censored  = {:>10}\n",
                    "", lc
                ));
                out.push_str(&format!(
                    "{:<48} Right-censored = {:>10}\n",
                    "", rc
                ));
                out.push_str(&format!(
                    "{:<48} Interval-cens. = {:>10}\n",
                    "",
                    fmt_commas_int(m.n_int)
                ));
            }
        } else if m.cmd == MeCommand::Meglm {
            out.push_str(&format!("Family: {}\n", m.family.label()));
            out.push_str(&format!("Link:   {}\n", m.link.label()));
        } else if m.cmd == MeCommand::Menbreg {
            let over = if m.family == MeFamily::NbinomialConstant {
                "constant"
            } else {
                "mean"
            };
            out.push_str(&format!("Overdispersion: {over}\n"));
        }

        // Grouping info
        if !m.nogroup && !m.groups.is_empty() {
            if m.groups.len() == 1 {
                let g = &m.groups[0];
                out.push_str(&format!(
                    "Group variable: {:<32} Number of groups  = {:>10}\n",
                    g.name,
                    fmt_commas_int(g.n_groups)
                ));
                out.push_str(&format!(
                    "{:<48} Obs per group:\n",
                    ""
                ));
                out.push_str(&format!(
                    "{:<62} min = {:>10}\n",
                    "",
                    fmt_commas_int(g.min)
                ));
                out.push_str(&format!(
                    "{:<62} avg = {:>10.1}\n",
                    "", g.avg
                ));
                out.push_str(&format!(
                    "{:<62} max = {:>10}\n",
                    "",
                    fmt_commas_int(g.max)
                ));
            } else {
                out.push_str(&format_group_table(&m.groups));
            }
        }

        if m.cmd.is_glmm_family() {
            if m.int_method.is_laplace() {
                out.push_str(&format!(
                    "Integration method: {}\n",
                    m.int_method.as_str()
                ));
            } else {
                out.push_str(&format!(
                    "Integration method: {:<28} Integration pts.  = {:>10}\n",
                    m.int_method.as_str(),
                    m.int_points
                ));
            }
        }

        if let Some(dm) = m.df_method {
            let dmin = m.df_min.unwrap_or(0.0);
            let davg = m.df_avg.unwrap_or(0.0);
            let dmax = m.df_max.unwrap_or(0.0);
            out.push_str(&format!(
                "DF method: {:<37} DF:       min = {:>10.2}\n",
                dm.title(),
                dmin
            ));
            out.push_str(&format!(
                "{:<58} avg = {:>10.2}\n",
                "", davg
            ));
            out.push_str(&format!(
                "{:<58} max = {:>10.2}\n",
                "", dmax
            ));
        }

        let ll_lbl = if (m.cmd == MeCommand::Mixed || m.cmd == MeCommand::Menl) && m.reml {
            "Log restricted-likelihood"
        } else if m.cmd == MeCommand::Menl {
            "log likelihood"
        } else if m.vce == MeVce::Robust || m.vce == MeVce::Cluster {
            "Log pseudolikelihood"
        } else {
            "Log likelihood"
        };
        let ll_str = format!("{ll_lbl} = {:.5}", m.ll);
        if m.is_svy {
            let n_psu = m
                .extra_e
                .get("N_psu")
                .and_then(crate::dataset::Cell::as_number)
                .map(|v| fmt_commas_int(v.round() as usize))
                .unwrap_or_else(|| "0".to_string());
            let n_pop = m
                .extra_e
                .get("N_pop")
                .and_then(crate::dataset::Cell::as_number)
                .unwrap_or(m.n_obs as f64);
            let df_r = m
                .extra_e
                .get("df_r")
                .and_then(crate::dataset::Cell::as_number)
                .map(|v| v.round() as usize)
                .unwrap_or(0);
            let n_strata = m
                .extra_e
                .get("N_strata")
                .and_then(crate::dataset::Cell::as_number)
                .map(|v| v.round() as usize)
                .unwrap_or(1)
                .max(1);
            out.push_str(&format!(
                "Number of strata = {:>10}                    Number of PSUs    = {:>10}\n",
                n_strata, n_psu
            ));
            out.push_str(&format!(
                "{:<48} Population size   = {:>10.2}\n",
                "", n_pop
            ));
            out.push_str(&format!(
                "{:<48} Design df         = {:>10}\n",
                "", df_r
            ));
        }

        if let (Some(f), Some(ddf)) = (m.f_stat, m.ddf_m) {
            let dfm = m.df_m.round() as usize;
            let f_lbl = if m.is_svy || (m.df_method.is_none() && (ddf - ddf.round()).abs() < 1e-6) {
                format!("F({dfm}, {})", ddf.round() as usize)
            } else {
                format!("F({dfm}, {ddf:.2})")
            };
            out.push_str(&format!(
                "{:<48} {:<17} = {:>10.2}\n",
                ll_str, f_lbl, f
            ));
            out.push_str(&format!(
                "{:<48} Prob > F          = {:>10.4}\n",
                "",
                m.p_model.unwrap_or(f64::NAN)
            ));
        } else if let Some(chi2) = m.chi2 {
            let dfm = m.df_m.round() as usize;
            let c_lbl = format!("Wald chi2({dfm})");
            out.push_str(&format!(
                "{:<48} {:<17} = {:>10.2}\n",
                ll_str, c_lbl, chi2
            ));
            out.push_str(&format!(
                "{:<48} Prob > chi2       = {:>10.4}\n",
                "",
                m.p_model.unwrap_or(f64::NAN)
            ));
        } else {
            let dfm = m.df_m.round() as usize;
            let c_lbl = format!("Wald chi2({dfm})");
            out.push_str(&format!(
                "{:<48} {:<17} = {:>10}\n",
                ll_str, c_lbl, "."
            ));
            out.push_str(&format!(
                "{:<48} Prob > chi2       = {:>10}\n",
                "", "."
            ));
        }

        if let Some(ref cv) = m.clustvar {
            if let Some(nc) = m.n_clust {
                out.push_str(&format!(
                    "                         (Std. err. adjusted for {} clusters in {cv})\n",
                    fmt_commas_int(nc)
                ));
            }
        }
    }

    if !m.notable && !m.estmetric {
        let dft = m.dftable.as_deref().unwrap_or("default");
        let show_p = !m.coeflegend && !m.nopvalues && dft != "ci";
        let show_ci = !m.coeflegend && !m.noci && dft != "pvalue";
        if !m.nofetable {
        out.push('\n');
        let coef_hdr = if m.show_eform {
            m.eform_label.as_deref().unwrap_or_else(|| {
                if m.cmd == MeCommand::Mestreg && !m.surv_aft {
                    "Haz. ratio"
                } else {
                    "exp(b)"
                }
            })
        } else {
            "Coefficient"
        };
        let se_hdr = if m.vce == MeVce::Robust || m.vce == MeVce::Cluster {
            "Robust\n                 std. err."
        } else {
            "Std. err."
        };
        let dep_hdr = if m.cmd == MeCommand::Meintreg {
            ""
        } else if m.cmd == MeCommand::Mestreg {
            "_t"
        } else {
            m.depvars.first().map(|s| s.as_str()).unwrap_or("")
        };
        let stat_hdr = if use_t { "t" } else { "z" };
        let p_hdr = if use_t { "P>|t|" } else { "P>|z|" };
        if m.coeflegend {
            out.push_str(&format!("{:>14} | {:>11}  Legend\n", dep_hdr, coef_hdr));
            out.push_str("---------------+----------------------------------------------------------------\n");
        } else if show_p && show_ci {
            out.push_str(&format!(
                "{:>14} | {:>11} {:>10} {:>7} {:>7}  [{}% conf. interval]\n",
                dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err."), stat_hdr, p_hdr, level_lbl
            ));
            out.push_str("---------------+----------------------------------------------------------------\n");
        } else if show_p {
            if use_t {
                out.push_str(&format!(
                    "{:>14} | {:>11} {:>10} {:>7} {:>7} {:>7}\n",
                    dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err."), "df", stat_hdr, p_hdr
                ));
                out.push_str("---------------+---------------------------------------------------\n");
            } else {
                out.push_str(&format!(
                    "{:>14} | {:>11} {:>10} {:>7} {:>7}\n",
                    dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err."), stat_hdr, p_hdr
                ));
                out.push_str("---------------+-------------------------------------------\n");
            }
        } else if show_ci {
            if use_t {
                out.push_str(&format!(
                    "{:>14} | {:>11} {:>10} {:>7}  [{}% conf. interval]\n",
                    dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err."), "df", level_lbl
                ));
                out.push_str("---------------+--------------------------------------------------------\n");
            } else {
                out.push_str(&format!(
                    "{:>14} | {:>11} {:>10}  [{}% conf. interval]\n",
                    dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err."), level_lbl
                ));
                out.push_str("---------------+------------------------------------------------\n");
            }
        } else if use_t {
            out.push_str(&format!(
                "{:>14} | {:>11} {:>10} {:>7}\n",
                dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err."), "df"
            ));
            out.push_str("---------------+-------------------------------\n");
        } else {
            out.push_str(&format!(
                "{:>14} | {:>11} {:>10}\n",
                dep_hdr, coef_hdr, se_hdr.lines().last().unwrap_or("Std. err.")
            ));
            out.push_str("---------------+-----------------------\n");
        }

        // Pre-count how many non-omitted main-effect rows share each factor variable name
        let mut factor_counts: std::collections::HashMap<String, usize> =
            std::collections::HashMap::new();
        for i in 0..m.fe_names.len() {
            if m.x_omitted.get(i).copied().unwrap_or(false) {
                continue;
            }
            let nm = &m.fe_names[i];
            if !nm.contains('#') {
                if let Some((_, var)) = parse_factor_part(nm) {
                    *factor_counts.entry(var.to_string()).or_insert(0) += 1;
                }
            }
        }
        let show_baselevels = m.cmdline.to_ascii_lowercase().contains("baselevel");
        let mut cur_hdr: Option<String> = None;
        let mut b_pos = 0usize;

        for i in 0..m.fe_names.len() {
            let nm = &m.fe_names[i];
            let omitted = m.x_omitted.get(i).copied().unwrap_or(false);
            if omitted {
                let reason = m
                    .x_omitted_reasons
                    .get(i)
                    .and_then(|o| o.as_deref())
                    .unwrap_or("omitted");
                out.push_str(&format!("{:>14} | {:>11}  ({reason})\n", nm, if m.show_eform { "1" } else { "0" }));
                continue;
            }
            let bi = b_pos;
            b_pos += 1;
            let display_nm: String = if m.cmd == MeCommand::Menl {
                if let Some((eq, sub)) = nm.split_once(':') {
                    if cur_hdr.as_deref() != Some(eq) {
                        out.push_str(&format!("{:>14} |\n", eq));
                        cur_hdr = Some(eq.to_string());
                    }
                    sub.to_string()
                } else {
                    cur_hdr = None;
                    nm.clone()
                }
            } else if let Some((hdr, row_lbl, is_inter)) =
                parse_fe_display_parts(nm, dataset, m.nofvlabel)
            {
                let has_val_lbl = !is_inter
                    && !m.nofvlabel
                    && parse_factor_part(nm)
                        .and_then(|(lvl, var)| lookup_fv_label(dataset, var, lvl))
                        .is_some();
                let count = factor_counts.get(&hdr).copied().unwrap_or(0);
                if is_inter || count >= 2 || has_val_lbl || show_baselevels {
                    if cur_hdr.as_deref() != Some(hdr.as_str()) {
                        out.push_str(&format!("{:>14} |\n", hdr));
                        cur_hdr = Some(hdr);
                    }
                    row_lbl
                } else {
                    cur_hdr = None;
                    nm.clone()
                }
            } else {
                cur_hdr = None;
                nm.clone()
            };
            let b_raw = m.b[bi];
            let v_mat = m.v_kr.as_ref().unwrap_or(&m.vcov);
            let se_raw = v_mat
                .get(bi)
                .and_then(|r| r.get(bi))
                .copied()
                .unwrap_or(0.0)
                .max(0.0)
                .sqrt();
            if m.coeflegend {
                let b_val = if m.show_eform { b_raw.exp() } else { b_raw };
                let eq = m.b_eqs.get(bi).map(|s| s.as_str()).unwrap_or("");
                let bnm = m.b_names.get(bi).map(|s| s.as_str()).unwrap_or(nm.as_str());
                let leg = if eq.is_empty() {
                    format!("_b[{bnm}]")
                } else {
                    format!("_b[{eq}:{bnm}]")
                };
                out.push_str(&format!(
                    "{:>14} | {}  {leg}\n",
                    display_nm,
                    fmt_stata_num(b_val, 11),
                ));
            } else if m.show_eform {
                let eb = b_raw.exp();
                let ese = eb * se_raw;
                let z = if se_raw > 0.0 { b_raw / se_raw } else { f64::NAN };
                let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                let lo = (b_raw - z_crit * se_raw).exp();
                let hi = (b_raw + z_crit * se_raw).exp();
                if show_p && show_ci {
                    out.push_str(&format!(
                        "{:>14} | {} {} {:>7.2} {:>7.3}  {} {}\n",
                        display_nm,
                        fmt_stata_num(eb, 11),
                        fmt_stata_num(ese, 10),
                        z,
                        p,
                        fmt_stata_num(lo, 11),
                        fmt_stata_num(hi, 11)
                    ));
                } else if show_p {
                    out.push_str(&format!(
                        "{:>14} | {} {} {:>7.2} {:>7.3}\n",
                        display_nm,
                        fmt_stata_num(eb, 11),
                        fmt_stata_num(ese, 10),
                        z,
                        p,
                    ));
                } else if show_ci {
                    out.push_str(&format!(
                        "{:>14} | {} {}  {} {}\n",
                        display_nm,
                        fmt_stata_num(eb, 11),
                        fmt_stata_num(ese, 10),
                        fmt_stata_num(lo, 11),
                        fmt_stata_num(hi, 11)
                    ));
                } else {
                    out.push_str(&format!(
                        "{:>14} | {} {}\n",
                        display_nm,
                        fmt_stata_num(eb, 11),
                        fmt_stata_num(ese, 10),
                    ));
                }
            } else {
                let df_val = if use_t {
                    m.df_vec
                        .as_ref()
                        .and_then(|v| v.get(bi).copied())
                        .unwrap_or(100.0)
                } else {
                    f64::NAN
                };
                let (stat, pval, crit) = if use_t {
                    let t = if se_raw > 0.0 { b_raw / se_raw } else { f64::NAN };
                    let p = if t.is_finite() { t_two_sided_p(t.abs(), df_val) } else { f64::NAN };
                    let c = t_inv_two_sided(alpha, df_val);
                    (t, p, c)
                } else {
                    let z = if se_raw > 0.0 { b_raw / se_raw } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    (z, p, z_crit)
                };
                let lo = b_raw - crit * se_raw;
                let hi = b_raw + crit * se_raw;
                if show_p && show_ci {
                    out.push_str(&format!(
                        "{:>14} | {} {} {:>7.2} {:>7.3}  {} {}\n",
                        display_nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                        stat,
                        pval,
                        fmt_stata_num(lo, 11),
                        fmt_stata_num(hi, 11)
                    ));
                } else if show_p {
                    if use_t {
                        out.push_str(&format!(
                            "{:>14} | {} {} {:>7.1} {:>7.2} {:>7.3}\n",
                            display_nm,
                            fmt_stata_num(b_raw, 11),
                            fmt_stata_num(se_raw, 10),
                            df_val,
                            stat,
                            pval,
                        ));
                    } else {
                        out.push_str(&format!(
                            "{:>14} | {} {} {:>7.2} {:>7.3}\n",
                            display_nm,
                            fmt_stata_num(b_raw, 11),
                            fmt_stata_num(se_raw, 10),
                            stat,
                            pval,
                        ));
                    }
                } else if show_ci {
                    if use_t {
                        out.push_str(&format!(
                            "{:>14} | {} {} {:>7.1}  {} {}\n",
                            display_nm,
                            fmt_stata_num(b_raw, 11),
                            fmt_stata_num(se_raw, 10),
                            df_val,
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11)
                        ));
                    } else {
                        out.push_str(&format!(
                            "{:>14} | {} {}  {} {}\n",
                            display_nm,
                            fmt_stata_num(b_raw, 11),
                            fmt_stata_num(se_raw, 10),
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11)
                        ));
                    }
                } else if use_t {
                    out.push_str(&format!(
                        "{:>14} | {} {} {:>7.1}\n",
                        display_nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                        df_val,
                    ));
                } else {
                    out.push_str(&format!(
                        "{:>14} | {} {}\n",
                        display_nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                    ));
                }
            }
        }

        // Offset/exposure display line
        if let Some(ref off) = m.offset_var {
            let lbl = if m.offset_is_log {
                format!("ln({off})")
            } else {
                off.clone()
            };
            let kind = if m.offset_is_log { "exposure" } else { "offset" };
            out.push_str(&format!("{:>14} | {:>11}  ({kind})\n", lbl, "1"));
        }

        // Ancillary parameters (/cut1, /lnalpha, /ln_p, /logs)
        if !m.aux_names.is_empty() {
            out.push_str("---------------+----------------------------------------------------------------\n");
            for i in 0..m.aux_names.len() {
                let nm = &m.aux_names[i];
                let val = m.aux_vals[i];
                let se = m.aux_ses[i];
                if m.coeflegend {
                    let leg = m
                        .aux_b_indices
                        .get(i)
                        .and_then(|&bi| {
                            let eq = m.b_eqs.get(bi).map(|s| s.as_str()).unwrap_or("");
                            let bn = m.b_names.get(bi).map(|s| s.as_str()).unwrap_or("");
                            Some(if eq.is_empty() {
                                format!("_b[{bn}]")
                            } else {
                                format!("_b[{eq}:{bn}]")
                            })
                        })
                        .unwrap_or_else(|| format!("_b[{nm}]"));
                    out.push_str(&format!("{:>14} | {}  {leg}\n", nm, fmt_stata_num(val, 11)));
                } else if show_ci {
                    let lo = val - z_crit * se;
                    let hi = val + z_crit * se;
                    out.push_str(&format!(
                        "{:>14} | {} {}                 {} {}\n",
                        nm,
                        fmt_stata_num(val, 11),
                        fmt_stata_num(se, 10),
                        fmt_stata_num(lo, 11),
                        fmt_stata_num(hi, 11)
                    ));
                } else {
                    out.push_str(&format!(
                        "{:>14} | {} {}\n",
                        nm,
                        fmt_stata_num(val, 11),
                        fmt_stata_num(se, 10)
                    ));
                }
            }
        }
        } // !m.nofetable

        // Random-effects parameters section
        if !m.noretable && (!m.re_covs.is_empty() || m.resid.is_some()) {
            out.push_str("---------------+----------------------------------------------------------------\n");
            if m.cmd == MeCommand::Mixed {
                if m.coeflegend {
                    out.push_str("  Random-effects parameters  |   Estimate  Legend\n");
                    out.push_str("-----------------------------+--------------------------------------------------\n");
                } else if show_ci {
                    out.push_str(&format!(
                        "  Random-effects parameters  |   Estimate   Std. err.     [{}% conf. interval]\n",
                        level_lbl
                    ));
                    out.push_str("-----------------------------+--------------------------------------------------\n");
                } else {
                    out.push_str("  Random-effects parameters  |   Estimate   Std. err.\n");
                    out.push_str("-----------------------------+-------------------------\n");
                }
            }
            let fmt_b_legend = |bi_opt: Option<usize>, fallback: &str| -> String {
                if let Some(bi) = bi_opt {
                    let eq = m.b_eqs.get(bi).map(|s| s.as_str()).unwrap_or("");
                    let bn = m.b_names.get(bi).map(|s| s.as_str()).unwrap_or("");
                    if !bn.is_empty() {
                        return if eq.is_empty() {
                            format!("_b[{bn}]")
                        } else {
                            format!("_b[{eq}:{bn}]")
                        };
                    }
                }
                format!("_b[{fallback}]")
            };
            let recompute_param_ci = |bi_opt: Option<usize>, est: f64, se: f64, lbl: &str, c_lo: f64, c_hi: f64| -> (f64, f64) {
                if !se.is_finite() {
                    return (c_lo, c_hi);
                }
                if let Some(bi) = bi_opt {
                    if let (Some(&bv), Some(row)) = (m.b.get(bi), m.vcov.get(bi)) {
                        let se_b = row.get(bi).copied().unwrap_or(0.0).max(0.0).sqrt();
                        if se_b > 0.0 && bv.is_finite() {
                            let bn = m.b_names.get(bi).map(|s| s.as_str()).unwrap_or("").to_ascii_lowercase();
                            let ll = lbl.to_ascii_lowercase();
                            if ll.starts_with("var(") || ll == "sigma2" {
                                return ((2.0 * (bv - z_crit * se_b)).exp(), (2.0 * (bv + z_crit * se_b)).exp());
                            } else if ll.starts_with("sd(") || ll == "sigma" || ll == "phi" || ll == "range" || ll == "const" || bn.starts_with("ln") {
                                return ((bv - z_crit * se_b).exp(), (bv + z_crit * se_b).exp());
                            } else if bn == "logitrho" || bn == "logit" || (ll == "rho" && m.cmd == MeCommand::Mixed && m.resid.as_ref().is_some_and(|r| matches!(r.spec.cov_type, crate::me::ResidualCovType::Exponential | crate::me::ResidualCovType::SpPower))) {
                                let lo = 1.0 / (1.0 + (-(bv - z_crit * se_b)).exp());
                                let hi = 1.0 / (1.0 + (-(bv + z_crit * se_b)).exp());
                                return (lo, hi);
                            } else if bn.starts_with("ath") || bn.starts_with("atr") || ll == "rho" || ll == "corr" || ll.starts_with("corr(") {
                                return ((bv - z_crit * se_b).tanh(), (bv + z_crit * se_b).tanh());
                            } else if !ll.starts_with("cov(") {
                                return (bv - z_crit * se_b, bv + z_crit * se_b);
                            }
                        }
                    }
                }
                (est - z_crit * se, est + z_crit * se)
            };
            for blk in &m.re_covs {
                if m.cmd == MeCommand::Mixed {
                    out.push_str(&format!("{}: {}\n", blk.label, blk.cov_type.label()));
                } else {
                    out.push_str(&format!("{}\n", blk.label));
                }
                for i in 0..blk.param_labels.len() {
                    let lbl = &blk.param_labels[i];
                    let est = blk.param_ests[i];
                    let se = blk.param_ses[i];
                    let (lo, hi) = recompute_param_ci(
                        blk.b_indices.get(i).copied(),
                        est,
                        se,
                        lbl,
                        blk.param_ci_lo[i],
                        blk.param_ci_hi[i],
                    );
                    let is_cov = lbl.starts_with("cov(") || lbl.starts_with("corr(");
                    if !m.show_variance && !is_cov {
                        let sd = est.max(0.0).sqrt();
                        let sd_se = if sd > 0.0 { se / (2.0 * sd) } else { 0.0 };
                        let sd_lo = lo.max(0.0).sqrt();
                        let sd_hi = hi.max(0.0).sqrt();
                        let sd_lbl = lbl.replacen("var(", "sd(", 1);
                        if m.coeflegend {
                            let leg = fmt_b_legend(blk.b_indices.get(i).copied(), &sd_lbl);
                            out.push_str(&format!("{:>28} | {}  {leg}\n", sd_lbl, fmt_stata_num(sd, 11)));
                        } else if show_ci {
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                sd_lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10),
                                fmt_stata_num(sd_lo, 11),
                                fmt_stata_num(sd_hi, 11)
                            ));
                        } else {
                            out.push_str(&format!(
                                "{:>28} | {} {}\n",
                                sd_lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10)
                            ));
                        }
                    } else if m.coeflegend {
                        let leg = fmt_b_legend(blk.b_indices.get(i).copied(), lbl);
                        out.push_str(&format!("{:>28} | {}  {leg}\n", lbl, fmt_stata_num(est, 11)));
                    } else if show_ci {
                        out.push_str(&format!(
                            "{:>28} | {} {}   {} {}\n",
                            lbl,
                            fmt_stata_num(est, 11),
                            fmt_stata_num(se, 10),
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11)
                        ));
                    } else {
                        out.push_str(&format!(
                            "{:>28} | {} {}\n",
                            lbl,
                            fmt_stata_num(est, 11),
                            fmt_stata_num(se, 10)
                        ));
                    }
                }
            }
            if let Some(ref res) = m.resid {
                for i in 0..res.param_labels.len() {
                    let lbl = &res.param_labels[i];
                    let est = res.param_ests[i];
                    let se = res.param_ses[i];
                    let (lo, hi) = recompute_param_ci(
                        res.b_indices.get(i).copied(),
                        est,
                        se,
                        lbl,
                        res.param_ci_lo[i],
                        res.param_ci_hi[i],
                    );
                    if !m.show_variance && (lbl.starts_with("var(") || lbl == "sigma2") {
                        let sd = est.max(0.0).sqrt();
                        let sd_se = if sd > 0.0 { se / (2.0 * sd) } else { 0.0 };
                        let sd_lo = lo.max(0.0).sqrt();
                        let sd_hi = hi.max(0.0).sqrt();
                        let sd_lbl = if lbl == "sigma2" {
                            "sigma".to_string()
                        } else {
                            lbl.replacen("var(", "sd(", 1)
                        };
                        if m.coeflegend {
                            let leg = fmt_b_legend(res.b_indices.get(i).copied(), &sd_lbl);
                            out.push_str(&format!("{:>28} | {}  {leg}\n", sd_lbl, fmt_stata_num(sd, 11)));
                        } else if show_ci {
                            out.push_str(&format!(
                                "{:>28} | {} {}   {} {}\n",
                                sd_lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10),
                                fmt_stata_num(sd_lo, 11),
                                fmt_stata_num(sd_hi, 11)
                            ));
                        } else {
                            out.push_str(&format!(
                                "{:>28} | {} {}\n",
                                sd_lbl,
                                fmt_stata_num(sd, 11),
                                fmt_stata_num(sd_se, 10)
                            ));
                        }
                    } else if m.coeflegend {
                        let leg = fmt_b_legend(res.b_indices.get(i).copied(), lbl);
                        out.push_str(&format!("{:>28} | {}  {leg}\n", lbl, fmt_stata_num(est, 11)));
                    } else if show_ci {
                        out.push_str(&format!(
                            "{:>28} | {} {}   {} {}\n",
                            lbl,
                            fmt_stata_num(est, 11),
                            fmt_stata_num(se, 10),
                            fmt_stata_num(lo, 11),
                            fmt_stata_num(hi, 11)
                        ));
                    } else {
                        out.push_str(&format!(
                            "{:>28} | {} {}\n",
                            lbl,
                            fmt_stata_num(est, 11),
                            fmt_stata_num(se, 10)
                        ));
                    }
                }
            }
            out.push_str("--------------------------------------------------------------------------------\n");
        }

        // LR test footer
        if !m.noretable {
            if let (Some(c2c), Some(pc)) = (m.chi2_c, m.p_c) {
                if m.df_c == 1 && m.lr_is_chibar {
                    out.push_str(&format!(
                        "LR test vs. {}: chibar2(01) = {:>8.2}   Prob >= chibar2 = {:.4}\n",
                        m.c_model_label, c2c, pc
                    ));
                } else {
                    out.push_str(&format!(
                        "LR test vs. {}: chi2({}) = {:>8.2}        Prob > chi2 = {:.4}\n",
                        m.c_model_label, m.df_c, c2c, pc
                    ));
                    if m.lr_is_chibar || m.df_c > 1 {
                        out.push_str("Note: LR test is conservative and provided only for reference.\n");
                    }
                }
            }
        }
    } else if !m.notable && m.estmetric {
        let show_p = !m.coeflegend && !m.nopvalues;
        let show_ci = !m.coeflegend && !m.noci;
        out.push('\n');
        let se_hdr = if m.vce == MeVce::Robust || m.vce == MeVce::Cluster {
            "Robust std. err."
        } else {
            "Std. err."
        };
        let stat_hdr = if use_t { "t" } else { "z" };
        let p_hdr = if use_t { "P>|t|" } else { "P>|z|" };
        let v_kr_opt = m.v_kr.as_ref();
        if m.coeflegend {
            out.push_str(&format!("{:>14} | {:>11}  Legend\n", "", "Coefficient"));
            out.push_str("---------------+----------------------------------------------------------------\n");
        } else if show_p && show_ci {
            out.push_str(&format!(
                "{:>14} | {:>11} {:>10} {:>7} {:>7}  [{}% conf. interval]\n",
                "", "Coefficient", se_hdr, stat_hdr, p_hdr, level_lbl
            ));
            out.push_str("---------------+----------------------------------------------------------------\n");
        } else if show_p {
            out.push_str(&format!(
                "{:>14} | {:>11} {:>10} {:>7} {:>7}\n",
                "", "Coefficient", se_hdr, stat_hdr, p_hdr
            ));
            out.push_str("---------------+-------------------------------------------\n");
        } else if show_ci {
            out.push_str(&format!(
                "{:>14} | {:>11} {:>10}  [{}% conf. interval]\n",
                "", "Coefficient", se_hdr, level_lbl
            ));
            out.push_str("---------------+------------------------------------------------\n");
        } else {
            out.push_str(&format!("{:>14} | {:>11} {:>10}\n", "", "Coefficient", se_hdr));
            out.push_str("---------------+-----------------------\n");
        }
        let mut cur_eq: Option<String> = None;
        for bi in 0..m.b.len() {
            let eq = m.b_eqs.get(bi).map(|s| s.as_str()).unwrap_or("");
            let nm = m.b_names.get(bi).map(|s| s.as_str()).unwrap_or("");
            if !eq.is_empty() && cur_eq.as_deref() != Some(eq) {
                out.push_str(&format!("{:>14} |\n", eq));
                cur_eq = Some(eq.to_string());
            }
            let b_raw = m.b[bi];
            let v_mat = if bi < m.k_f {
                v_kr_opt.unwrap_or(&m.vcov)
            } else {
                &m.vcov
            };
            let se_raw = v_mat.get(bi).and_then(|r| r.get(bi)).copied().unwrap_or(0.0).max(0.0).sqrt();
            if m.coeflegend {
                let leg = if eq.is_empty() { format!("_b[{nm}]") } else { format!("_b[{eq}:{nm}]") };
                out.push_str(&format!("{:>14} | {}  {leg}\n", nm, fmt_stata_num(b_raw, 11)));
            } else {
                let (stat, p, crit) = if bi < m.k_f && use_t {
                    let df_val = m.df_vec.as_ref().and_then(|v| v.get(bi).copied()).unwrap_or(100.0);
                    let t = if se_raw > 0.0 { b_raw / se_raw } else { f64::NAN };
                    let pv = if t.is_finite() { t_two_sided_p(t.abs(), df_val) } else { f64::NAN };
                    (t, pv, t_inv_two_sided(alpha, df_val))
                } else {
                    let z = if se_raw > 0.0 { b_raw / se_raw } else { f64::NAN };
                    let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                    (z, pv, z_crit)
                };
                let lo = b_raw - crit * se_raw;
                let hi = b_raw + crit * se_raw;
                if show_p && show_ci {
                    out.push_str(&format!(
                        "{:>14} | {} {} {:>7.2} {:>7.3}  {} {}\n",
                        nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                        stat,
                        p,
                        fmt_stata_num(lo, 11),
                        fmt_stata_num(hi, 11),
                    ));
                } else if show_p {
                    out.push_str(&format!(
                        "{:>14} | {} {} {:>7.2} {:>7.3}\n",
                        nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                        stat,
                        p,
                    ));
                } else if show_ci {
                    out.push_str(&format!(
                        "{:>14} | {} {}  {} {}\n",
                        nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                        fmt_stata_num(lo, 11),
                        fmt_stata_num(hi, 11),
                    ));
                } else {
                    out.push_str(&format!(
                        "{:>14} | {} {}\n",
                        nm,
                        fmt_stata_num(b_raw, 11),
                        fmt_stata_num(se_raw, 10),
                    ));
                }
            }
        }
        out.push_str("--------------------------------------------------------------------------------\n");
    }

    out
}
