use crate::gs::math::{norm_cdf, norm_sf};
use crate::gs::methods::{DesignLookSizes, FixedStudyResult};
use crate::gs::solver::{BoundarySpec, Direction, SolvedBounds};

pub fn fmt_int_commas(v: f64) -> String {
    let n = v.round() as i64;
    let s = n.abs().to_string();
    let mut out = String::new();
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    if n < 0 {
        out.push('-');
    }
    out.chars().rev().collect()
}

/// Stata 5-significant-figure formatting for fractional table sample sizes (e.g. 20.285, 101.43).
pub fn fmt_sig5(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    let int_digits = (v.abs().log10().floor() as i32) + 1;
    let dec = (5 - int_digits).max(0) as usize;
    format!("{v:.dec$}")
}

fn fmt_header_n(v: f64, nfractional: bool) -> String {
    if nfractional {
        format!("{v:.2}")
    } else {
        fmt_int_commas(v)
    }
}

fn fmt_table_n(v: f64, nfractional: bool) -> String {
    if nfractional {
        fmt_sig5(v)
    } else {
        fmt_int_commas(v)
    }
}

pub fn describe_boundary(label: &str, spec: BoundarySpec, binding_tag: Option<bool>) -> String {
    let bind = binding_tag.map(|b| if b { ", binding" } else { ", nonbinding" }).unwrap_or("");
    match spec {
        BoundarySpec::Pocock => format!("{label}: Pocock{bind}"),
        BoundarySpec::ObFleming => format!("{label}: O'Brien-Fleming{bind}"),
        BoundarySpec::WTsiatis(d) => format!("{label}: Wang-Tsiatis{bind}, Delta = {d:.4}"),
        BoundarySpec::ErrObFleming => format!("{label}: Error-spending O'Brien-Fleming style{bind}"),
        BoundarySpec::ErrPocock => format!("{label}: Error-spending Pocock style{bind}"),
        BoundarySpec::KDeMets(r) => format!("{label}: Error-spending Kim-DeMets{bind}, rho = {r:.4}"),
        BoundarySpec::HsDeCani(g) => format!("{label}: Error-spending Hwang-Shih-de Cani{bind}, gamma = {g:.4}"),
    }
}

fn z_pval(z_upper_mag: f64, dir: Direction) -> f64 {
    match dir {
        Direction::TwoSided => 2.0 * norm_sf(z_upper_mag.abs()),
        Direction::Upper => norm_sf(z_upper_mag),
        Direction::Lower => norm_cdf(-z_upper_mag),
    }
}

pub fn format_gs_output(
    bounds: &SolvedBounds,
    design: Option<(&FixedStudyResult, &DesignLookSizes, bool)>,
) -> String {
    let mut lines: Vec<String> = Vec::new();
    if let Some((fixed, _, _)) = design {
        lines.push(format!("Group sequential design {}", fixed.title_suffix));
        lines.push(fixed.subtitle.clone());
        if let Some(ref hyp) = fixed.hypothesis_line {
            lines.push(hyp.clone());
        }
    } else {
        lines.push("Group sequential boundaries".into());
    }
    if let Some(es) = bounds.eff_spec {
        lines.push(describe_boundary("Efficacy", es, None));
    }
    if let Some(fs) = bounds.fut_spec {
        lines.push(describe_boundary("Futility", fs, Some(bounds.binding)));
    }
    lines.push(String::new());

    let dir_note = match bounds.direction {
        Direction::TwoSided => "two-sided",
        Direction::Upper => "upper one-sided",
        Direction::Lower => "lower one-sided",
    };
    lines.push("Study parameters:".into());
    lines.push(format!("  alpha = {:>7.4}  ({dir_note})", bounds.alpha));
    lines.push(format!("  power = {:>7.4}", bounds.power));

    if let Some((fixed, sizes, nfractional)) = design {
        for (name, val, suffix) in &fixed.printed_params {
            match suffix {
                Some(s) => lines.push(format!("  {name:<6} = {:>7.4}  {s}", val)),
                None => lines.push(format!("  {name:<6} = {:>7.4}", val)),
            }
        }
        if fixed.is_survival {
            if fixed.show_censoring_header {
                lines.push(String::new());
                lines.push("Censoring and withdrawal:".into());
            }
            if let (Some(s1), Some(s2)) = (fixed.s1, fixed.s2) {
                lines.push(format!("  s1    = {:>7.4}", s1));
                lines.push(format!("  s2    = {:>7.4}", s2));
            }
            if let Some(pre) = fixed.pr_e {
                lines.push(format!("  Pr_E  = {:>7.4}", pre));
            }
            if let Some(prw) = fixed.pr_w {
                lines.push(format!("  Pr_w  = {:>7.4}", prw));
            }
        }
        lines.push(String::new());
        lines.push(if fixed.is_survival {
            "Expected number of events:".into()
        } else {
            "Expected sample size:".into()
        });
        lines.push(format!("  H0 = {:>8.2}", sizes.ess0));
        lines.push(format!("  Ha = {:>8.2}", sizes.ess1));
        lines.push(String::new());
        lines.push(format!("Info. ratio = {:>7.4}", bounds.info_ratio));
        if let Some(ef) = fixed.e_fixed_disp {
            lines.push(format!("    E fixed = {:>7}", fmt_header_n(ef, nfractional)));
        }
        if let Some(em) = sizes.e_max {
            lines.push(format!("      E max = {:>7}", fmt_header_n(em, nfractional)));
        }
        lines.push(format!("    N fixed = {:>7}", fmt_header_n(fixed.n_fixed_disp, nfractional)));
        lines.push(format!("      N max = {:>7}", fmt_header_n(sizes.n_max, nfractional)));
        if let (Some(n1m), Some(n2m)) = (sizes.n1_max, sizes.n2_max) {
            lines.push(format!("     N1 max = {:>7}", fmt_header_n(n1m, nfractional)));
            lines.push(format!("     N2 max = {:>7}", fmt_header_n(n2m, nfractional)));
        }
    } else {
        lines.push(String::new());
        lines.push(format!("Info. ratio = {:>7.4}", bounds.info_ratio));
    }

    lines.push(String::new());
    if bounds.direction.is_two_sided() {
        lines.push(format!("Fixed-study crit. values = ±{:.4}", bounds.z_fixed));
    } else {
        lines.push(format!("Fixed-study crit. value = {:.4}", bounds.z_fixed));
    }
    lines.push(String::new());
    lines.push("Critical values, p-values, and sample sizes:".into());

    let two = bounds.direction.is_two_sided();
    let stop = bounds.stop_code();
    let bound_cols = match (two, stop) {
        (true, 1) => 3,
        (true, _) => 6,
        (false, 1) => 2,
        (false, _) => 4,
    };
    let size_cols = match design {
        None => 0,
        Some((fixed, _, _)) => if fixed.is_survival || !fixed.two_sample { 1 } else { 3 },
    };
    // Stata wraps sample sizes onto a second table when total columns exceed 79-char batch width.
    let split_size_table = size_cols > 0 && (bound_cols + size_cols >= 7);

    for (idx, &tk) in bounds.t.iter().enumerate() {
        let look = idx + 1;
        let mut cols: Vec<String> = vec![format!("{look:>4}"), format!("{tk:>6.2}")];

        // Efficacy columns: omitted completely on interim looks for stop == 0 (futility-only).
        if stop != 0 || idx + 1 == bounds.t.len() {
            if let Some(eu) = bounds.eff_upper[idx] {
                let pv = z_pval(eu, bounds.direction);
                match bounds.direction {
                    Direction::TwoSided => {
                        cols.push(format!("{:>8.4}", -eu));
                        cols.push(format!("{:>8.4}", eu));
                        cols.push(format!("{:>7.4}", pv));
                    }
                    Direction::Upper => {
                        cols.push(format!("{:>8.4}", eu));
                        cols.push(format!("{:>7.4}", pv));
                    }
                    Direction::Lower => {
                        cols.push(format!("{:>8.4}", -eu));
                        cols.push(format!("{:>7.4}", pv));
                    }
                }
            }
        }

        // Futility columns: print `.` when stop == 2 and early classical futility bound is unattainable.
        if stop == 2 || stop == 0 {
            match bounds.fut_upper[idx] {
                Some(fu) => {
                    let pv = z_pval(fu, bounds.direction);
                    match bounds.direction {
                        Direction::TwoSided => {
                            cols.push(format!("{:>8.4}", -fu));
                            cols.push(format!("{:>8.4}", fu));
                            cols.push(format!("{:>7.4}", pv));
                        }
                        Direction::Upper => {
                            cols.push(format!("{:>8.4}", fu));
                            cols.push(format!("{:>7.4}", pv));
                        }
                        Direction::Lower => {
                            cols.push(format!("{:>8.4}", -fu));
                            cols.push(format!("{:>7.4}", pv));
                        }
                    }
                }
                None => {
                    if two {
                        cols.extend(["       .".into(), "       .".into(), "      .".into()]);
                    } else {
                        cols.extend(["       .".into(), "      .".into()]);
                    }
                }
            }
        }

        if let Some((fixed, sizes, nfractional)) = design {
            if !split_size_table {
                if fixed.is_survival {
                    cols.push(format!("{:>8}", fmt_table_n(sizes.look_e.as_ref().unwrap()[idx], nfractional)));
                } else if fixed.two_sample {
                    cols.push(format!("{:>8}", fmt_table_n(sizes.look_n1.as_ref().unwrap()[idx], nfractional)));
                    cols.push(format!("{:>8}", fmt_table_n(sizes.look_n2.as_ref().unwrap()[idx], nfractional)));
                    cols.push(format!("{:>8}", fmt_table_n(sizes.look_n[idx], nfractional)));
                } else {
                    cols.push(format!("{:>8}", fmt_table_n(sizes.look_n[idx], nfractional)));
                }
            }
        }
        lines.push(cols.join("  "));
    }

    if split_size_table {
        let (fixed, sizes, nfractional) = design.unwrap();
        lines.push(String::new());
        lines.push("Sample sizes:".into());
        for idx in 0..bounds.t.len() {
            let look = idx + 1;
            if fixed.two_sample && !fixed.is_survival {
                lines.push(format!(
                    "{look:>4}  {:>8}  {:>8}  {:>8}",
                    fmt_table_n(sizes.look_n1.as_ref().unwrap()[idx], nfractional),
                    fmt_table_n(sizes.look_n2.as_ref().unwrap()[idx], nfractional),
                    fmt_table_n(sizes.look_n[idx], nfractional),
                ));
            } else {
                lines.push(format!("{look:>4}  {:>8}", fmt_table_n(sizes.look_n[idx], nfractional)));
            }
        }
    }

    if let Some((_, sizes, _)) = design {
        if !sizes.fraction_attained {
            lines.push("Note: Requested information fraction not attained.".into());
        }
    }

    lines.join("\n")
}
